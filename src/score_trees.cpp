// SHAP interaction scores for BART trees, computed one leaf at a time.
// Called from score_trees() in R/score_trees.R
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

// What the path to a leaf asks of one variable
struct PathVariable {
  int column;     // column of X, counted from 0
  double share;   // z: share of the data that passes this variable's splits on the path
  double above;   // a row passes if above < x and x <= up_to
  double up_to;
};

struct Leaf {
  double value;
  std::vector<PathVariable> path;  // each variable once, even if the path splits on it several times
};

// The trees as dbarts returns them: one row per node, from the top down, left branch first
struct Nodes {
  const int* var;       // split variable, counted from 1, or -1 for a leaf
  const double* value;  // split point, or the leaf's value
  const double* n;      // rows of the data in the node
};

// Adds one split to a path: rows that pass have above < x and x <= up_to
void add_split(std::vector<PathVariable>& path, int column, double share, double above, double up_to) {
  for (PathVariable& v : path) {
    if (v.column == column) {  // already on the path, so narrow it
      v.share *= share;
      v.above = std::max(v.above, above);
      v.up_to = std::min(v.up_to, up_to);
      return;
    }
  }
  path.push_back({column, share, above, up_to});
}

// Collects the leaves below `node`. Returns the position of the first node after this branch
int collect_leaves(const Nodes& nodes, int node, int end, const std::vector<PathVariable>& path,
                   std::vector<Leaf>& leaves) {
  if (node >= end) Rcpp::stop("A tree is incomplete: a branch has no leaf.");
  if (nodes.var[node] < 1) {
    leaves.push_back({nodes.value[node], path});
    return node + 1;
  }
  const int column = nodes.var[node] - 1;
  const double split = nodes.value[node];

  const int left = node + 1;
  if (left >= end) Rcpp::stop("A tree is incomplete: a split has no branches.");
  std::vector<PathVariable> left_path = path;
  add_split(left_path, column, nodes.n[left] / nodes.n[node], R_NegInf, split);
  const int right = collect_leaves(nodes, left, end, left_path, leaves);

  if (right >= end) Rcpp::stop("A tree is incomplete: a split has no right branch.");
  std::vector<PathVariable> right_path = path;
  add_split(right_path, column, nodes.n[right] / nodes.n[node], split, R_PosInf);
  return collect_leaves(nodes, right, end, right_path, leaves);
}

// Adds one leaf's signed interaction values to `signed_values`: rows x columns x columns
void add_leaf(const Leaf& leaf, const Rcpp::NumericMatrix& X, std::vector<double>& signed_values) {
  const int m = leaf.path.size();
  if (m < 2) return;  // one variable cannot interact
  const size_t rows = X.nrow(), columns = X.ncol();

  // SHAP's weight for a subset of size s of the other m - 2 variables: s! (m - s - 2)! / (m - 1)!
  std::vector<double> weight(m - 1);
  weight[0] = 1.0 / (m - 1);
  for (int s = 0; s < m - 2; s++) weight[s + 1] = weight[s] * (s + 1) / (m - 2 - s);

  std::vector<double> passes(m);           // o: 1 if this row passes the variable's splits, 0 if not
  std::vector<double> subset_sum(m - 1);   // for each size s, the sum over subsets of that size

  for (size_t row = 0; row < rows; row++) {
    for (int k = 0; k < m; k++) {
      const PathVariable& v = leaf.path[k];
      const double x = X(row, v.column);
      passes[k] = (x > v.above && x <= v.up_to) ? 1.0 : 0.0;
    }
    for (int i = 0; i < m; i++) {
      for (int j = i + 1; j < m; j++) {
        // Bring in the other variables one at a time. Each is either in the subset (factor o) or not (factor z)
        std::fill(subset_sum.begin(), subset_sum.end(), 0.0);
        subset_sum[0] = 1.0;
        int others = 0;
        for (int k = 0; k < m; k++) {
          if (k == i || k == j) continue;
          others++;
          for (int s = others; s > 0; s--) {
            subset_sum[s] = subset_sum[s] * leaf.path[k].share + subset_sum[s - 1] * passes[k];
          }
          subset_sum[0] *= leaf.path[k].share;
        }
        double weighted = 0.0;
        for (int s = 0; s <= m - 2; s++) weighted += weight[s] * subset_sum[s];

        const double joint = (passes[i] - leaf.path[i].share) * (passes[j] - leaf.path[j].share);
        const size_t a = std::min(leaf.path[i].column, leaf.path[j].column);
        const size_t b = std::max(leaf.path[i].column, leaf.path[j].column);
        signed_values[row + rows * (a + columns * b)] += 0.5 * leaf.value * joint * weighted;
      }
    }
  }
}

// Adds up the signed values over the trees of each draw, and hands them to `use` one draw at a time.
// `draw` counts from 1, and the nodes of each draw and each tree are next to each other
template <typename Use>
void for_each_draw(const Rcpp::IntegerVector& draw, const Nodes& nodes, const Rcpp::NumericMatrix& X, Use use) {
  const int n_nodes = draw.size();
  const size_t rows = X.nrow(), columns = X.ncol();
  std::vector<double> signed_values(rows * columns * columns);  // rows x columns x columns
  std::vector<Leaf> leaves;

  int node = 0;
  while (node < n_nodes) {
    Rcpp::checkUserInterrupt();
    const int d = draw[node];
    int end = node;
    while (end < n_nodes && draw[end] == d) end++;

    std::fill(signed_values.begin(), signed_values.end(), 0.0);
    while (node < end) {
      leaves.clear();
      node = collect_leaves(nodes, node, end, {}, leaves);
      for (const Leaf& leaf : leaves) add_leaf(leaf, X, signed_values);
    }
    use(d - 1, signed_values);
  }
}

// The score of every pair in every draw: draws x columns x columns
// [[Rcpp::export]]
Rcpp::NumericVector score_trees_cpp(Rcpp::IntegerVector draw, Rcpp::IntegerVector var, Rcpp::NumericVector value,
                                    Rcpp::NumericVector n, Rcpp::NumericMatrix X, int n_draws) {
  const size_t rows = X.nrow(), columns = X.ncol();
  Rcpp::NumericVector scores(Rcpp::Dimension(n_draws, columns, columns));  // starts at 0

  for_each_draw(draw, {var.begin(), value.begin(), n.begin()}, X, [&](int d, const std::vector<double>& signed_values) {
    // take the absolute value and average over rows
    for (size_t a = 0; a < columns; a++) {
      for (size_t b = a + 1; b < columns; b++) {
        double total = 0.0;
        for (size_t row = 0; row < rows; row++) total += std::fabs(signed_values[row + rows * (a + columns * b)]);
        scores[d + n_draws * (a + columns * b)] = total / rows;
        scores[d + n_draws * (b + columns * a)] = total / rows;
      }
    }
  });
  return scores;
}

// The signed values of one pair, before the absolute value and the average: rows x draws.
// `first` and `second` are columns of X, counted from 1
// [[Rcpp::export]]
Rcpp::NumericMatrix pair_values_cpp(Rcpp::IntegerVector draw, Rcpp::IntegerVector var, Rcpp::NumericVector value,
                                    Rcpp::NumericVector n, Rcpp::NumericMatrix X, int n_draws, int first, int second) {
  const size_t rows = X.nrow(), columns = X.ncol();
  const size_t a = std::min(first, second) - 1, b = std::max(first, second) - 1;
  Rcpp::NumericMatrix values(rows, n_draws);  // starts at 0

  for_each_draw(draw, {var.begin(), value.begin(), n.begin()}, X, [&](int d, const std::vector<double>& signed_values) {
    for (size_t row = 0; row < rows; row++) values(row, d) = signed_values[row + rows * (a + columns * b)];
  });
  return values;
}
