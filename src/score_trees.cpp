// SHAP interaction scores for BART trees, computed one leaf at a time.
// Called from score_trees() in R/score_trees.R
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

// The table X has one or more columns per predictor: a categorical predictor with more than two categories has one
// column per category. SHAP treats all columns of a predictor as one variable

// One predictor on the path to a leaf
struct PathPredictor {
  int predictor;  // counted from 0
  double share;   // z: share of the data that passes this predictor's splits on the path
};

// What the path asks of one column of X: a row passes if above < x and x <= up_to
struct Condition {
  int column;     // counted from 0
  int place;      // the position of its predictor in `predictors`
  double above;
  double up_to;
};

struct Path {
  std::vector<PathPredictor> predictors;  // each predictor once, even if the path splits on it several times
  std::vector<Condition> conditions;      // each column once
};

struct Leaf {
  double value;
  Path path;
};

// The trees as dbarts returns them: one row per node, from the top down, left branch first
struct Nodes {
  const int* var;       // column of the split, counted from 1, or -1 for a leaf
  const double* value;  // split point, or the leaf's value
  const double* n;      // rows of the data in the node
  const int* predictor; // for each column of X, the predictor it belongs to, counted from 1
};

// Adds one split to a path: rows that pass have above < x and x <= up_to
void add_split(Path& path, int column, int predictor, double share, double above, double up_to) {
  size_t place = 0;
  while (place < path.predictors.size() && path.predictors[place].predictor != predictor) place++;
  if (place == path.predictors.size()) path.predictors.push_back({predictor, 1.0});
  path.predictors[place].share *= share;

  for (Condition& c : path.conditions) {
    if (c.column == column) {  // already on the path, so narrow it
      c.above = std::max(c.above, above);
      c.up_to = std::min(c.up_to, up_to);
      return;
    }
  }
  path.conditions.push_back({column, static_cast<int>(place), above, up_to});
}

// Collects the leaves below `node`. Returns the position of the first node after this branch
int collect_leaves(const Nodes& nodes, int node, int end, const Path& path, std::vector<Leaf>& leaves) {
  if (node >= end) Rcpp::stop("A tree is incomplete: a branch has no leaf.");
  if (nodes.var[node] < 1) {
    leaves.push_back({nodes.value[node], path});
    return node + 1;
  }
  const int column = nodes.var[node] - 1;
  const int predictor = nodes.predictor[column] - 1;
  const double split = nodes.value[node];

  const int left = node + 1;
  if (left >= end) Rcpp::stop("A tree is incomplete: a split has no branches.");
  Path left_path = path;
  add_split(left_path, column, predictor, nodes.n[left] / nodes.n[node], R_NegInf, split);
  const int right = collect_leaves(nodes, left, end, left_path, leaves);

  if (right >= end) Rcpp::stop("A tree is incomplete: a split has no right branch.");
  Path right_path = path;
  add_split(right_path, column, predictor, nodes.n[right] / nodes.n[node], split, R_PosInf);
  return collect_leaves(nodes, right, end, right_path, leaves);
}

// Adds one leaf's signed interaction values to `signed_values`: rows x predictors x predictors
void add_leaf(const Leaf& leaf, const Rcpp::NumericMatrix& X, size_t n_predictors, std::vector<double>& signed_values) {
  const std::vector<PathPredictor>& path = leaf.path.predictors;
  const int m = path.size();
  if (m < 2) return;  // one predictor cannot interact
  const size_t rows = X.nrow();

  // SHAP's weight for a subset of size s of the other m - 2 predictors: s! (m - s - 2)! / (m - 1)!
  std::vector<double> weight(m - 1);
  weight[0] = 1.0 / (m - 1);
  for (int s = 0; s < m - 2; s++) weight[s + 1] = weight[s] * (s + 1) / (m - 2 - s);

  std::vector<double> passes(m);           // o: 1 if this row passes the predictor's splits, 0 if not
  std::vector<double> subset_sum(m - 1);   // for each size s, the sum over subsets of that size

  for (size_t row = 0; row < rows; row++) {
    std::fill(passes.begin(), passes.end(), 1.0);
    for (const Condition& c : leaf.path.conditions) {
      const double x = X(row, c.column);
      passes[c.place] *= (x > c.above && x <= c.up_to) ? 1.0 : 0.0;
    }
    for (int i = 0; i < m; i++) {
      for (int j = i + 1; j < m; j++) {
        // Bring in the other predictors one at a time. Each is either in the subset (factor o) or not (factor z)
        std::fill(subset_sum.begin(), subset_sum.end(), 0.0);
        subset_sum[0] = 1.0;
        int others = 0;
        for (int k = 0; k < m; k++) {
          if (k == i || k == j) continue;
          others++;
          for (int s = others; s > 0; s--) {
            subset_sum[s] = subset_sum[s] * path[k].share + subset_sum[s - 1] * passes[k];
          }
          subset_sum[0] *= path[k].share;
        }
        double weighted = 0.0;
        for (int s = 0; s <= m - 2; s++) weighted += weight[s] * subset_sum[s];

        const double joint = (passes[i] - path[i].share) * (passes[j] - path[j].share);
        const size_t a = std::min(path[i].predictor, path[j].predictor);
        const size_t b = std::max(path[i].predictor, path[j].predictor);
        signed_values[row + rows * (a + n_predictors * b)] += 0.5 * leaf.value * joint * weighted;
      }
    }
  }
}

// Adds up the signed values over the trees of each draw, and hands them to `use` one draw at a time.
// `draw` counts from 1, and the nodes of each draw and each tree are next to each other
template <typename Use>
void for_each_draw(const Rcpp::IntegerVector& draw, const Nodes& nodes, const Rcpp::NumericMatrix& X,
                   size_t n_predictors, Use use) {
  const int n_nodes = draw.size();
  std::vector<double> signed_values(X.nrow() * n_predictors * n_predictors);  // rows x predictors x predictors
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
      for (const Leaf& leaf : leaves) add_leaf(leaf, X, n_predictors, signed_values);
    }
    use(d - 1, signed_values);
  }
}

// The score of every pair in every draw: draws x predictors x predictors.
// `predictor` gives the predictor of each column of X, counted from 1
// [[Rcpp::export]]
Rcpp::NumericVector score_trees_cpp(Rcpp::IntegerVector draw, Rcpp::IntegerVector var, Rcpp::NumericVector value,
                                    Rcpp::NumericVector n, Rcpp::NumericMatrix X, Rcpp::IntegerVector predictor,
                                    int n_draws) {
  const size_t rows = X.nrow(), p = Rcpp::max(predictor);
  const Nodes nodes = {var.begin(), value.begin(), n.begin(), predictor.begin()};
  Rcpp::NumericVector scores(Rcpp::Dimension(n_draws, p, p));  // starts at 0

  for_each_draw(draw, nodes, X, p, [&](int d, const std::vector<double>& signed_values) {
    // take the absolute value and average over rows
    for (size_t a = 0; a < p; a++) {
      for (size_t b = a + 1; b < p; b++) {
        double total = 0.0;
        for (size_t row = 0; row < rows; row++) total += std::fabs(signed_values[row + rows * (a + p * b)]);
        scores[d + n_draws * (a + p * b)] = total / rows;
        scores[d + n_draws * (b + p * a)] = total / rows;
      }
    }
  });
  return scores;
}

// The signed values of one pair, before the absolute value and the average: rows x draws.
// `first` and `second` are predictors, counted from 1
// [[Rcpp::export]]
Rcpp::NumericMatrix pair_values_cpp(Rcpp::IntegerVector draw, Rcpp::IntegerVector var, Rcpp::NumericVector value,
                                    Rcpp::NumericVector n, Rcpp::NumericMatrix X, Rcpp::IntegerVector predictor,
                                    int n_draws, int first, int second) {
  const size_t rows = X.nrow(), p = Rcpp::max(predictor);
  const size_t a = std::min(first, second) - 1, b = std::max(first, second) - 1;
  const Nodes nodes = {var.begin(), value.begin(), n.begin(), predictor.begin()};
  Rcpp::NumericMatrix values(rows, n_draws);  // starts at 0

  for_each_draw(draw, nodes, X, p, [&](int d, const std::vector<double>& signed_values) {
    for (size_t row = 0; row < rows; row++) values(row, d) = signed_values[row + rows * (a + p * b)];
  });
  return values;
}

// What the trees look like: the number of splits of every tree, and for every two predictors, the number of trees that
// use both on the way to one leaf (`trees`) and the number of draws with at least one such tree (`draws`). The diagonal
// counts the trees and draws that use a predictor at all
// [[Rcpp::export]]
Rcpp::List describe_trees_cpp(Rcpp::IntegerVector draw, Rcpp::IntegerVector var, Rcpp::NumericVector value,
                              Rcpp::NumericVector n, Rcpp::IntegerVector predictor) {
  const int n_nodes = draw.size(), p = Rcpp::max(predictor);
  const Nodes nodes = {var.begin(), value.begin(), n.begin(), predictor.begin()};
  std::vector<int> splits;
  Rcpp::IntegerMatrix trees(p, p), draws(p, p);  // start at 0
  std::vector<int> last_tree(p * p, -1), last_draw(p * p, -1);  // so that each tree and draw counts once
  std::vector<Leaf> leaves;

  int node = 0;
  while (node < n_nodes) {
    const int tree = splits.size(), d = draw[node];
    leaves.clear();
    node = collect_leaves(nodes, node, n_nodes, {}, leaves);
    splits.push_back(leaves.size() - 1);
    for (const Leaf& leaf : leaves) {
      for (const PathPredictor& a : leaf.path.predictors) {
        for (const PathPredictor& b : leaf.path.predictors) {
          const int cell = a.predictor + p * b.predictor;
          if (last_tree[cell] != tree) trees[cell]++;
          if (last_draw[cell] != d) draws[cell]++;
          last_tree[cell] = tree;
          last_draw[cell] = d;
        }
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("splits") = Rcpp::wrap(splits), Rcpp::Named("trees") = trees,
                            Rcpp::Named("draws") = draws);
}
