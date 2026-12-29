// SHAP interaction scores for BART trees, computed one leaf at a time.
// Called from score_trees() in R/score_trees.R
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <deque>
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

// Calls `visit` for each leaf below `node`, from left to right. `work` has one path per depth, which is used again for
// every branch, so that memory is not requested each time. It is a deque because its elements stay in place when it
// grows. Returns the position of the first node after this branch
template <typename Visit>
int visit_leaves(const Nodes& nodes, int node, int end, std::deque<Leaf>& work, size_t depth, const Visit& visit) {
  if (node >= end) Rcpp::stop("A tree is incomplete: a branch has no leaf.");
  Leaf& here = work[depth];
  if (nodes.var[node] < 1) {
    here.value = nodes.value[node];
    visit(here);
    return node + 1;
  }
  const int column = nodes.var[node] - 1;
  const int predictor = nodes.predictor[column] - 1;
  const double split = nodes.value[node];

  const int left = node + 1;
  if (left >= end) Rcpp::stop("A tree is incomplete: a split has no branches.");
  if (work.size() == depth + 1) work.emplace_back();
  Path& child = work[depth + 1].path;
  child = here.path;
  add_split(child, column, predictor, nodes.n[left] / nodes.n[node], R_NegInf, split);
  const int right = visit_leaves(nodes, left, end, work, depth + 1, visit);

  if (right >= end) Rcpp::stop("A tree is incomplete: a split has no right branch.");
  child = here.path;
  add_split(child, column, predictor, nodes.n[right] / nodes.n[node], split, R_PosInf);
  return visit_leaves(nodes, right, end, work, depth + 1, visit);
}

// The signed interaction value of predictors i and j on the path to a leaf, for a row that passes the splits of each
// predictor (1) or not (0), as given in `passes`. `subset_sum` is working space
double pair_value(const Leaf& leaf, const std::vector<double>& passes, const std::vector<double>& weight, int i, int j,
                  std::vector<double>& subset_sum) {
  const std::vector<PathPredictor>& path = leaf.path.predictors;
  const int m = path.size();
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
  return 0.5 * leaf.value * joint * weighted;
}

// The signed values of one draw: rows x pairs of predictors. A draw's trees combine only some of the pairs, so
// `used` lists the ones with values, and only those need to be cleared and added up
struct DrawValues {
  size_t rows, n_predictors;
  int only;                    // the one pair to compute, or -1 for all pairs
  std::vector<double> values;  // rows x predictors x predictors, or only `rows` values for one pair
  std::vector<int> used;
  std::vector<char> is_used;

  DrawValues(size_t rows, size_t p, int only)
      : rows(rows), n_predictors(p), only(only), values(rows * (only < 0 ? p * p : 1)),
        is_used(only < 0 ? p * p : 1) {}

  void clear() {
    for (int pair : used) {
      std::fill_n(values.begin() + rows * pair, rows, 0.0);
      is_used[pair] = 0;
    }
    used.clear();
  }
  double* column(int pair) {
    if (only >= 0) pair = 0;  // add_leaf() asks for no other pair, so its values are the first and only column
    if (!is_used[pair]) {
      is_used[pair] = 1;
      used.push_back(pair);
    }
    return &values[rows * pair];
  }
};

// Adds one leaf's signed interaction values to `draw_values`.
// The value depends only on which predictors' splits a row passes. A path with m predictors has 2^m such patterns,
// usually far fewer than there are rows, so each pattern is computed once and looked up for every row
void add_leaf(const Leaf& leaf, const Rcpp::NumericMatrix& X, DrawValues& draw_values) {
  const std::vector<PathPredictor>& path = leaf.path.predictors;
  const int m = path.size();
  if (m < 2) return;  // one predictor cannot interact
  if (m > 31) Rcpp::stop("A path to a leaf uses more than 31 predictors.");
  if (draw_values.only >= 0) {  // skip leaves without the one pair
    int found = 0;
    for (const PathPredictor& k : path) {
      found += k.predictor == draw_values.only % int(draw_values.n_predictors) ||
               k.predictor == draw_values.only / int(draw_values.n_predictors);
    }
    if (found < 2) return;
  }
  const size_t rows = X.nrow();

  // A shortcut for the most common path with an interaction: two predictors with one condition each. There are no other
  // predictors to sum over, so a row can only add one of four values. They are computed before the loop, in the same
  // order as in pair_value(). Inside the loop, a compiler may join the multiplication with the addition, which rounds
  // differently. Two trees that cancel exactly could then leave a tiny positive score, which would get a rank
  if (m == 2 && leaf.path.conditions.size() == 2) {
    const Condition& a = leaf.path.conditions[0];
    const Condition& b = leaf.path.conditions[1];
    const double* x = &X(0, a.column);
    const double* y = &X(0, b.column);
    const double share_a = path[0].share, share_b = path[1].share, half = 0.5 * leaf.value;
    auto value_if = [&](double passes_a, double passes_b) {
      return half * ((passes_a - share_a) * (passes_b - share_b));
    };
    // volatile: the compiler must round and store the four values, and cannot move their calculation into the loop
    const volatile double stored[4] = {value_if(1, 1), value_if(1, 0), value_if(0, 1), value_if(0, 0)};
    const double both = stored[0], only_a = stored[1], only_b = stored[2], neither = stored[3];
    double* values = draw_values.column(std::min(path[0].predictor, path[1].predictor) +
                                        draw_values.n_predictors * std::max(path[0].predictor, path[1].predictor));
    for (size_t row = 0; row < rows; row++) {
      const bool passes_a = (x[row] > a.above) & (x[row] <= a.up_to);
      const bool passes_b = (y[row] > b.above) & (y[row] <= b.up_to);
      // choosing twice between two values is faster than looking one up in a table
      const double if_a = passes_b ? both : only_a, if_not_a = passes_b ? only_b : neither;
      values[row] += passes_a ? if_a : if_not_a;
    }
    return;
  }

  // SHAP's weight for a subset of size s of the other m - 2 predictors: s! (m - s - 2)! / (m - 1)!
  std::vector<double> weight(m - 1);
  weight[0] = 1.0 / (m - 1);
  for (int s = 0; s < m - 2; s++) weight[s + 1] = weight[s] * (s + 1) / (m - 2 - s);

  // The pattern of each row: bit k is 1 if the row fails a split of predictor k
  std::vector<unsigned> pattern(rows, 0);
  for (const Condition& c : leaf.path.conditions) {
    const double* x = &X(0, c.column);
    const unsigned bit = 1u << c.place;
    // `&` instead of `&&`, because it avoids a jump in the code that the processor often guesses wrong
    for (size_t row = 0; row < rows; row++) pattern[row] |= bit * !((x[row] > c.above) & (x[row] <= c.up_to));
  }

  std::vector<double> passes(m), subset_sum(m - 1);
  auto value_of = [&](unsigned pattern, int i, int j) {
    for (int k = 0; k < m; k++) passes[k] = (pattern >> k) & 1u ? 0.0 : 1.0;
    return pair_value(leaf, passes, weight, i, j, subset_sum);
  };
  const size_t n_patterns = size_t(1) << m;
  std::vector<double> table(n_patterns <= rows ? n_patterns : 0);

  for (int i = 0; i < m; i++) {
    for (int j = i + 1; j < m; j++) {
      const int a = std::min(path[i].predictor, path[j].predictor), b = std::max(path[i].predictor, path[j].predictor);
      const int pair = a + draw_values.n_predictors * b;
      if (draw_values.only >= 0 && pair != draw_values.only) continue;
      double* values = draw_values.column(pair);
      if (!table.empty()) {
        for (size_t t = 0; t < n_patterns; t++) table[t] = value_of(t, i, j);
        for (size_t row = 0; row < rows; row++) values[row] += table[pattern[row]];
      } else {
        for (size_t row = 0; row < rows; row++) values[row] += value_of(pattern[row], i, j);
      }
    }
  }
}

// Adds up the signed values over the trees of each draw, and hands them to `use` one draw at a time.
// `draw` counts from 1, and the nodes of each draw and each tree are next to each other. `only` is one pair, as
// a + n_predictors * b with a < b, or -1 for all pairs
template <typename Use>
void for_each_draw(const Rcpp::IntegerVector& draw, const Nodes& nodes, const Rcpp::NumericMatrix& X,
                   size_t n_predictors, int only, Use use) {
  const int n_nodes = draw.size();
  DrawValues draw_values(X.nrow(), n_predictors, only);
  std::deque<Leaf> work(1);

  int node = 0;
  while (node < n_nodes) {
    Rcpp::checkUserInterrupt();
    const int d = draw[node];
    int end = node;
    while (end < n_nodes && draw[end] == d) end++;

    draw_values.clear();
    while (node < end) {
      // Trees without a split or with one split cannot hold an interaction, so skip them. Incomplete trees go on to
      // visit_leaves(), which stops with an error
      if (nodes.var[node] < 1) {
        ++node;
        continue;
      }
      if (end - node >= 3 && nodes.var[node + 1] < 1 && nodes.var[node + 2] < 1) {
        node += 3;
        continue;
      }
      node = visit_leaves(nodes, node, end, work, 0, [&](const Leaf& leaf) {
        add_leaf(leaf, X, draw_values);
      });
    }
    use(d - 1, draw_values);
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

  for_each_draw(draw, nodes, X, p, -1, [&](int d, const DrawValues& draw_values) {
    // take the absolute value and average over rows. Pairs that no tree combines keep the score 0
    for (int pair : draw_values.used) {
      const double* values = &draw_values.values[rows * pair];
      double total = 0.0;
      for (size_t row = 0; row < rows; row++) total += std::fabs(values[row]);
      const size_t a = pair % p, b = pair / p;
      scores[d + n_draws * (a + p * b)] = total / rows;
      scores[d + n_draws * (b + p * a)] = total / rows;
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

  const int pair = a + p * b;
  for_each_draw(draw, nodes, X, p, pair, [&](int d, const DrawValues& draw_values) {
    for (size_t row = 0; row < rows; row++) values(row, d) = draw_values.values[row];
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
  std::deque<Leaf> work(1);

  int node = 0;
  while (node < n_nodes) {
    const int tree = splits.size(), d = draw[node];
    int n_leaves = 0;
    node = visit_leaves(nodes, node, n_nodes, work, 0, [&](const Leaf& leaf) {
      ++n_leaves;
      for (const PathPredictor& a : leaf.path.predictors) {
        for (const PathPredictor& b : leaf.path.predictors) {
          const int cell = a.predictor + p * b.predictor;
          if (last_tree[cell] != tree) trees[cell]++;
          if (last_draw[cell] != d) draws[cell]++;
          last_tree[cell] = tree;
          last_draw[cell] = d;
        }
      }
    });
    splits.push_back(n_leaves - 1);
  }
  return Rcpp::List::create(Rcpp::Named("splits") = Rcpp::wrap(splits), Rcpp::Named("trees") = trees,
                            Rcpp::Named("draws") = draws);
}
