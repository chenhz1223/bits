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

// The number of a pair of predictors, counted from 0, in the order of pair_table() in R: first all pairs of the first
// of the `p` predictors, then the other pairs of the second, and so on
size_t pair_number(size_t a, size_t b, size_t p) {
  if (a > b) std::swap(a, b);
  return a * p - a * (a + 1) / 2 + b - a - 1;
}

// The signed values of one draw. A draw's trees combine only some of the pairs, so only those get a column of values.
// The columns are used again for the next draw
struct DrawValues {
  size_t rows, n_predictors;
  std::vector<size_t> chosen;  // the numbers of the pairs to compute, from low to high. Empty for all pairs
  std::vector<double> values;  // one value per row for each pair in `used`, in the same order
  std::vector<size_t> used;    // the results with values in this draw. There is one result per chosen pair
  std::vector<int> place;      // where each result is in `used`, or -1 if it is not

  DrawValues(size_t rows, size_t p, const std::vector<size_t>& chosen)
      : rows(rows), n_predictors(p), chosen(chosen), place(chosen.empty() ? p * (p - 1) / 2 : chosen.size(), -1) {}

  // Which result belongs to predictors a and b, or -1 if the pair was not chosen. Searching the chosen pairs avoids a
  // table of all pairs
  long long result(size_t a, size_t b) const {
    const size_t pair = pair_number(a, b, n_predictors);
    if (chosen.empty()) return pair;
    const auto found = std::lower_bound(chosen.begin(), chosen.end(), pair);
    return found != chosen.end() && *found == pair ? found - chosen.begin() : -1;
  }

  void clear() {
    std::fill_n(values.begin(), rows * used.size(), 0.0);
    for (size_t result : used) place[result] = -1;
    used.clear();
  }
  // The values of a result. Asking for another one can move them, so use the pointer first
  double* column(size_t result) {
    if (place[result] < 0) {
      place[result] = used.size();
      used.push_back(result);
      if (values.size() < rows * used.size()) values.resize(rows * used.size());  // new values are 0
    }
    return &values[rows * place[result]];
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
  if (!draw_values.chosen.empty()) {  // skip leaves without a chosen pair
    bool found = false;
    for (int i = 0; i < m && !found; i++) {
      for (int j = i + 1; j < m && !found; j++) found = draw_values.result(path[i].predictor, path[j].predictor) >= 0;
    }
    if (!found) return;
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
    const double both = stored[0], just_a = stored[1], just_b = stored[2], neither = stored[3];
    double* values = draw_values.column(draw_values.result(path[0].predictor, path[1].predictor));
    for (size_t row = 0; row < rows; row++) {
      const bool passes_a = (x[row] > a.above) & (x[row] <= a.up_to);
      const bool passes_b = (y[row] > b.above) & (y[row] <= b.up_to);
      // choosing twice between two values is faster than looking one up in a table
      const double if_a = passes_b ? both : just_a, if_not_a = passes_b ? just_b : neither;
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
      const long long result = draw_values.result(path[i].predictor, path[j].predictor);
      if (result < 0) continue;
      double* values = draw_values.column(result);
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
// `draw` counts from 1, and the nodes of each draw and each tree are next to each other. `chosen` has
// the numbers of the pairs to compute, from low to high, and is empty for all pairs
template <typename Use>
void for_each_draw(const Rcpp::IntegerVector& draw, const Nodes& nodes, const Rcpp::NumericMatrix& X,
                   size_t n_predictors, const std::vector<size_t>& chosen, Use use) {
  const int n_nodes = draw.size();
  DrawValues draw_values(X.nrow(), n_predictors, chosen);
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

// The score of each chosen pair in every draw: a list with one vector of draws per pair, in the order of
// pair_table() in R. `chosen` has the rows of the pairs in that table, from low to high, or is empty for all pairs.
// `predictor` gives the predictor of each column of X, counted from 1. The scores of each draw are multiplied by its
// value in `scale`
// [[Rcpp::export]]
Rcpp::List score_trees_cpp(Rcpp::IntegerVector draw, Rcpp::IntegerVector var, Rcpp::NumericVector value,
                           Rcpp::NumericVector n, Rcpp::NumericMatrix X, Rcpp::IntegerVector predictor,
                           int n_draws, Rcpp::NumericVector scale, Rcpp::NumericVector chosen) {
  const size_t rows = X.nrow(), p = Rcpp::max(predictor);
  const Nodes nodes = {var.begin(), value.begin(), n.begin(), predictor.begin()};
  std::vector<size_t> numbers;  // counted from 0
  for (double row : chosen) numbers.push_back(static_cast<size_t>(row) - 1);
  const size_t n_results = numbers.empty() ? p * (p - 1) / 2 : numbers.size();
  Rcpp::List scores(n_results);
  std::vector<double*> columns(n_results);
  for (size_t k = 0; k < n_results; k++) {
    Rcpp::NumericVector column(n_draws);  // starts at 0
    scores[k] = column;
    columns[k] = column.begin();
  }

  for_each_draw(draw, nodes, X, p, numbers, [&](int d, const DrawValues& draw_values) {
    // take the absolute value and average over rows. Pairs that no tree combines keep the score 0
    for (size_t k = 0; k < draw_values.used.size(); k++) {
      const double* values = &draw_values.values[rows * k];
      double total = 0.0;
      for (size_t row = 0; row < rows; row++) total += std::fabs(values[row]);
      columns[draw_values.used[k]][d] = total / rows * scale[d];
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
  const Nodes nodes = {var.begin(), value.begin(), n.begin(), predictor.begin()};
  const std::vector<size_t> chosen = {pair_number(first - 1, second - 1, p)};
  Rcpp::NumericMatrix values(rows, n_draws);  // starts at 0

  for_each_draw(draw, nodes, X, p, chosen, [&](int d, const DrawValues& draw_values) {
    if (draw_values.used.empty()) return;  // no tree of this draw combines the pair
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
