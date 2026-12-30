// Evaluate the tree component at treatment 1 and 0 using the same row and draw.
#include <Rcpp.h>
#include <climits>
#include <vector>

// [[Rcpp::export]]
Rcpp::NumericMatrix contrast_cpp(Rcpp::IntegerVector draw, Rcpp::IntegerVector tree,
                                 Rcpp::IntegerVector var, Rcpp::NumericVector value,
                                 Rcpp::NumericMatrix X, int treatment,
                                 Rcpp::NumericVector scale, bool center) {
  const R_xlen_t nodes = draw.size();
  if (!nodes || tree.size() != nodes || var.size() != nodes || value.size() != nodes ||
      treatment < 1 || treatment > X.ncol() || X.nrow() == 0 || scale.size() == 0 ||
      scale.size() > INT_MAX || nodes > INT_MAX) Rcpp::stop("Invalid tree dimensions.");
  const int draws = scale.size();
  Rcpp::NumericMatrix result(X.nrow(), draws);
  std::vector<int> right, roots;
  int last_draw = 0;
  for (int start = 0; start < nodes; ) {
    if (start % 1024 == 0) Rcpp::checkUserInterrupt();
    const int id = draw[start];
    if (id < 1 || id > draws || (id != last_draw && id != last_draw + 1))
      Rcpp::stop("Invalid posterior draw sequence.");
    last_draw = id;
    int end = start + 1;
    while (end < nodes && draw[end] == id && tree[end] == tree[start]) ++end;

    // A reverse preorder scan finds both child roots before their parent.
    // Validate each tree before following any child indices.
    roots.clear();
    right.resize(end - start);
    bool relevant = false;
    for (int j = end - 1; j >= start; --j) {
      if (!R_finite(value[j])) Rcpp::stop("Non-finite node value.");
      if (var[j] != -1) {
        if (var[j] < 1 || var[j] > X.ncol() || roots.size() < 2)
          Rcpp::stop("Invalid split or missing child.");
        roots.pop_back(); // left child is j + 1
        right[j - start] = roots.back();
        roots.pop_back();
        if (var[j] == treatment) relevant = true;
      }
      roots.push_back(j);
    }
    if (roots.size() != 1) Rcpp::stop("Unexpected extra nodes in a tree.");
    if (relevant) {
      for (int row = 0; row < X.nrow(); ++row) {
        auto leaf = [&](double arm) {
          int j = start;
          while (var[j] != -1) {
            double x = var[j] == treatment ? arm : X(row, var[j] - 1);
            j = x <= value[j] ? j + 1 : right[j - start];
          }
          return value[j];
        };
        result(row, id - 1) += (leaf(1.0) - leaf(0.0)) * scale[id - 1];
      }
    }
    start = end;
  }
  if (last_draw != draws) Rcpp::stop("Missing posterior draws.");
  if (center) {
    for (int d = 0; d < draws; ++d) {
      double sum = 0.0;
      for (int i = 0; i < X.nrow(); ++i) sum += result(i, d);
      const double mean = sum / X.nrow();
      for (int i = 0; i < X.nrow(); ++i) result(i, d) -= mean;
    }
  }
  return result;
}
