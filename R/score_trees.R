#' @useDynLib bits, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# One score per draw and pair, on BART's own scale: draws x predictors x predictors. The diagonal is 0.
# `trees` has a row per node, with the columns posterior_sample (1, 2, ...), tree, n, var and value.
# Within a tree, the nodes must be in the order dbarts returns them. `X` is the table the trees were fitted on.
# `predictor` gives the predictor number of each column of `X`. By default, each column is a predictor of its own
score_trees <- function(trees, X, predictor = seq_len(ncol(X))) {
  do.call(score_trees_cpp, cpp_input(trees, X, predictor))
}

# The signed value of one pair for every row and draw, on BART's own scale: rows x draws. The average of the absolute
# values in a column is the pair's score in that draw. `pair` holds two predictor numbers
pair_values <- function(trees, X, pair, predictor = seq_len(ncol(X))) {
  do.call(pair_values_cpp, c(cpp_input(trees, X, predictor), first = pair[1], second = pair[2]))
}

# Checks and arranges trees and predictors for the C++ functions
cpp_input <- function(trees, X, predictor) {
  # order() keeps the nodes of a tree in their original order
  trees <- trees[order(trees$posterior_sample, trees$tree), ]
  if (max(trees$var) > ncol(X)) stop("The trees use more predictors than `X` has.")
  storage.mode(X) <- "double"
  list(draw = as.integer(trees$posterior_sample), var = as.integer(trees$var), value = as.double(trees$value),
       n = as.double(trees$n), X = X, predictor = as.integer(predictor), n_draws = max(trees$posterior_sample))
}
