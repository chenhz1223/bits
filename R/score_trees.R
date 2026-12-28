#' @useDynLib bits, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# One score per draw and pair, on BART's own scale: draws x predictors x predictors. The diagonal is 0.
# `trees` has a row per node, with the columns posterior_sample (1, 2, ...), tree, n, var and value.
# Within a tree, the nodes must be in the order dbarts returns them. `X` is the table the trees were fitted on
score_trees <- function(trees, X) {
  do.call(score_trees_cpp, cpp_input(trees, X))
}

# The signed value of one pair for every row and draw, on BART's own scale: rows x draws. The average of the absolute
# values in a column is the pair's score in that draw. `columns` are the two column numbers in `X`
pair_values <- function(trees, X, columns) {
  do.call(pair_values_cpp, c(cpp_input(trees, X), first = columns[1], second = columns[2]))
}

# Checks and arranges trees and predictors for the C++ functions
cpp_input <- function(trees, X) {
  # order() keeps the nodes of a tree in their original order
  trees <- trees[order(trees$posterior_sample, trees$tree), ]
  if (max(trees$var) > ncol(X)) stop("The trees use more predictors than `X` has.")
  storage.mode(X) <- "double"
  list(draw = as.integer(trees$posterior_sample), var = as.integer(trees$var), value = as.double(trees$value),
       n = as.double(trees$n), X = X, n_draws = max(trees$posterior_sample))
}
