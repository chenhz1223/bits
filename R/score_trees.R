#' @useDynLib bits, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# One score per draw and pair, on BART's own scale: draws x predictors x predictors. The diagonal is 0.
# `trees` has a row per node, with the columns posterior_sample (1, 2, ...), tree, n, var and value.
# Within a tree, the nodes must be in the order dbarts returns them. `X` is the table the trees were fitted on
score_trees <- function(trees, X) {
  # order() keeps the nodes of a tree in their original order
  trees <- trees[order(trees$posterior_sample, trees$tree), ]
  if (max(trees$var) > ncol(X)) stop("The trees use more predictors than `X` has.")
  storage.mode(X) <- "double"
  score_trees_cpp(as.integer(trees$posterior_sample), as.integer(trees$var), as.double(trees$value),
                  as.double(trees$n), X, max(trees$posterior_sample))
}
