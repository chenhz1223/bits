#' @useDynLib bits, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

# The score of every pair in every draw: a list with one vector of draws per pair, in the order of pair_table(). With
# `chosen`, the rows of some pairs in pair_table() from low to high, only these pairs are scored and in the list.
# The scores are on BART's own scale, multiplied by `scale`, which has one factor per chain.
# `trees` has a row per node, with the columns posterior_sample (1, 2, ...), tree, n, var and value.
# Within a tree, the nodes must be in the order dbarts returns them. `X` is the table the trees were fitted on.
# `predictor` gives the predictor number of each column of `X`. By default, each column is a predictor of its own
score_trees <- function(trees, X, predictor = seq_len(ncol(X)), scale = 1, chosen = numeric()) {
  input <- cpp_input(trees, X, predictor)
  # each draw uses the factor of its chain
  do.call(score_trees_cpp, c(input, list(scale = rep(scale, each = input$n_draws / length(scale)),
                                        chosen = chosen)))
}

# The signed value of one pair for every row and draw, on BART's own scale: rows x draws. The average of the absolute
# values in a column is the pair's score in that draw. `pair` holds two predictor numbers
pair_values <- function(trees, X, pair, predictor = seq_len(ncol(X))) {
  do.call(pair_values_cpp, c(cpp_input(trees, X, predictor), first = pair[1], second = pair[2]))
}

# Checks and arranges trees and predictors for the C++ functions
cpp_input <- function(trees, X, predictor) {
  # order() keeps the nodes of a tree in their original order
  o <- order(trees$posterior_sample, trees$tree)
  if (max(trees$var) > ncol(X)) stop("The trees use more predictors than `X` has.")
  storage.mode(X) <- "double"
  list(draw = as.integer(trees$posterior_sample[o]), var = as.integer(trees$var[o]), value = as.double(trees$value[o]),
       n = as.double(trees$n[o]), X = X, predictor = as.integer(predictor), n_draws = max(trees$posterior_sample))
}
