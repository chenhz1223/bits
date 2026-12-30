# Simulated data: y = x1 + x2 + b * x3 * x4 + noise, plus an effect for each of 10 groups
sim_data <- function(n = 150, b = 1, group_sd = 0, seed = 1) {
  set.seed(seed)
  d <- data.frame(x1 = rnorm(n), x2 = rnorm(n), x3 = rnorm(n), x4 = rnorm(n),
                  g = factor(rep(1:10, length.out = n)))
  d$y <- d$x1 + d$x2 + b * d$x3 * d$x4 + rnorm(10, 0, group_sd)[d$g] + rnorm(n, 0, 0.3)
  d
}

# calc.interaction() with few trees, to keep the tests short, and without its printed progress
scores <- function(formula, data, n_trees = 10) {
  capture.output(r <- calc.interaction(formula, data, n_trees = n_trees))
  r
}

# Runs calc.interaction() without the scoring step and returns the trees and predictors it would score
passed_to_shap <- function(formula, data, n_trees = 10) {
  seen <- NULL
  local_mocked_bindings(score_trees = function(trees, X, predictor, scale, chosen) {
    seen <<- list(trees = trees, X = X)
    rep(list(numeric(length(unique(trees$posterior_sample)))), choose(max(predictor), 2))
  })
  seen$result <- scores(formula, data, n_trees)
  c(seen["trees"], seen["X"], list(result = seen$result))
}

# The scores of score_trees() as draws x predictors x predictors, like the saved Python scores. The diagonal is 0
score_array <- function(trees, X, predictor = seq_len(ncol(X))) {
  scores <- score_trees(trees, X, predictor)
  pairs <- pair_table(seq_len(max(predictor)))
  result <- array(0, c(length(scores[[1]]), max(predictor), max(predictor)))
  for (k in seq_along(scores)) {
    result[, pairs$first[k], pairs$second[k]] <- scores[[k]]
    result[, pairs$second[k], pairs$first[k]] <- scores[[k]]
  }
  result
}

# largest difference between two sets of pair scores, on BART's own scale. The diagonal is not an interaction
largest_gap <- function(a, b) {
  pairs <- array(rep(row(diag(dim(a)[2])) != col(diag(dim(a)[2])), each = dim(a)[1]), dim(a))
  max(abs(a - b)[pairs])
}
