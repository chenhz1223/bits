# A slow second opinion for the tests: SHAP interaction values written straight from their definition, in plain R.
# It shares no code or shortcuts with the Python or C++ versions.

# One tree as nested lists. Rows of `tree` go from the top down, left branch first, as dbarts returns them
nest_tree <- function(tree) {
  row <- 0
  read_node <- function() {
    row <<- row + 1
    node <- as.list(tree[row, c("n", "var", "value")])
    if (node$var > 0) {
      node$left <- read_node()
      node$right <- read_node()
    }
    node
  }
  read_node()
}

# The tree's prediction for each row of X when only the variables in `known` are known.
# At a split on any other variable, average the two branches by how many rows of the data went each way
predict_known <- function(node, X, known) {
  if (node$var < 1) return(rep(node$value, nrow(X)))
  left <- predict_known(node$left, X, known)
  right <- predict_known(node$right, X, known)
  if (node$var %in% known) return(ifelse(X[, node$var] <= node$value, left, right))
  (node$left$n * left + node$right$n * right) / node$n
}

# All subsets of a set of variable numbers, including the empty one
subsets <- function(set) {
  lapply(seq_len(2^length(set)) - 1, function(k) set[bitwAnd(k, 2^(seq_along(set) - 1)) > 0])
}

# Signed interaction values of one tree: rows x predictors x predictors. The diagonal is left at 0.
# `predictor` gives the predictor number of each column of X. All columns of a predictor are known, or none of them
slow_shap_tree <- function(tree, X, predictor = seq_len(ncol(X))) {
  out <- array(0, c(nrow(X), max(predictor), max(predictor)))
  used <- sort(unique(predictor[tree$var[tree$var > 0]]))
  m <- length(used)
  if (m < 2) return(out)
  node <- nest_tree(tree)
  predict <- function(known) predict_known(node, X, which(predictor %in% known))
  for (i in used) for (j in used[used > i]) {
    for (S in subsets(setdiff(used, c(i, j)))) {
      weight <- factorial(length(S)) * factorial(m - length(S) - 2) / factorial(m - 1)
      # what i and j add together, beyond what each adds alone
      joint <- predict(c(S, i, j)) - predict(c(S, i)) - predict(c(S, j)) + predict(S)
      out[, i, j] <- out[, i, j] + weight * joint / 2
    }
    out[, j, i] <- out[, i, j]
  }
  out
}

# Scores as in calc.interaction(), on BART's own scale: draws x predictors x predictors
slow_scores <- function(trees, X, predictor = seq_len(ncol(X))) {
  draws <- split(trees, trees$posterior_sample)
  scores <- lapply(draws, function(draw) {
    signed <- Reduce(`+`, lapply(split(draw, draw$tree), function(tree) slow_shap_tree(tree, X, predictor)))
    apply(abs(signed), c(2, 3), mean)
  })
  aperm(simplify2array(unname(scores)), c(3, 1, 2))
}
