#' Show what the trees in a fit look like
#'
#' Shows how large the trees are, which predictors they split on, and which pairs of predictors they combine.
#' This helps to understand the scores: a tree can only hold an interaction if it uses two predictors on the
#' way to the same leaf.
#'
#' @param fit A fit from [fit_interaction()].
#' @param x A tree summary from `tree_summary()`.
#' @param ... Not used.
#'
#' @details
#' All posterior draws are counted together. A tree without splits gives every row the same value, a tree with
#' one split holds an effect of one predictor, and only trees with two or more splits can hold an interaction.
#'
#' A draw in which no tree combines a pair gives that pair a score of 0. So if `draws` is low for a pair, many
#' of its scores are 0.
#'
#' **This is not a ranking of importance.** BART also makes splits that change the prediction very little. A
#' categorical predictor with more than two categories has one column per category, so BART splits on it more
#' often. Use [summary.bits_fit()] to see how strongly the pairs interact.
#'
#' @return `tree_summary()` returns a list with three data frames:
#' * `sizes`: for each number of splits, the share of the trees that have it.
#' * `predictors`: for each predictor, its share of all splits (`splits`) and the share of the trees that use
#'   it (`trees`).
#' * `pairs`: for each pair, the average number of trees per draw that use both predictors on the way to the
#'   same leaf (`trees`), and the share of draws with at least one such tree (`draws`).
#'
#' @examplesIf interactive()
#' # x3 and x4 interact
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200), x4 = rnorm(200))
#' d$y <- d$x1 + d$x2 + d$x3 * d$x4 + rnorm(200, 0, 0.3)
#'
#' fit <- fit_interaction(y ~ x1 + x2 + x3 + x4, d)
#' tree_summary(fit)
#' @export
tree_summary <- function(fit) {
  if (!inherits(fit, "bits_fit")) stop("`fit` must be a fit from fit_interaction().", call. = FALSE)
  check_trees(fit, "tree_summary()")
  predictor <- predictor_numbers(fit$predictors)
  counts <- do.call(describe_trees_cpp, cpp_input(fit$trees, fit$X, predictor)[c("draw", "var", "value", "n",
                                                                                 "predictor")])
  names <- names(fit$predictors)
  n_trees <- length(counts$splits)
  n_draws <- nrow(fit$scores)

  sizes <- table(factor(counts$splits, levels = 0:max(counts$splits)))
  split_on <- factor(predictor[fit$trees$var[fit$trees$var > 0]], levels = seq_along(names))
  used <- data.frame(predictor = names, splits = as.vector(table(split_on)) / max(1, length(split_on)),
                     trees = diag(counts$trees) / n_trees)
  numbers <- pair_table(names)
  place <- cbind(numbers$first, numbers$second)
  pairs <- data.frame(pair = numbers$pair, trees = counts$trees[place] / n_draws,
                      draws = counts$draws[place] / n_draws)
  used <- used[order(-used$splits), ]
  pairs <- pairs[order(-pairs$trees), ]
  rownames(used) <- rownames(pairs) <- NULL
  structure(list(sizes = data.frame(splits = 0:max(counts$splits), trees = as.vector(sizes) / n_trees),
                 predictors = used, pairs = pairs),
            class = "bits_trees")
}

#' @rdname tree_summary
#' @export
print.bits_trees <- function(x, ...) {
  shown <- utils::head(x$pairs, 5)
  # show the few large trees together
  large <- x$sizes$splits >= 4
  sizes <- c(x$sizes$trees[!large], if (any(large)) sum(x$sizes$trees[large]))
  names(sizes) <- c(x$sizes$splits[!large], if (any(large)) "4 or more")
  percent <- function(share) paste0(format(round(100 * share, 1), nsmall = 1), "%")
  cat("Trees by number of splits. Only trees with 2 or more can hold an interaction:\n")
  print(noquote(stats::setNames(percent(sizes), names(sizes))))
  cat("\nHow often each predictor is used, as a share of all splits and of all trees:\n")
  print(transform(x$predictors, splits = percent(x$predictors$splits), trees = percent(x$predictors$trees)),
        row.names = FALSE)
  cat("\nPairs used together on the way to a leaf, the first ", nrow(shown), " of ", nrow(x$pairs),
      ". `trees` is the average number of trees\nper draw, and `draws` the share of draws with at least one:\n",
      sep = "")
  print(transform(shown, trees = round(shown$trees, 2), draws = percent(shown$draws)), row.names = FALSE)
  cat("\nThis does not measure importance. For the strength of the interactions, use summary() on the fit.\n")
  invisible(x)
}
