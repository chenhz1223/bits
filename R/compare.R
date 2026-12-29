#' Compare the interaction scores of two pairs
#'
#' Shows how much higher one pair scores than another, and in how many posterior draws. This answers a question that
#' two overlapping intervals in a plot cannot: the scores of two pairs in the same draw belong together, so the
#' difference is taken within each draw.
#'
#' @param fit A fit from [fit_interaction()].
#' @param pair1,pair2 The two pairs, each as the names of two predictors, such as `c("dose", "marker")`. The order of
#'   the two names does not matter.
#' @param margin The smallest difference that matters to you, in the units of the scores. Differences up to
#'   `margin` count as the same, also a difference of exactly `margin` in either direction.
#' @param level Width of the interval for the difference, such as 0.95 for a 95% interval.
#' @param x A comparison from `compare_pairs()`.
#' @param ... Not used.
#'
#' @details
#' **This compares scores, and does not test an interaction.** It says which pair scores higher in the fitted model.
#' Even a clear difference does not show that the higher pair really interacts. The scores can also favor a wrong
#' pair, for example one with many categories: see [summary.bits_fit()].
#'
#' **Choose the two pairs before you look at the scores.** The highest pair of many is partly highest by chance, so
#' comparing it with another one makes the difference look clearer than it is.
#'
#' **Check the chains.** If `chain_low` and `chain_high` are far apart, a new fit could give another difference. See
#' [diagnose_interactions()], which explains these numbers.
#'
#' The scores of a yes/no outcome are on the probit scale, so the difference is too.
#'
#' @return A data frame with one row, which prints as a table with one line per statistic. Its columns are:
#' * `pair1`, `pair2`: the two pairs.
#' * `difference`: the average of the score of `pair1` minus the score of `pair2`.
#' * `lower`, `upper`: the posterior quantiles at the ends of the interval for the difference.
#' * `p_higher`, `p_same`, `p_lower`: the share of draws in which `pair1` scores higher by more than `margin`, in
#'   which the two differ by at most `margin`, and in which `pair1` scores lower by more than `margin`. In the table,
#'   they are called P(pair1 > pair2), P(pair1 = pair2) and P(pair1 < pair2). With a `margin` of 0, `p_same` is
#'   mostly the draws in which both pairs score 0. A larger `margin` appears in the names.
#' * `mcse`: the Monte Carlo standard error of `difference`: how far it may be off because the number of draws is
#'   limited.
#' * `chain_low`, `chain_high`: the lowest and the highest average difference among the chains.
#' * `rhat`, `ess_bulk`, `ess_tail`: whether the chains agree on the difference. The table does not show them.
#'
#' `mcse`, `rhat`, `ess_bulk` and `ess_tail` need the package `posterior`, and are `NA` without it. They and
#' the chain means are also `NA` if a fit from version 0.3 does not say which draws belong to which chain.
#'
#' @examplesIf interactive()
#' # x3 and x4 interact
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200), x4 = rnorm(200))
#' d$y <- d$x1 + d$x2 + d$x3 * d$x4 + rnorm(200, 0, 0.3)
#'
#' fit <- fit_interaction(y ~ x1 + x2 + x3 + x4, d)
#' compare_pairs(fit, c("x3", "x4"), c("x1", "x2"))
#' @export
compare_pairs <- function(fit, pair1, pair2, margin = 0, level = 0.95) {
  if (!inherits(fit, "bits_fit")) stop("`fit` must be a fit from fit_interaction().", call. = FALSE)
  if (!is.numeric(margin) || length(margin) != 1 || !is.finite(margin) || margin < 0) {
    stop("`margin` must be one number, 0 or higher.", call. = FALSE)
  }
  check_level(level)
  first <- score_column(fit, pair1, "pair1")
  second <- score_column(fit, pair2, "pair2")
  if (first == second) stop("`pair1` and `pair2` are the same pair.", call. = FALSE)

  difference <- fit$scores[[first]] - fit$scores[[second]]
  ends <- quantile(difference, c((1 - level) / 2, (1 + level) / 2), names = FALSE)
  chains <- fit_info(fit)$chains
  by_chain <- chain_numbers(matrix(difference, ncol = if (is.na(chains)) 1 else chains))
  if (is.na(chains)) by_chain[] <- NA_real_  # all of these numbers depend on which draws belong together
  result <- data.frame(pair1 = names(fit$scores)[first], pair2 = names(fit$scores)[second],
                       difference = mean(difference), lower = ends[1], upper = ends[2],
                       p_higher = mean(difference > margin), p_same = mean(abs(difference) <= margin),
                       p_lower = mean(difference < -margin),
                       by_chain[c("mcse", "chain_low", "chain_high", "rhat", "ess_bulk", "ess_tail")])
  attr(result, "about") <- list(margin = margin, level = level, draws = length(difference),
                              units = fit_info(fit)$units, chains_known = !is.na(chains))
  class(result) <- c("bits_comparison", "data.frame")
  result
}

# The column of `scores` that belongs to a pair, given as two names in any order
score_column <- function(fit, pair, argument) {
  numbers <- pair_numbers(fit, pair, argument)
  table <- scored_pairs(fit)
  column <- which(table$first == max(numbers) & table$second == min(numbers))
  if (length(column) == 0) {
    stop("The pair in `", argument, "` was not scored. ", some_pairs_line(fit), call. = FALSE)
  }
  column
}

# The numbers of the two predictors that a user named, in the user's order
pair_numbers <- function(fit, pair, argument) {
  numbers <- match(pair, names(fit$predictors))
  if (length(pair) != 2 || anyNA(numbers) || numbers[1] == numbers[2]) {
    stop("`", argument, "` must name two different predictors of the fit: ",
         paste(names(fit$predictors), collapse = ", "), ".", call. = FALSE)
  }
  numbers
}

#' @rdname compare_pairs
#' @export
print.bits_comparison <- function(x, ...) {
  about <- attr(x, "about")
  if (is.null(about) || nrow(x) != 1) return(NextMethod())  # not the whole result
  scores <- c(x$difference, x$lower, x$upper, x$mcse, x$chain_low, x$chain_high)
  # the same number of decimals for all scores: at least 3 digits for the largest and 1 for the MCSE
  largest <- max(abs(scores), na.rm = TRUE)
  decimals <- if (largest > 0) max(0, 2 - floor(log10(largest)), -floor(log10(x$mcse)), na.rm = TRUE) else 3
  scores <- sprintf("%.*f", as.integer(decimals), scores)
  ends <- paste0("(", format(100 * c(1 - about$level, 1 + about$level) / 2, trim = TRUE), "%)")
  # the margin becomes part of the names, so that the shares still say what they are
  margin <- format(about$margin)
  names <- if (about$margin == 0) c("P(pair1 > pair2)", "P(pair1 = pair2)", "P(pair1 < pair2)")
           else paste0(c("P(pair1 > pair2 + ", "P(|difference| <= ", "P(pair1 < pair2 - "), margin, ")")
  gap <- c("", "")  # an empty line between the groups of rows
  table <- rbind(c("Statistic", "Estimate"),
                 c("Mean score difference", scores[1]),
                 c(paste("Lower posterior quantile", ends[1]), scores[2]),
                 c(paste("Upper posterior quantile", ends[2]), scores[3]),
                 gap,
                 cbind(names, sprintf("%.3f", c(x$p_higher, x$p_same, x$p_lower))),
                 if (!is.na(x$mcse) || !is.na(x$chain_low)) gap,
                 if (!is.na(x$mcse)) c("MCSE of mean difference", scores[4]),
                 if (!is.na(x$chain_low)) rbind(c("Lowest chain mean difference", scores[5]),
                                                c("Highest chain mean difference", scores[6])))
  cat("Pair 1    ", x$pair1, "\nPair 2    ", x$pair2, "\n\nScore difference = Pair 1 - Pair 2\n\n", sep = "")
  lines <- paste0(format(table[, 1]), "  ", format(table[, 2], justify = "right"))
  cat(sub(" +$", "", lines), "", sep = "\n")
  if (!is.na(about$units)) cat("Scores are in the ", about$units, ". ", sep = "")
  cat("P() is the share of the ", about$draws, " posterior draws.\n",
      "This compares scores in the fitted model. It does not test whether either pair really interacts.\n", sep = "")
  if (!about$chains_known) {
    cat("This fit does not say which draws belong to which chain, so nothing is known about the Monte Carlo error.\n")
  } else if (!requireNamespace("posterior", quietly = TRUE)) cat("Install the package `posterior` to see the MCSE.\n")
  invisible(x)
}
