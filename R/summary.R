#' Rank the pairs in a fit and show how sure the ranking is
#'
#' Gives one row per pair, with the highest average score first.
#'
#' @param object A fit from [fit_interaction()].
#' @param level Width of the interval for the score, such as 0.95 for a 95% interval.
#' @param top How many places count as the top for the last column.
#' @param ... Not used.
#'
#' @details
#' `first` is the share of posterior draws in which the pair has the highest score of all pairs. A share
#' close to 1 means that the draws agree on the strongest pair. If even the highest share is low, the
#' draws disagree, and the order of the pairs is uncertain.
#'
#' The share is not the probability that a pair really interacts. Some pair comes first in almost every
#' draw, even when no pair interacts, and the model itself can favor a wrong pair, for example when
#' predictors are correlated. In one simulated dataset with 4 predictors and no interaction, the same
#' pair still ranked first in 57% of the draws, with a small score. The share also tends to be higher
#' when there are fewer pairs, so look at the size of the score as well.
#'
#' A pair with a score of 0 in a draw does not count as first or in the top there. The column `first`
#' can therefore add up to less than 1.
#'
#' The intervals describe the spread of the draws. In our simulations they often missed the true score,
#' so do not read them as reliable 95% intervals.
#'
#' @return A data frame with the columns:
#' * `pair`: the two predictors.
#' * `mean`: the average score over the draws.
#' * `lower`, `upper`: the ends of the interval for the score.
#' * `first`: the share of draws in which the pair ranks first.
#' * `top3`: the share of draws in which it is among the first 3. The name follows `top`.
#'
#' @examplesIf interactive()
#' # x3 and x4 interact
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200), x4 = rnorm(200))
#' d$y <- d$x1 + d$x2 + d$x3 * d$x4 + rnorm(200, 0, 0.3)
#'
#' fit <- fit_interaction(y ~ x1 + x2 + x3 + x4, d)
#' print(summary(fit), digits = 2)
#' @export
summary.bits_fit <- function(object, level = 0.95, top = 3, ...) {
  if (!is.numeric(level) || length(level) != 1 || is.na(level) || level <= 0 || level >= 1) {
    stop("`level` must be one number between 0 and 1.", call. = FALSE)
  }
  check_whole_number(top, "top")
  scores <- as.matrix(object$scores)
  ends <- apply(scores, 2, quantile, probs = c((1 - level) / 2, (1 + level) / 2), names = FALSE)
  # place of each pair in each draw: draws x pairs, 1 is the highest score
  place <- matrix(apply(-scores, 1, rank, ties.method = "min"), nrow(scores), byrow = TRUE)
  place[scores == 0] <- Inf

  result <- data.frame(pair = colnames(scores), mean = colMeans(scores), lower = ends[1, ], upper = ends[2, ],
                       first = colMeans(place == 1), in_top = colMeans(place <= top))
  names(result)[6] <- paste0("top", top)
  result <- result[order(-result$mean), ]
  rownames(result) <- NULL
  result
}
