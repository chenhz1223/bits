#' Rank the pairs in a fit and show how sure the ranking is
#'
#' Gives one row per pair, with the highest average score first.
#'
#' @param object A fit from [fit_interaction()].
#' @param level Width of the interval for the score, such as 0.95 for a 95% interval.
#' @param top How many places count as the top, for the column `top3`.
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
#' A higher share is still a good sign if there is an interaction. We simulated 600 datasets with one real
#' interaction, 200 rows and 4, 10 or 20 predictors. The highest share tended to be larger when it belonged to
#' the real pair than when it belonged to a wrong one: in 78% to 81% of comparisons.
#'
#' **Categorical predictors with more than two categories tend to rank too high.** BART gets one column per
#' category and splits on such a predictor more often, even if it has no effect. We simulated 300 datasets
#' without any interaction, with 200 rows. The highest pair included a predictor with 6 categories in 96%, 88%
#' and 86% of the datasets with 4, 10 and 20 predictors, although only 50%, 20% and 19% of the pairs did. So
#' look at the size of the score and not only at the rank. We also tried to correct the ranking by comparing
#' the scores with those from shuffled data. This caused many false alarms or missed most real interactions
#' with 10 or 20 predictors, so `bits` does not do it.
#'
#' A pair with a score of 0 in a draw does not count as first or in the top there. The column `first`
#' can therefore add up to less than 1.
#'
#' `first_se` warns of an unstable ranking. It is the standard error of the share `first`: the standard deviation
#' of the share between the chains, divided by the square root of the number of chains. It estimates how much
#' the share would vary if the whole fit were repeated with other seeds. In our simulation, the share of the
#' highest pair in a second fit was within 3 standard errors of the first in 91% to 95% of the datasets. It is
#' a rough guide, above all with few chains: with 4 chains, datasets with an unstable ranking had a larger
#' `first_se` than stable ones in only 74.5% of comparisons, just below the 75% we had asked for beforehand.
#' A small value does not prove that the ranking is stable.
#'
#' **For final results**, we recommend 40 chains, `fit_interaction(..., chains = 40)`. In two simulations, we
#' fitted 100 datasets with 200 rows and 10 predictors twice, with different seeds. The shares changed by at
#' most 0.10 in 76% and 65% of the datasets with the default settings, and in 98% and 99% with 40 chains, which
#' took 8 to 11 times as long. This makes the ranking more repeatable. It did not clearly find the real pair
#' more often.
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
#' * `first_se`: the standard error of `first`, from the spread between chains. It is `NA` if the fit has one
#'   chain.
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
  result$first_se <- share_error(place == 1, chains = length(object$scale))
  result <- result[order(-result$mean), ]
  rownames(result) <- NULL
  result
}

# For each pair, the standard error of the share of draws in which it ranks first, from the spread between chains.
# `first` is draws x pairs, TRUE where the pair ranks first, with the draws of each chain next to each other
share_error <- function(first, chains) {
  if (chains < 2) return(NA_real_)
  chain <- rep(seq_len(chains), each = nrow(first) / chains)
  shares <- rowsum(first + 0, chain) / (nrow(first) / chains)  # chains x pairs
  apply(shares, 2, stats::sd) / sqrt(chains)
}
