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
#' with 10 or 20 predictors, so `bits` does not do it. With 3 categories, 4 predictors and no interaction, the highest
#' pair included that predictor in 94 of 100 other datasets, although only half of the pairs did.
#' If a predictor with more than two categories is in a pair with the highest average or the most first places, a note
#' under the table says so, except with `categories = "separate"`.
#'
#' **The highest pair is not always clearly ahead.** In 4,800 simulated datasets in which the effect of a treatment
#' changed in a nonlinear way with one patient characteristic, the real pair had the highest average score in 89.7%. But
#' it ranked first in more than half of the draws in only 77.1%.
#'
#' A pair with a score of 0 in a draw does not count as first or in the top there. The column `first`
#' can therefore add up to less than 1. Pairs that tie for a place all get it, so the column can also add up to
#' more than 1.
#'
#' The pair with the highest average score is not always the one that ranks first most often. For example, a pair with
#' a very high score in a few draws can have the highest average, while another pair is slightly ahead in most draws.
#' The rows are in the order of the average score. If the two pairs differ, a note under the printed table names both.
#' Notes also say when several pairs share the highest average or the most first places, in how many draws no pair
#' scored above 0, and in how many several pairs tied for first.
#'
#' If only some pairs were scored, with `pairs_with` in [fit_interaction()], the ranking is among these pairs. A pair
#' then never has lower shares `first` and `top3` than among all pairs, and a note says which pairs were scored.
#'
#' `first_se` estimates the Monte Carlo uncertainty of the share `first`: how exact it is with a limited number of
#' draws. A large value warns of an unstable ranking. It is the standard error of the share: the standard deviation
#' of the share between the chains, divided by the square root of the number of chains. It estimates how much
#' the share would vary if the whole fit were repeated with other seeds. In our simulation, the share of the
#' highest pair in a second fit was within 3 standard errors of the first in 91% to 95% of the datasets. It is
#' a rough guide, above all with few chains: with 4 chains, datasets with an unstable ranking had a larger
#' `first_se` than stable ones in only 74.5% of comparisons, just below the 75% we had asked for beforehand.
#' A small value does not prove that the ranking is stable.
#'
#' **How long to run the sampler.** Start with the default 4 chains. If [diagnose_interactions()] shows that the chains
#' disagree, run longer chains, with more `warmup` and more `draws`. If the chains agree but `first_se` is still too
#' large for your question, add more `chains`. We fitted 100 simulated datasets with 200 rows and 10 predictors twice
#' with each setting, using different seeds. The first-place shares counted as repeatable if none of them changed by
#' more than 0.10. The leader is the pair with the highest average score. As many draws were thrown away as were kept:
#'
#' | Chains x draws | Repeatable first-place shares | Same leader | Real pair led | Median split R-hat (original) | Seconds |
#' |---|---|---|---|---|---|
#' | 4 x 1,000 (default) | 76 of 100 | 75 of 100 | 43 of 80 | 1.10 | 1.3 |
#' | 4 x 2,500 | 88 of 100 | 82 of 100 | 45 of 80 | 1.04 | 3.4 |
#' | 10 x 1,000 | 85 of 100 | 83 of 100 | 42 of 80 | 1.12 | 3.3 |
#' | 4 x 10,000 | 94 of 100 | 96 of 100 | 45 of 80 | 1.01 | 13.7 |
#' | 40 x 1,000 | 98 of 100 | 91 of 100 | 45 of 80 | 1.14 | 12.7 |
#'
#' For about the same time, long chains and many chains did similarly well, but only long chains lowered R-hat. This
#' is the original R-hat of the leader, not the newer one that [diagnose_interactions()] shows. Both settings found the
#' real pair in the same 45 datasets. The order "longer first, then more" is our judgment. We did not test it as a
#' procedure.
#'
#' **To check a ranking directly**, fit the model again with another `seed` and use [compare_rankings()].
#'
#' **Repeatable shares do not fix the leader.** With 40 chains, the leader still changed in 9 of the 98 datasets with
#' repeatable shares. With the default settings, it changed in 19 of 76.
#'
#' The default settings gave repeatable shares in 76 of these 100 datasets, in 144 of all 200 datasets of that study,
#' and in 65 of 100 new datasets in a second study.
#'
#' The intervals describe the spread of the draws. In our simulations they often missed the true score,
#' so do not read them as reliable 95% intervals.
#'
#' If a fit from version 0.3 does not say which draws belong to which chain, `first_se` is `NA`.
#'
#' @return A data frame, which prints with the notes described above. Its columns are:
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
  check_level(level)
  check_whole_number(top, "top")
  scores <- object$scores
  ends <- vapply(scores, quantile, numeric(2), probs = c((1 - level) / 2, (1 + level) / 2), names = FALSE)
  chains <- fit_info(object)$chains
  places <- count_places(scores, chains, top)

  result <- data.frame(pair = names(scores), mean = mean_scores(scores), lower = ends[1, ], upper = ends[2, ],
                       first = places$first, in_top = places$in_top)
  names(result)[6] <- paste0("top", top)
  result$first_se <- share_error(places$first_by_chain)
  result <- result[order(-result$mean), ]
  rownames(result) <- NULL
  # about the whole fit, for the notes under the printed table
  highest_mean <- result$pair[leaders(result$mean)]
  highest_first <- result$pair[leaders(result$first)]
  many <- many_categories(object, union(highest_mean, highest_first))
  attr(result, "ranking") <- list(no_first = places$no_first, tied_first = places$tied_first,
                                  highest_mean = highest_mean, highest_first = highest_first, many_categories = many,
                                  some_pairs = some_pairs_line(object),
                                  chains_known = !is.na(chains))
  class(result) <- c("bits_summary", "data.frame")
  result
}

# Which values are the highest, without those that are 0. Several if they tie, so that the order of the pairs never
# decides. Rounding differs between computers in the last digits, so nearly equal values count as equal
leaders <- function(values) which(values > 0 & values >= max(values) * (1 - 1e-12))

# For each of the given pairs, the predictors with more than two categories and their numbers of categories
many_categories <- function(fit, pairs) {
  numbers <- scored_pairs(fit)
  counts <- lengths(lapply(fit$predictors, `[[`, "categories"))
  found <- lapply(match(pairs, names(fit$scores)), function(k) {
    in_pair <- counts[c(numbers$first[k], numbers$second[k])]
    in_pair[in_pair > 2]
  })
  stats::setNames(found, pairs)
}

# The place of each pair in each draw, 1 for the highest score. `scores` is draws x pairs, and so is the result. Pairs
# with the same score share the better place, and a score of 0 never gets a place, so it is Inf. Some scripts in
# the repository bits-simulations use this function too
rank_pairs <- function(scores) {
  values <- t(as.matrix(scores))  # pairs x draws, so that the pairs of a draw are next to each other
  # sort all draws at once, which is much faster than calling rank() for each draw
  sorted <- order(col(values), -values, method = "radix")
  position <- rep(seq_len(nrow(values)), ncol(values))
  ordered <- values[sorted]
  tied <- position > 1 & ordered == c(NA, ordered[-length(ordered)])
  best <- cummax(ifelse(tied, 0L, seq_along(sorted)))  # where each group of tied pairs starts
  place <- values
  place[sorted] <- position[best]
  place[values == 0] <- Inf
  place <- t(place)
  rownames(place) <- NULL
  place
}

# The average score of each pair. A copy of all scores as one matrix, which colMeans() makes, would need much memory
mean_scores <- function(scores) vapply(scores, function(x) .colMeans(x, length(x), 1), 0)

# How often each pair ranks first and in the top, as shares of the draws. The draws are ranked in blocks of 200, because
# ranking all of them at once needs several times the memory of the scores. The result has, for each pair:
# `first` and `in_top`, `sole` for the draws in which it ranks first alone, and `first_by_chain` with one
# row per chain, or NULL if the chains are not known,
# and for the whole fit: the shares of draws in which no pair ranks first (`no_first`), or several do (`tied_first`)
count_places <- function(scores, chains, top = 1) {
  n <- nrow(scores)
  parts <- if (is.na(chains)) 1 else chains
  chain <- rep(seq_len(parts), each = n / parts)
  first <- matrix(0, parts, ncol(scores))
  in_top <- sole <- numeric(ncol(scores))
  none <- several <- 0
  # a block never holds draws from two chains
  for (rows in split(seq_len(n), list(ceiling(seq_len(n) / 200), chain), drop = TRUE)) {
    place <- rank_pairs(do.call(cbind, lapply(scores, `[`, rows)))
    is_first <- place == 1
    first[chain[rows[1]], ] <- first[chain[rows[1]], ] + colSums(is_first)
    in_top <- in_top + colSums(place <= top)
    winners <- rowSums(is_first)
    sole <- sole + colSums(is_first & winners == 1)
    none <- none + sum(winners == 0)
    several <- several + sum(winners > 1)
  }
  list(first = colSums(first) / n, in_top = in_top / n, sole = sole / n,
       first_by_chain = if (!is.na(chains)) first / (n / chains), no_first = none / n, tied_first = several / n)
}

#' @export
print.bits_summary <- function(x, ...) {
  NextMethod()
  notes <- ranking_notes(x)
  if (length(notes)) cat("", notes, sep = "\n")
  invisible(x)
}

# what a reader of the ranking table could miss, one line each. Empty if there is nothing to say
ranking_notes <- function(ranking) {
  about <- attr(ranking, "ranking")
  if (is.null(about)) return(character())  # some columns were taken out of the table
  if (about$no_first == 1) {
    return(c(about$some_pairs,
             "No positive pair scores: no pair scored above 0 in any draw, so there is no ranking."))
  }
  percent <- function(share) paste0(signif(100 * share, 2), "%")
  listed <- function(pairs) paste0("`", pairs, "`", collapse = " and ")
  one_mean <- length(about$highest_mean) == 1
  one_first <- length(about$highest_first) == 1
  c(about$some_pairs,
    if (about$no_first > 0) paste0("No pair scored above 0 in ", percent(about$no_first), " of the draws."),
    if (about$tied_first > 0) paste0("Several pairs tied for first in ", percent(about$tied_first),
                                     " of the draws. Each of them counts as first."),
    if (!any(about$highest_mean %in% about$highest_first)) {
      paste0(listed(about$highest_mean), if (one_mean) " has" else " share", " the highest average score, but ",
             listed(about$highest_first), if (one_first) " ranks" else " rank", " first in more draws.")
    } else {
      c(if (!one_mean) paste(listed(about$highest_mean), "share the highest average score."),
        if (!one_first) paste(listed(about$highest_first), "rank first in the same number of draws."))
    },
    unlist(lapply(names(about$many_categories), function(pair) {
      counts <- about$many_categories[[pair]]
      if (length(counts) == 0) return(NULL)
      place <- if (pair %in% about$highest_first) "ranks first" else "has the highest average score"
      paste0("`", pair, "` ", place, ", but ",
             paste0("`", names(counts), "` has ", counts, " categories", collapse = " and "),
             ". Pairs involving predictors with several categories can rank unusually high even without an ",
             "interaction. See ?summary.bits_fit.")
    })),
    if (!about$chains_known) {
      "This fit does not say which draws belong to which chain, so `first_se` is missing."
    })
}

# For each pair, the standard error of the share of draws in which it ranks first, from the spread between chains.
# `shares` has the share of each chain (rows) for each pair (columns), or is NULL if the chains are not known
share_error <- function(shares) {
  if (is.null(shares) || nrow(shares) < 2) return(NA_real_)
  apply(shares, 2, stats::sd) / sqrt(nrow(shares))
}
