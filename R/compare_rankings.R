#' Compare the rankings of two fits
#'
#' Shows whether two fits rank the pairs in the same way. Use it to see if a ranking repeats: fit the same model to the
#' same data again with another `seed`, and compare the two fits.
#'
#' @param fit1,fit2 Two fits from [fit_interaction()] with the same scored predictors.
#' @param top How many places count as the top.
#' @param x A comparison from `compare_rankings()`.
#' @param n How many pairs to print.
#' @param ... Not used.
#'
#' @details
#' **Look at the shares and not only at the leader.** The leader is the pair with the highest average score. Two fits
#' can have the same leader while another pair ranks first much more often in one of them. Shares can also be close
#' while the leader changes. We fitted 100 simulated datasets with 200 rows and 10 predictors twice with the default
#' settings. In 76 of them, no share for ranking first changed by more than 0.10, but in 19 of these 76 the leader
#' changed.
#'
#' **There is no pass or fail.** The 0.10 is the limit we chose for that simulation. How large a change matters
#' depends on your question. If the rankings differ too much, see [diagnose_interactions()] and "How long to run the
#' sampler" in [summary.bits_fit()].
#'
#' **A repeatable ranking is not evidence for an interaction.** Two fits can agree on a pair that does not interact,
#' for example when predictors are correlated or have many categories.
#'
#' **Two fits that are not alike can be compared too**, for example with different numbers of draws. A note then
#' says what differs between them: the formula, the type of outcome, the tree settings, the number of rows, the values
#' of the scored predictors, or the sampling. A change in the ranking can then come from that difference. If the scored
#' predictors differ, the function stops, because the pairs would then compete with different other pairs.
#'
#' **Not every difference in the data is noticed.** A fit does not keep the values of the outcome, of the groups, or of
#' predictors outside `bart()`. If only those differ, there is no note, unless both fits have the same seed.
#' With `keep_trees = FALSE`, a fit does not keep the values of the scored predictors either, and a note says that they
#' could not be compared.
#'
#' **Use another seed to see whether a ranking repeats.** With the same seed, the same model and data should give the
#' same scores, and a note reminds you of that. If the average scores or the shares differ anyway, the note says to
#' check the data and the package versions, or it names another number of `cores`. A repeated fit of a model with groups
#' can also differ slightly.
#'
#' @return A data frame with one row per pair. The order of the rows follows the average of `mean1` and `mean2`. Its
#' columns are:
#' * `pair`: the two predictors, named as in `fit1`.
#' * `rank1`, `rank2`: the place of the pair by its average score in each fit. Pairs with the same average share the
#'   better place. A pair that scores 0 in every draw has no place, so it is `NA`.
#' * `mean1`, `mean2`: the average score in each fit.
#' * `first1`, `first2`: the share of draws in which the pair ranks first in each fit, as in [summary.bits_fit()].
#' * `change`: `first2` minus `first1`.
#'
#' It prints with the highest pair of each fit, the largest change of a share, and the number of pairs that are in the
#' top of both fits. If several pairs tie for the last place in the top, all of them count.
#'
#' @seealso [diagnose_interactions()] to compare the chains within one fit, and [compare_pairs()] to compare two pairs.
#'
#' @examplesIf interactive()
#' # x3 and x4 interact
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200), x4 = rnorm(200))
#' d$y <- d$x1 + d$x2 + d$x3 * d$x4 + rnorm(200, 0, 0.3)
#'
#' fit1 <- fit_interaction(y ~ x1 + x2 + x3 + x4, d, seed = 1)
#' fit2 <- fit_interaction(y ~ x1 + x2 + x3 + x4, d, seed = 2)
#' compare_rankings(fit1, fit2)
#' @export
compare_rankings <- function(fit1, fit2, top = 3) {
  if (!inherits(fit1, "bits_fit")) stop("`fit1` must be a fit from fit_interaction().", call. = FALSE)
  if (!inherits(fit2, "bits_fit")) stop("`fit2` must be a fit from fit_interaction().", call. = FALSE)
  check_whole_number(top, "top")
  names <- names(fit1$predictors)
  only <- c(setdiff(names, names(fit2$predictors)), setdiff(names(fit2$predictors), names))
  if (length(only) > 0) {
    settings <- c(fit1$settings$categories, fit2$settings$categories)
    stop("The two fits must have the same scored predictors. Only one of them has: ", paste(only, collapse = ", "), ".",
         if (length(unique(settings)) > 1) " The fits also have different settings for `categories`.", call. = FALSE)
  }
  # with categories = "separate", `site.A` can be a category in one fit and a column of the data in the other
  meaning <- cbind(predictor_origin(fit1), predictor_origin(fit2)[match(names, names(fit2$predictors))])
  other <- which(meaning[, 1] != meaning[, 2])  # NA for fits from before version 0.4, which do not say it
  if (length(other) > 0) {
    stop("The two fits must have the same scored predictors. These have the same name but are not the same: ",
         paste(names[other], collapse = ", "), ".", call. = FALSE)
  }

  # The same pair can be another column in the second fit, and its two names can be the other way round
  pairs <- scored_pairs(fit1)
  pairs2 <- scored_pairs(fit2)
  numbers <- match(names, names(fit2$predictors))  # the number of each predictor in the second fit
  a <- numbers[pairs$first]
  b <- numbers[pairs$second]
  column <- match(paste(pmax(a, b), pmin(a, b)), paste(pairs2$first, pairs2$second))
  if (nrow(pairs) != nrow(pairs2) || anyNA(column)) {
    stop("Different pairs were scored in the two fits, so their rankings cannot be compared. Use the same ",
         "`pairs_with` in both.", call. = FALSE)
  }
  mean1 <- unname(mean_scores(fit1$scores))
  mean2 <- unname(mean_scores(fit2$scores))[column]
  first1 <- count_places(fit1$scores, NA)$first
  first2 <- count_places(fit2$scores, NA)$first[column]
  result <- data.frame(pair = pairs$pair, rank1 = mean_place(mean1), rank2 = mean_place(mean2), mean1 = mean1,
                       mean2 = mean2, first1 = first1, first2 = first2, change = first2 - first1)
  result <- result[order(-(mean1 + mean2)), ]
  rownames(result) <- NULL
  in_top1 <- result$rank1 %in% seq_len(top)
  in_top2 <- result$rank2 %in% seq_len(top)
  same_seed <- identical(fit1$settings$seed + 0, fit2$settings$seed + 0)
  # equal averages are not enough: a pair can still rank first in more draws in one of the fits
  same_summaries <- isTRUE(all.equal(mean1, mean2)) && isTRUE(all.equal(first1, first2))
  attr(result, "about") <- list(pairs = nrow(result), top = top, in_top = c(sum(in_top1), sum(in_top2)),
                                in_both = sum(in_top1 & in_top2),
                                leaders1 = result$pair[leaders(result$mean1)],
                                leaders2 = result$pair[leaders(result$mean2)],
                                largest = max(abs(result$change)), changed = result$pair[leaders(abs(result$change))],
                                differences = fit_differences(fit1, fit2, cores = same_seed && !same_summaries),
                                some_pairs = some_pairs_line(fit1), same_seed = same_seed,
                                same_summaries = same_summaries,
                                values_known = !is.null(fit1$X) && !is.null(fit2$X))
  class(result) <- c("bits_rankings", "data.frame")
  result
}

# What each scored predictor stands for, as text: a variable of the data, or one category of it. NA if the fit does not
# say it
predictor_origin <- function(fit) {
  variables <- fit_info(fit)$variables
  if (!is.list(variables)) return(rep(NA_character_, length(fit$predictors)))
  if (!identical(fit$settings$categories, "separate")) return(paste("variable", names(fit$predictors)))
  origin <- column_origin(variables)
  ifelse(is.na(origin$category), paste("variable", origin$variable),
         paste("category", origin$category, "of", origin$variable))
}

# The place of each average score, 1 for the highest. Nearly equal averages share the better place, as in leaders()
mean_place <- function(means) {
  # findInterval() counts the averages that are not clearly higher. Sorting once is much faster than comparing all pairs
  place <- length(means) + 1L - findInterval(means, sort(means * (1 - 1e-12)))
  place[means == 0] <- NA
  names(place) <- names(means)
  place
}

# What differs between two fits with the same scored predictors, apart from the seed. Empty if nothing does. A fit from
# version 0.3 does not know its type of outcome. `cores` can change the random numbers, just as another seed does. So it
# is only of interest if the seed is the same and the results are not
fit_differences <- function(fit1, fit2, cores = FALSE) {
  both <- function(name, value1, value2) {
    if (is.null(value1) || is.null(value2) || is.na(value1) || is.na(value2) || value1 == value2) return(NULL)
    paste0(name, " (", format(value1), " and ", format(value2), ")")
  }
  setting <- function(name) both(paste0("`", name, "`"), fit1$settings[[name]], fit2$settings[[name]])
  optional <- function(name) {
    value <- function(fit) {
      x <- fit$settings[[name]]
      if (is.null(x)) "default" else format(x, digits = 15)
    }
    both(paste0("`", name, "`"), value(fit1), value(fit2))
  }
  rows <- both("the number of rows", fit_info(fit1)$rows, fit_info(fit2)$rows)
  c(if (!identical(fit1$formula, fit2$formula)) "the formula",
    both("the type of outcome", fit_info(fit1)$outcome_type, fit_info(fit2)$outcome_type),
    unlist(lapply(c("power", "base", "n_trees"), setting)),
    optional("k"), optional("adapt_delta"), rows,
    if (is.null(rows) && !same_predictors(fit1, fit2)) "the values of the predictors",
    unlist(lapply(c("chains", "warmup", "draws", if (cores) "cores"), setting)))
}

# Do two fits have the same predictor values in the same rows? The columns can be in another order. Without the values,
# which a fit with `keep_trees = FALSE` does not have, only the categories are compared
same_predictors <- function(fit1, fit2) {
  known <- !is.null(fit1$X) && !is.null(fit2$X)
  all(vapply(names(fit1$predictors), function(name) {
    part1 <- fit1$predictors[[name]]
    part2 <- fit2$predictors[[name]]
    identical(part1$categories, part2$categories) &&
      (!known || identical(unname(fit1$X[, part1$columns]), unname(fit2$X[, part2$columns])))
  }, NA))
}

#' @rdname compare_rankings
#' @export
print.bits_rankings <- function(x, n = 5, ...) {
  about <- attr(x, "about")
  columns <- c("pair", "rank1", "rank2", "mean1", "mean2", "first1", "first2", "change")
  if (is.null(about) || !identical(names(x), columns) || nrow(x) != about$pairs) {
    return(NextMethod())  # not the whole result
  }
  check_whole_number(n, "n")
  # a few names, and how many more there are
  listed <- function(pairs) {
    more <- length(pairs) - 3
    paste0(paste(utils::head(pairs, 3), collapse = ", "), if (more > 0) paste0(" and ", more, " more"))
  }
  leader <- function(pairs) {
    if (length(pairs) == 0) "no pair above 0" else paste0(listed(pairs), if (length(pairs) > 1) " (tied)")
  }
  same <- setequal(about$leaders1, about$leaders2)
  labels <- format(c("Highest average score", "Largest change in `first`", paste("In the top", about$top, "of both")))
  leaders <- if (same) paste(leader(about$leaders1), "in both fits")
             else paste0(leader(about$leaders1), " in fit 1, ", leader(about$leaders2), " in fit 2")
  largest <- paste0(sprintf("%.3f", about$largest), if (about$largest > 0) paste0(" (", listed(about$changed), ")"))
  in_both <- paste0(about$in_both, if (about$in_both == 1) " pair" else " pairs", " (", about$in_top[1], " in fit 1, ",
                    about$in_top[2], " in fit 2)")
  cat(paste0(labels, "  ", c(leaders, largest, in_both)), "", sep = "\n")

  shown <- as.data.frame(utils::head(x, n))
  # the same number of decimals for all averages, with 3 digits for the largest
  largest <- max(shown$mean1, shown$mean2)
  decimals <- if (largest > 0) max(0, 2 - floor(log10(largest))) else 3
  fixed <- function(values, decimals) sprintf("%.*f", as.integer(decimals), round(values, decimals) + 0)
  shown[4:5] <- lapply(shown[4:5], fixed, decimals)
  shown[6:8] <- lapply(shown[6:8], fixed, 3)
  shown[2:3] <- lapply(shown[2:3], function(place) ifelse(is.na(place), "-", place))
  print.data.frame(shown, row.names = FALSE)
  more <- nrow(x) - nrow(shown)
  if (more > 0) cat("(", more, if (more == 1) " more pair)\n" else " more pairs)\n", sep = "")

  cat("\n", if (!is.null(about$some_pairs)) paste0(about$some_pairs, "\n"), sep = "")
  if (length(about$differences) > 0) {
    cat("The fits differ in ", paste(about$differences, collapse = ", "), ". This can change the ranking too.\n",
        sep = "")
  } else if (about$same_seed && !about$same_summaries) {
    cat("Both fits used the same seed, but their average scores or first-place shares differ. Check the data and\n",
        "the package versions.\n", sep = "")
  }
  if (about$same_seed) {
    cat("With the same seed, this does not show whether the ranking repeats. Fit the same model to the same data\n",
        "with another seed.\n", sep = "")
  }
  if (!about$values_known) {
    cat("The predictor values could not be compared, because a fit with `keep_trees = FALSE` does not keep them.\n")
  }
  cat("A repeatable ranking can still favor a pair that does not interact.\n")
  invisible(x)
}
