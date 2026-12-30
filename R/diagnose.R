#' Check whether the chains agree on the interaction scores
#'
#' Shows how repeatable the scores of the highest pairs are: would the same model, fitted again with another seed, give
#' about the same scores? Needs the package `posterior`.
#'
#' @param fit A fit from [fit_interaction()].
#' @param top How many pairs to show, starting with the highest average score.
#' @param x Diagnostics from `diagnose_interactions()`.
#' @param ... Not used.
#'
#' @details
#' Each chain starts from the beginning, so the chains should give similar scores. If they don't, the scores and the
#' ranking could change in a new fit.
#'
#' **How to read it.** Compare each pair's mean score across chains: if `chain_low` and `chain_high` are far apart, the
#' score is uncertain. To judge the order of two pairs, use [compare_pairs()]. Check the spread of the within-draw
#' differences and whether the chain means of those differences agree. The ranges of two pairs can overlap here even
#' when every chain favors the same pair. `mcse` says how far the average score may be from the one that endless
#' chains would give. Compare it with the differences between pairs that matter to you.
#'
#' `plot(fit, type = "chains")` draws the average score of each chain.
#'
#' **What to do.** If `rhat` is well above 1 or the effective numbers of draws are low, use longer chains (`warmup`
#' and `draws`). If the chains agree but the share for ranking first is still uncertain, use more `chains`.
#'
#' **There is no pass or fail.** A common rule asks for an R-hat below 1.01, but BART chains often move slowly between
#' different sets of trees. We simulated 200 datasets with 200 rows and 10 predictors, and fitted each twice with the
#' default settings. In 72% of them the ranking was stable: no share for ranking first changed by more than 0.10. Yet
#' the highest pair had an R-hat above 1.01 in 95% of them (in an older form, without ranks). A limit of 1.1 would have
#' flagged 77% of the unstable rankings, but also 41% of the stable ones. In a later study with 4,800 datasets with a
#' nonlinear interaction, the R-hat that this function shows was above 1.01 for the real pair in 94% of the fits with
#' default settings, and above 1.10 in 17%.
#'
#' **Agreement is not evidence for an interaction.** Chains can agree on a pair that does not interact, for example
#' when predictors are correlated or have many categories. See [summary.bits_fit()]. It also does not show that the size
#' of a curve is right: longer chains lowered R-hat in our simulations, but the curves were hardly less flat. See
#' [plot.bits_fit()].
#'
#' All pairs are used for the ranking, also those that are not shown.
#'
#' @return A data frame with one row per pair and the columns:
#' * `pair`: the two predictors.
#' * `mean`: the average score over all draws.
#' * `mcse`: the Monte Carlo standard error of that average, from [posterior::mcse_mean()].
#' * `chain_low`, `chain_high`: the lowest and the highest average score among the chains.
#' * `first_low`, `first_high`: the lowest and the highest share of draws in which the pair ranks first, among the
#'   chains.
#' * `zero`: the share of draws in which the pair scores 0.
#' * `rhat`: compares the spread between the chains with the spread inside them, from [posterior::rhat()]. It is close
#'   to 1 if the chains agree.
#' * `ess_bulk`, `ess_tail`: how many independent draws the chains are worth, for the middle and for the ends of the
#'   scores, from [posterior::ess_bulk()] and [posterior::ess_tail()].
#' * `problem`: why numbers are missing or hard to trust, such as a chain that always gives the same score, or `NA`.
#'
#' Numbers that cannot be computed are `NA`.
#'
#' @references
#' Vehtari A, et al. (2021). Rank-normalization, folding, and localization: An improved R-hat for assessing
#' convergence of MCMC. *Bayesian Analysis*, 16(2), 667-718. \doi{10.1214/20-BA1221}
#'
#' @examplesIf interactive() && requireNamespace("posterior", quietly = TRUE)
#' # x3 and x4 interact
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200), x4 = rnorm(200))
#' d$y <- d$x1 + d$x2 + d$x3 * d$x4 + rnorm(200, 0, 0.3)
#'
#' fit <- fit_interaction(y ~ x1 + x2 + x3 + x4, d)
#' diagnose_interactions(fit)
#' @export
diagnose_interactions <- function(fit, top = 5) {
  if (!inherits(fit, "bits_fit")) stop("`fit` must be a fit from fit_interaction().", call. = FALSE)
  check_whole_number(top, "top")
  if (!requireNamespace("posterior", quietly = TRUE)) {
    stop("This function needs the package `posterior`. Install it with install.packages(\"posterior\").", call. = FALSE)
  }
  chains <- fit_info(fit)$chains
  if (is.na(chains)) {
    stop("This fit does not say which draws belong to which chain. Fit the model again.", call. = FALSE)
  }

  means <- mean_scores(fit$scores)
  shown <- utils::head(order(-means), top)
  first <- count_places(fit$scores, chains)$first_by_chain  # over all pairs, not only the ones shown
  rows <- lapply(shown, function(k) {
    diagnose_draws(matrix(fit$scores[[k]], ncol = chains), first[, k])
  })
  result <- data.frame(pair = names(fit$scores)[shown], do.call(rbind, rows))
  attr(result, "some_pairs") <- some_pairs_line(fit)
  class(result) <- c("bits_diagnostics", "data.frame")
  result
}

# One row of the table. `scores` has one row per draw and one column per chain, and `first` has the share of draws in
# which the pair ranks first, for each chain
diagnose_draws <- function(scores, first) {
  chains <- ncol(scores)
  stuck <- stuck_chains(scores)
  problem <- if (all(scores == 0)) "always scores 0"
             else if (all(scores == scores[1])) "every draw gives the same score"
             else if (stuck == chains) "each chain is constant, and the chains disagree"
             else if (stuck > 0) paste(stuck, "of", chains, "chains always",
                                       if (stuck == 1) "gives" else "give", "the same score")
             else NA_character_
  shares <- if (chains > 1) range(first) else c(NA_real_, NA_real_)
  numbers <- chain_numbers(scores)
  data.frame(mean = mean(scores), numbers[c("mcse", "chain_low", "chain_high")],
             first_low = shares[1], first_high = shares[2], zero = mean(scores == 0),
             numbers[c("rhat", "ess_bulk", "ess_tail")], problem = problem)
}

# In how many chains every draw has the same value
stuck_chains <- function(values) sum(apply(values, 2, function(x) all(x == x[1])))

# Whether the chains agree on some value, with one row per draw and one column per chain. What cannot be computed is NA
chain_numbers <- function(values) {
  several <- ncol(values) > 1  # with one chain there is nothing to compare
  averages <- if (several) range(colMeans(values)) else c(NA_real_, NA_real_)
  # for chains that are stuck at different values, posterior gives some of these numbers, but they mean nothing
  known <- requireNamespace("posterior", quietly = TRUE) && stuck_chains(values) < ncol(values)
  data.frame(chain_low = averages[1], chain_high = averages[2],
             mcse = if (known) posterior::mcse_mean(values) else NA_real_,
             rhat = if (known && several) posterior::rhat(values) else NA_real_,
             ess_bulk = if (known) posterior::ess_bulk(values) else NA_real_,
             ess_tail = if (known) posterior::ess_tail(values) else NA_real_)
}

#' @rdname diagnose_interactions
#' @export
print.bits_diagnostics <- function(x, ...) {
  shown <- as.data.frame(x)
  class(shown) <- "data.frame"
  problems <- shown$problem
  shown$problem <- NULL
  for (name in intersect(c("mean", "mcse", "chain_low", "chain_high"), names(shown))) {
    shown[[name]] <- signif(shown[[name]], 2)
  }
  for (name in intersect(c("first_low", "first_high", "zero", "rhat"), names(shown))) {
    shown[[name]] <- ifelse(is.na(shown[[name]]), NA, sprintf("%.2f", shown[[name]]))
  }
  for (name in intersect(c("ess_bulk", "ess_tail"), names(shown))) shown[[name]] <- round(shown[[name]])
  print(shown, row.names = FALSE)
  notes <- c(if ("chain_low" %in% names(x) && all(is.na(x$chain_low))) {
               "There is only one chain, so it cannot be compared with others. Fit with more `chains`."
             },
             if (any(!is.na(problems))) paste0("`", x$pair, "`: ", problems, ".")[!is.na(problems)])
  cat("", attr(x, "some_pairs"), notes,
      "These numbers show whether a new fit would give similar scores, not whether a pair really interacts.",
      "See ?diagnose_interactions for how to read them.", sep = "\n")
  invisible(x)
}
