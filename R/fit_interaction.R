#' Fit a BART model once and keep its trees with the interaction scores
#'
#' Does the same as [calc.interaction()], but also keeps the parts of the fitted model that the scores
#' come from. The result can be saved with [saveRDS()] and opened again in a later session.
#'
#' @inheritParams calc.interaction
#'
#' @details
#' See [calc.interaction()] for the model, how the scores are computed, and their limits.
#'
#' The result holds the predictor values of every row in the model, so take care when you share a saved
#' file. It does not hold the original model from `stan4bart` or `dbarts`, so it cannot make predictions.
#'
#' @return An object of class `bits_fit`, a list with:
#' * `scores`: the scores, exactly as [calc.interaction()] returns them.
#' * `trees`: a data frame with one row per tree node, for all posterior draws.
#' * `X`: the predictor table the trees were fitted on. `var` in `trees` is a column number of `X`.
#' * `predictors`: for each scored predictor, its columns in `X` and, if it is categorical, its categories.
#' * `scale`: for each chain, the number that turns a value from the trees into the units of the outcome.
#' * `formula`: the model formula, as text.
#' * `settings`: the settings used, from `power` to `categories`.
#'
#' @seealso [summary.bits_fit()] for the ranking table, [plot.bits_fit()] for plots, and
#'   [tree_summary()] for a look at the trees.
#'
#' @examplesIf interactive()
#' # x3 and x4 interact, and each of 10 clinics has its own level
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200), x4 = rnorm(200),
#'                 clinic = factor(rep(1:10, 20)))
#' d$y <- d$x1 + d$x2 + d$x3 * d$x4 + rnorm(10)[d$clinic] + rnorm(200, 0, 0.3)
#'
#' fit <- fit_interaction(y ~ bart(x1 + x2 + x3 + x4) + (1 | clinic), d)
#' fit
#'
#' # all pairs, and how often each one ranks first
#' summary(fit)
#' @export
fit_interaction <- function(formula, data, power = 2, base = 0.95, n_trees = 50,
                            chains = 4, warmup = 1000, draws = 1000, cores = 4, seed = 42,
                            categories = c("together", "separate")) {
  categories <- match.arg(categories)
  check_whole_number(chains, "chains")
  check_whole_number(warmup, "warmup")
  check_whole_number(draws, "draws")
  check_whole_number(cores, "cores")
  check_whole_number(seed, "seed", smallest = 0)
  kept <- fit_bart(formula, data, power, base, n_trees, chains, warmup, draws, cores, seed)
  predictors <- if (categories == "together") kept$predictors else separate_predictors(kept$X)
  if (length(predictors) < 2) stop("Interactions need at least 2 predictors inside bart().", call. = FALSE)
  structure(list(scores = score_pairs(kept$trees, kept$X, kept$scale, predictors),
                 trees = kept$trees, X = kept$X, predictors = predictors, scale = kept$scale,
                 # as text, because a formula also carries the variables around it, which would be saved with the fit
                 formula = paste(trimws(deparse(formula)), collapse = " "),
                 settings = list(power = power, base = base, n_trees = n_trees, chains = chains, warmup = warmup,
                                 draws = draws, cores = cores, seed = seed, categories = categories)),
            class = "bits_fit")
}

#' @export
print.bits_fit <- function(x, ...) {
  n_chains <- length(x$scale)
  pairs <- summary(x)
  shown <- utils::head(pairs, 5)
  cat("BART model with interaction scores\n",
      x$formula, "\n",
      nrow(x$X), " rows, ", length(x$predictors), " scored predictors, ",
      n_chains, if (n_chains == 1) " chain with " else " chains with ", nrow(x$scores) / n_chains, " draws each\n\n",
      "Highest ", nrow(shown), " of ", nrow(pairs), " pairs, with 95% intervals. ",
      "`first` and `top3` are shares of the draws:\n", sep = "")
  print(shown, digits = 2, row.names = FALSE)
  if (n_chains > 1) {
    cat("\n`first_se` is the standard error of `first`. If it is large for the highest pair, a new fit could rank\n",
        "the pairs differently. More chains make it smaller: see ?summary.bits_fit\n", sep = "")
  }
  invisible(x)
}
