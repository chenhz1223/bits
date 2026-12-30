#' Fit a BART model once and keep its trees with the interaction scores
#'
#' Does the same as [calc.interaction()], but also keeps the parts of the fitted model that the scores
#' come from. The result can be saved with [saveRDS()] and opened again in a later session.
#'
#' @inheritParams calc.interaction
#' @param keep_trees Keep the trees and the predictor table in the result? With `FALSE`, the fit needs much less space,
#'   but [tree_summary()] and the shape plot do not work with it. The scores are the same.
#'
#' @details
#' See [calc.interaction()] for the model, how the scores are computed, and their limits.
#'
#' The result holds the predictor values of every row in the model, so take care when you share a saved
#' file. With `keep_trees = FALSE` it does not hold these rows, but it still holds the names and categories of the
#' predictors, and any warnings.
#'
#' `keep_trees = FALSE` saves space after the fit. Fitting itself needs about as much memory as before, because the
#' scores come from the trees.
#'
#' The result does not hold the original model from `stan4bart` or `dbarts`, so it cannot make predictions.
#'
#' @return An object of class `bits_fit`, a list with:
#' * `scores`: the scores, exactly as [calc.interaction()] returns them.
#' * `trees`: a data frame with one row per tree node, for all posterior draws. `NULL` with `keep_trees = FALSE`.
#' * `X`: the predictor table the trees were fitted on. `var` in `trees` is a column number of `X`.
#'   `NULL` with `keep_trees = FALSE`.
#' * `predictors`: for each scored predictor, its columns in `X` and, if it is categorical, its categories.
#' * `scale`: for each chain, the number that turns a value from the trees into the units of the outcome.
#' * `formula`: the model formula, as text.
#' * `settings`: the settings used, such as `power`, `seed`, `categories` and `pairs_with`. For `k` and `adapt_delta`,
#'   `NULL` records that the backend selected the default.
#' * `info`: what you need to understand a saved fit later. Fits saved with version 0.3 can still be used, but do not
#'   have it. It is a list with:
#'     * `versions`: the versions of R, `bits` and the packages that fitted the model.
#'     * `package`: the package that fitted the model, `"dbarts"` or `"stan4bart"`.
#'     * `outcome`, `outcome_type`, `link`: the name of the outcome, whether it is `"numeric"` or `"yes/no"`, and the
#'       scale the model works on.
#'     * `units`: the units of the scores.
#'     * `rows`: how many rows the model used.
#'     * `rows_left_out`: how many rows were dropped because of missing values.
#'     * `divergent`: for models from `stan4bart`, the number of kept draws in which the sampler for the terms
#'       outside `bart()` had problems, called divergent transitions. `NA` for `dbarts`, which has no such check.
#'     * `warnings`: the warnings shown while the model was fitted.
#'     * `chains`, `draws`: the number of chains, and of draws in each. The draws in `scores` and `trees` are ordered
#'       by chain.
#'     * `method`: how the scores were computed.
#'     * `variables`: like `predictors`, but always with one element per variable in your data, also with
#'       `categories = "separate"`.
#'     * `pairs`: for each column of `scores`, its name and the numbers of the two predictors in `predictors`.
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
                            categories = c("together", "separate"), keep_trees = TRUE,
                            pairs_with = NULL, k = NULL, adapt_delta = NULL) {
  categories <- match.arg(categories)
  if (!inherits(formula, "formula") || length(formula) != 3) {
    stop("`formula` must be a formula with an outcome, such as y ~ x1 + x2.", call. = FALSE)
  }
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  if (!is.null(k)) check_positive(k, "k")
  if (!is.null(adapt_delta)) check_positive(adapt_delta, "adapt_delta", below = 1)
  check_positive(power, "power")
  check_positive(base, "base", below = 1)
  check_whole_number(n_trees, "n_trees")
  check_whole_number(chains, "chains")
  check_whole_number(warmup, "warmup")
  check_whole_number(draws, "draws")
  check_whole_number(cores, "cores")
  check_whole_number(seed, "seed", smallest = 0)
  if (!isTRUE(keep_trees) && !isFALSE(keep_trees)) stop("`keep_trees` must be TRUE or FALSE.", call. = FALSE)
  if (!is.null(pairs_with) && (!is.character(pairs_with) || length(pairs_with) == 0 || anyNA(pairs_with))) {
    stop("`pairs_with` must be names of predictors, such as \"treatment\", or NULL for all pairs.", call. = FALSE)
  }
  pairs_with <- unique(pairs_with)
  warnings <- character()
  kept <- withCallingHandlers(
    fit_bart(formula, data, power, base, n_trees, chains, warmup, draws, cores, seed, categories, pairs_with,
             k = k, adapt_delta = adapt_delta),
    warning = function(w) warnings <<- c(warnings, conditionMessage(w)))  # keep a copy. The user still sees them
  predictors <- if (categories == "together") kept$predictors else separate_predictors(kept$X, kept$predictors)
  if (length(predictors) < 2) stop("Interactions need at least 2 predictors inside bart().", call. = FALSE)
  variable <- if (categories == "together") names(predictors) else column_origin(kept$predictors)$variable
  pairs <- choose_pairs(names(predictors), variable, pairs_with)
  scores <- score_pairs(kept$trees, kept$X, kept$scale, predictors, pairs = pairs)
  info <- c(kept$info, list(warnings = warnings, chains = length(kept$scale),
                            draws = nrow(scores) / length(kept$scale), rows = nrow(kept$X),
                            method = "path-dependent SHAP", variables = kept$predictors,
                            pairs = pairs))
  structure(list(scores = scores,
                 trees = if (keep_trees) kept$trees, X = if (keep_trees) kept$X,
                 predictors = predictors, scale = kept$scale,
                 # as text, because a formula also carries the variables around it, which would be saved with the fit
                 formula = paste(trimws(deparse(formula)), collapse = " "),
                 settings = list(power = power, base = base, n_trees = n_trees, chains = chains, warmup = warmup,
                                 draws = draws, cores = cores, seed = seed, categories = categories,
                                 pairs_with = pairs_with, k = k, adapt_delta = adapt_delta),
                 info = info),
            class = "bits_fit")
}

#' @export
print.bits_fit <- function(x, ...) {
  n_chains <- fit_info(x)$chains
  sampler <- if (is.na(n_chains)) paste(nrow(x$scores), "draws from an unknown number of chains")
             else paste0(n_chains, if (n_chains == 1) " chain with " else " chains with ", nrow(x$scores) / n_chains,
                         " draws each")
  pairs <- summary(x)
  shown <- utils::head(pairs, 5)
  cat("BART model with interaction scores\n",
      x$formula, "\n",
      fit_info(x)$rows, " rows, ", length(x$predictors), " scored predictors, ",
      sampler, "\n",
      paste0(info_lines(fit_info(x)), "\n"), "\n",
      "Highest ", nrow(shown), " of ", nrow(pairs), " pairs, with 95% posterior score intervals. ",
      "`first` and `top3` are shares of the draws:\n", sep = "")
  print(shown, digits = 2, row.names = FALSE)
  if (isTRUE(n_chains > 1)) {
    cat("\n`first_se` estimates Monte Carlo uncertainty in the share of draws in which a pair ranks first.\n",
        "Check diagnose_interactions(fit). If chains disagree, increase `warmup` and `draws` and check again.\n",
        "If they agree but the share is still too imprecise for your decision, consider more chains.\n", sep = "")
  }
  invisible(x)
}
