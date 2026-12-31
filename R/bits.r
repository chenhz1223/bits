#' @importFrom stan4bart stan4bart
#' @importFrom stats as.formula quantile reformulate terms
# stan4bart needs lme4 installed to run, but lists it only as optional
#' @importFrom lme4 glmerControl
NULL

separate_data <- function(formula, data) {
  formula_text <- as.character(formula)
  formula_text <- gsub("bart\\((.*?)\\)", "\\1", formula_text, perl = TRUE)
  new_formula <- as.formula(paste0(formula_text[2], formula_text[1], formula_text[3]))
  response <- as.character(new_formula[[2]])
  independent_terms <- attr(terms(new_formula, data = data), "term.labels")
  independent_terms <- independent_terms[!grepl("\\|", independent_terms, perl = TRUE)]
  dependent_matrix <- data[, response, drop = FALSE]
  independent_matrix <- data[, independent_terms, drop = FALSE]
  return(list(dependent_matrix, independent_matrix))
}

# a list of all bart(...) parts of a formula
find_bart <- function(expr) {
  if (!is.call(expr)) return(list())
  if (identical(expr[[1]], as.name("bart"))) return(list(expr))
  unlist(lapply(as.list(expr)[-1], find_bart), recursive = FALSE)
}

# R's random number state, or NULL if nothing random has run yet in this session
random_state <- function() get0(".Random.seed", envir = globalenv(), inherits = FALSE)

restore_random_state <- function(state) {
  if (!is.null(state)) assign(".Random.seed", state, envir = globalenv())
  else if (!is.null(random_state())) rm(".Random.seed", envir = globalenv())
}

# The column that each term of a formula stands for. R writes the column `x 3` with backticks, and a column whose name
# has a backtick or a backslash with an extra backslash. Other terms, such as x1:x2, are not columns and stay the
# same
column_names <- function(terms) {
  vapply(terms, function(term) {
    column <- str2lang(term)
    if (is.name(column)) as.character(column) else gsub("`", "", term)
  }, "", USE.NAMES = FALSE)
}

# stop early, with a clear message, on input that would otherwise fail inside dbarts or stan4bart
check_input <- function(formula, data, uses_stan4bart, categories, pairs_with = NULL) {
  outcome <- column_names(paste(deparse(formula[[2]], backtick = TRUE), collapse = " "))
  if (!outcome %in% names(data)) {
    stop("The outcome must be a column of `data`. Not found: ", outcome,
         ". Add a transformed outcome to `data` as a new column first.", call. = FALSE)
  }
  if (!is.numeric(data[[outcome]]) && !is.logical(data[[outcome]])) {
    stop("The outcome must be numeric. Code a yes/no outcome as 0 and 1.", call. = FALSE)
  }
  if (length(unique(stats::na.omit(data[[outcome]]))) < 2) {
    stop("The outcome must have at least two different values.", call. = FALSE)
  }

  # the predictors to score: those inside bart(), or all of them if there is no bart()
  scored <- formula
  in_bart <- find_bart(formula[[3]])
  if (length(in_bart) > 1) {
    # the models would put the predictors of all of them into the same trees
    stop("The formula has more than one bart() term. Put all predictors into one, such as bart(x1 + x2 + x3).",
         call. = FALSE)
  }
  if (length(in_bart) == 1) scored[[3]] <- in_bart[[1]][[2]]
  scored <- attr(terms(scored, data = data), "term.labels")
  bars <- Filter(function(term) !is.name(str2lang(term)) && grepl("|", term, fixed = TRUE), scored)  # (1 | clinic)
  scored <- column_names(setdiff(scored, bars))
  unknown <- setdiff(scored, names(data))
  if (length(unknown) > 0) {
    stop("Each scored predictor must be a column of `data`. Not found: ", paste(unknown, collapse = ", "),
         ". Add transformed predictors and products to `data` as new columns first.", call. = FALSE)
  }
  unknown <- setdiff(pairs_with, scored)
  if (length(unknown) > 0) {
    stop("`pairs_with` must name scored predictors. Not found: ", paste(unknown, collapse = ", "),
         ". Use the names in the formula, not the name of a category.", call. = FALSE)
  }
  # terms() has already replaced a `.` by the other columns, and removed what comes after a minus
  all_terms <- terms(formula, data = data)
  outside <- grep("^bart\\(", attr(all_terms, "term.labels"), value = TRUE, invert = TRUE)
  offsets <- as.list(attr(all_terms, "variables"))[-1][attr(all_terms, "offset")]
  right_side <- unique(c(scored, all.vars(parse(text = outside)), unlist(lapply(offsets, all.vars))))
  if (outcome %in% right_side) {
    stop("The outcome `", outcome, "` cannot also be a predictor. Remove it from the right-hand side of the formula.",
         call. = FALSE)
  }
  if (length(offsets) > 0 && !uses_stan4bart) {
    # the model would be fitted without it
    yes_no <- all(stats::na.omit(data[[outcome]]) %in% 0:1)
    stop("offset() only works in models with terms outside bart(), such as (1 | clinic). ",
         if (yes_no) "Remove it from the formula." else "Subtract it from the outcome instead.", call. = FALSE)
  }
  twice <- intersect(names(data)[duplicated(names(data))], c(outcome, scored, all.vars(formula)))
  if (length(twice) > 0) {
    stop("`data` has more than one column named: ", paste(twice, collapse = ", "), ". Rename them first.",
         call. = FALSE)
  }

  # dbarts drops rows with missing values, but stan4bart fails on them unless only the outcome is missing
  if (uses_stan4bart) {
    used <- setdiff(intersect(c(scored, all.vars(formula)), names(data)), outcome)
    missing <- used[vapply(data[used], anyNA, logical(1))]
    if (length(missing) > 0) {
      stop("Missing values in: ", paste(missing, collapse = ", "),
           ". Remove those rows or fill in the values first.", call. = FALSE)
    }
  }

  # the rows left out can take all the rows with one outcome value with them
  used_rows <- stats::complete.cases(data[c(outcome, scored)])
  if (length(unique(data[[outcome]][used_rows])) < 2) {
    incomplete <- scored[vapply(data[scored], anyNA, logical(1))]
    stop("The outcome must have at least two different values in the rows without missing values. Rows left: ",
         sum(used_rows), " of ", nrow(data), ". Predictors with missing values: ", paste(incomplete, collapse = ", "),
         ".", call. = FALSE)
  }
  # an outcome with only 0 and 1 gives a yes/no model
  if (all(data[[outcome]][used_rows] %in% 0:1) && !all(stats::na.omit(data[[outcome]]) %in% 0:1)) {
    stop("The outcome has only the values 0 and 1 in the ", sum(used_rows), " rows without missing values, so it ",
         "would be treated as a yes/no outcome. Remove the other rows first if that is what you want.", call. = FALSE)
  }
  # the outcome under another name, also in other units or as text
  used <- intersect(right_side, names(data))
  match <- vapply(used, function(name) matches_outcome(data[[name]][used_rows], data[[outcome]][used_rows]), "")
  if (any(match == "copy")) {
    stop("These predictors have the same values as the outcome, or do so after rescaling: ",
         paste(used[match == "copy"], collapse = ", "), ". Remove them from the formula.", call. = FALSE)
  }
  if (any(match == "maybe")) {
    warning("These predictors match the outcome one to one: ", paste(used[match == "maybe"], collapse = ", "),
            ". Remove them from the formula if they were made from the outcome.", call. = FALSE)
  }

  # BART leaves out a predictor with only one value, so it has no pairs
  constant <- Filter(function(name) length(unique(data[[name]][used_rows])) < 2, pairs_with)
  if (length(constant) > 0) {
    stop("`pairs_with` names predictors with only one value in the rows that the model uses: ",
         paste(constant, collapse = ", "), ".", call. = FALSE)
  }

  # these are the names that the scores will have
  if (categories == "separate") {
    columns <- lapply(scored, function(name) {
      colnames(dbarts::makeModelMatrixFromDataFrame(data[used_rows, name, drop = FALSE]))
    })
    variable <- rep(scored, lengths(columns))
    columns <- unlist(columns)
    categorical <- vapply(data[variable], function(x) is.factor(x) || is.character(x), NA)
    category <- ifelse(categorical, substring(columns, nchar(variable) + 2), NA)  # `site.A` without `site.`
    check_names(separate_names(columns, variable, category), variable, pairs_with)
  } else {
    check_names(scored, scored, pairs_with)
  }
}

# Is `x` the outcome `y` under another name? Gives "copy", "maybe" or "no".
# "copy": the values are the same, or y = a + b * x in every row, such as for a weight in kg and in pounds. This
#   also covers numbers stored as text. The largest difference allowed is 1e-8 of the range of y.
# "maybe": each value of `x` belongs to one value of `y` and the other way round, but this could be chance or a real
#   effect. That is so if one of them has only two values, such as "yes" and 1, if there are fewer than 10 rows, or if
#   `x` has names instead of numbers. Text with a different value in each row, such as a patient number, does not
#   count.
# A copy that was rounded is not found
matches_outcome <- function(x, y) {
  y <- as.numeric(y)
  text <- is.character(x) || is.factor(x)
  if (!text && !is.numeric(x) && !is.logical(x)) return("no")
  if (anyNA(x) || !all(is.finite(y))) return("no")
  number <- if (text) suppressWarnings(as.numeric(as.character(x))) else as.numeric(x)
  if (all(is.finite(number))) {
    if (all(number == y)) return("copy")
    low <- which.min(number)
    high <- which.max(number)
    if (number[low] == number[high]) return("no")
    line <- y[low] + (y[high] - y[low]) * (number - number[low]) / (number[high] - number[low])
    if (max(abs(y - line)) > 1e-8 * diff(range(y))) return("no")
    return(if (length(unique(y)) > 2 && length(y) >= 10) "copy" else "maybe")
  }
  n <- length(unique(x))
  if (text && n < length(x) && n == length(unique(y)) && n == nrow(unique(data.frame(x, y)))) "maybe" else "no"
}

# stop early if two predictors, or two pairs, would have the same name, or if there is no pair to score.
# `variable` and `pairs_with` are the same as in choose_pairs()
check_names <- function(names, variable = names, pairs_with = NULL) {
  same <- unique(names[duplicated(names)])
  if (length(same) > 0) {
    stop("Several predictors would have the same name: ", paste(same, collapse = ", "), ". Rename a column of `data`.",
         call. = FALSE)
  }
  if (length(names) < 2) return()
  pairs <- choose_pairs(names, variable, pairs_with)$pair
  if (length(pairs) == 0) {
    stop("There is no pair to score. With `pairs_with`, the model needs another predictor.", call. = FALSE)
  }
  same <- unique(pairs[duplicated(pairs)])
  if (length(same) > 0) {
    stop("Several pairs would have the same name: ", paste(same, collapse = ", "), ". Rename a column of `data`.",
         call. = FALSE)
  }
}

# stop early if a setting that must be a whole number is something else
check_whole_number <- function(value, name, smallest = 1) {
  if (!is.numeric(value) || length(value) != 1 || !is.finite(value) || value != round(value) ||
      value < smallest || value > .Machine$integer.max) {
    stop("`", name, "` must be one whole number, ", smallest, " or higher.", call. = FALSE)
  }
}

# stop early if a setting of the tree prior is not one number above 0, and below `below`
check_positive <- function(value, name, below = Inf) {
  if (!is.numeric(value) || length(value) != 1 || !is.finite(value) || value <= 0 || value >= below) {
    stop("`", name, "` must be one number above 0", if (is.finite(below)) paste(" and below", below), ".", call. = FALSE)
  }
}

# stop early if the width of an interval is not a share, such as 95 instead of 0.95
check_level <- function(level) {
  if (!is.numeric(level) || length(level) != 1 || is.na(level) || level <= 0 || level >= 1) {
    stop("`level` must be one number between 0 and 1.", call. = FALSE)
  }
}

# The predictor table BART was fitted on. Tree variable numbers refer to its columns, so names must come from here
bart_predictors <- function(bart_model) {
  if (inherits(bart_model, "stan4bartFit")) X <- bart_model$bartData@x
  else X <- bart_model$fit$data@x
  if (ncol(X) < 2) stop("Interactions need at least 2 predictors inside bart().")
  return(X)
}

# BART fits a numeric outcome on a scale with range 1. This gives the factor back to the outcome's units, one per chain.
# stan4bart stores the range it used, which is not the range of the outcome itself. Yes/no outcomes are not rescaled
outcome_scale <- function(bart_model, n_chains) {
  if (inherits(bart_model, "stan4bartFit")) {
    if (bart_model$family$family == "binomial") return(rep(1, n_chains))
    return(as.numeric(bart_model$range.bart["max", ] - bart_model$range.bart["min", ]))
  }
  if (bart_model$fit$control@binary) return(rep(1, n_chains))
  rep(diff(range(bart_model$fit$data@y)), n_chains)
}

#' Score variable interactions with BART
#'
#' Fits a Bayesian additive regression trees (BART) model and scores how strongly each pair of
#' predictors interacts, using SHAP interaction values. There is one score per pair for each
#' posterior draw, so the spread of the draws shows how uncertain the score is.
#'
#' @param formula A model formula. To model groups, put the predictors inside `bart()` and add a
#'   group term, such as `y ~ bart(x1 + x2) + (1 | clinic)`. Without groups, use `y ~ x1 + x2`.
#' @param data A data frame with the variables in `formula`.
#' @param power,base Settings of the tree prior. A split at depth d has prior probability
#'   `base / (1 + d)^power`, so a larger `power` or a smaller `base` gives smaller trees.
#'   The defaults are the usual BART values from Chipman et al. (2010).
#' @param n_trees Number of trees in each posterior draw.
#' @param chains Number of separate runs of the sampler. Each one starts from the beginning. Start with the
#'   default. [summary.bits_fit()] explains when to use longer chains and when to use more.
#' @param warmup Number of draws at the start of each chain that are thrown away.
#' @param draws Number of draws kept from each chain, after the warm-up. More draws take more time and memory.
#' @param cores Number of processor cores to use. More cores than `chains` do not help. Using 1 core
#'   gives slightly different scores than using 2 or more, even with the same seed.
#' @param seed A whole number that fixes the random numbers. Try a few seeds to see how much the scores
#'   depend on it.
#' @param categories How to score a categorical predictor: `"together"` as one variable, or `"separate"` with
#'   one score for each category.
#' @param pairs_with Names of scored predictors, such as `"treatment"`. Only the pairs that contain at least one of them
#'   are scored. By default, all pairs are scored. See "Scoring only some pairs" below.
#' @param k Optional positive, fixed BART leaf shrinkage parameter. Larger values shrink leaf means more.
#'   Leave this as `NULL` to use the backend prior. For numeric outcomes the usual default is 2.
#'   For binary outcomes a fixed value replaces the backend's prior on `k`, which we have not tested.
#'   Do not choose `k` by looking at the ranking. See "A smaller `k`" below.
#' @param adapt_delta Optional target acceptance probability strictly between 0 and 1 for the Stan
#'   sampler in `stan4bart`. A higher target can reduce divergences and increase runtime. Check
#'   `fit$info$divergent` and chain diagnostics after refitting. Leave this as `NULL` to use the
#'   backend default. In a small trial of 12 datasets with yes/no outcomes, the median number of divergent transitions
#'   fell from 113 of 4,000 draws to 19 with 0.95 and to 0 with 0.99. The fits took about 1.5 and 2.3 times as long.
#'   Models fitted by `dbarts` have no Stan sampler.
#'
#' @details
#' **Model.** If the formula has a term outside `bart()`, the model is fitted with
#' [stan4bart::stan4bart()]. Otherwise it is fitted with [dbarts::bart2()]. By default, both use 4
#' chains, with 1000 warm-up and 1000 kept draws each, and a fixed seed of 42. Your own random numbers
#' are not affected. With groups, repeating the same call can occasionally give slightly different scores,
#' even with the fixed seed.
#'
#' **A smaller `k` makes curves less flat, but may raise false findings.** We compared `k = 1`, 2 and 3 in 800 simulated
#' datasets with a numeric outcome and a randomized yes/no treatment. For the U-shapes, `k = 1` gave curves with 49% to
#' 71% of their true size on average, instead of 36% to 67% with the default. In datasets in which no patient
#' characteristic changed the effect, some pair ranked first in more than half of the draws more often: in 9.5% instead
#' of 6% with 400 patients, and in 11% instead of 8.5% with 1,000 patients. The chains also agreed less with each other.
#' `k = 3` made the curves flatter. So the default stays. To check a result, you can fit the model with both values and
#' compare the rankings with [compare_rankings()].
#'
#' **Treatments given within clinics.** If you want to know whether a clinic characteristic changes a treatment
#' effect, let the effect vary between clinics:
#' `y ~ bart(treatment + clinic_size + age) + (1 + treatment | clinic)`. The random intercept, `1`,
#' allows each clinic its own baseline. If treatment varies within clinics, the random slope, `treatment`, also allows
#' its effect to vary between clinics. Without the slope, ordinary differences in the treatment effect can look like an
#' interaction. Heisig and Schaeffer (2019) explain this for mixed models.
#'
#' We tested this in 4,800 simulated datasets with a randomized yes/no treatment, 10 predictors and treatment effects
#' that vary between clinics. In half of them, no clinic characteristic changed the effect. There, some pair still
#' ranked first in more than half of the draws:
#' * with `(1 | clinic)` and about 50 patients per clinic, in 13.5% to 81.5% of the datasets, depending on the setting.
#'   With about 10 patients per clinic, it was 0% to 7.5%.
#' * with `(1 + treatment | clinic)`, in 0% to 11%.
#'
#' The slope has a price: it makes a real interaction with a clinic characteristic harder to find. With the slope, the
#' real pair had the highest average score in at least 80% of the datasets only with 40 clinics, or with 20 clinics of
#' about 50 patients. With 10 clinics, it was 43% to 77%. The interaction also looked smaller than it was.
#'
#' With the slope, `stan4bart` warns that `treatment` is in both parts of the model and that some results may be
#' uninterpretable. The two parts share the treatment effect, so do not read the coefficients of either part on their
#' own. `bits` does not use them. The results above come from models with this warning.
#'
#' **Repeated visits.** If your data have several rows per patient, add a patient term, such as
#' `y ~ bart(treatment + age + time) + (1 | patient)`. Without it, ordinary differences between patients can look like
#' an interaction. We tested this in 1,200 simulated datasets with a numeric outcome, 100 or 250 patients, 4 visits each
#' and a treatment that was randomized between patients:
#' * Without a real interaction, some pair ranked first in more than half of the draws in 7% to 43% of the datasets
#'   without the patient term, and in 3% to 6% with it.
#' * With the patient term, the real pair had the highest average score in 97% to 100% of the datasets if time changed
#'   the treatment effect. If a patient characteristic changed it, it was 93% to 98% with 250 patients, but only 42% to
#'   75% with 100 patients.
#'
#' **Yes/no outcomes.** Count the events, not only the rows. We tested 1,800 simulated datasets with 20 clinics, a
#' randomized treatment, a strong interaction with a patient characteristic or none, and `(1 + treatment | clinic)`:
#' * Without a real interaction, some pair ranked first in more than half of the draws in at most 2% of the datasets.
#' * The real pair had the highest average score in 88% to 100% of the datasets with about 50 events or more, but only
#'   in 66% to 67% with about 20 events among 400 patients.
#' * The highest pair is often not clearly ahead, although the real interaction was strong. Some pair ranked first in
#'   more than half of the draws in 2% to 9% of the datasets with about 20 events, in 33% to 62% with 400 patients and
#'   20% or 50% events or with 1,000 patients and 5% events, and in 99% to 100% with 1,000 patients and 20% or 50%
#'   events.
#' * `stan4bart` often reports divergent transitions: at least one in 93% to 100% of these models with 5% events, and
#'   still in 22% to 68% with 50% events. The results above include them. A higher `adapt_delta` can reduce them.
#'
#' **Score.** For each draw, the signed SHAP interaction values of a pair are added over the trees.
#' The score is the absolute value of that sum, averaged over the observations. Effects that cancel
#' between trees therefore do not count. A draw whose trees cannot hold an interaction scores 0.
#'
#' **Scoring only some pairs.** If you want to know what changes the effect of a treatment, use
#' `pairs_with = "treatment"`. With many predictors, this needs much less memory: with 500 predictors, there are 124,750
#' pairs, but only 499 with the treatment. The model is the same, so each of these pairs gets the same score as it would
#' get with all pairs. But all rankings are then among the scored pairs only. A pair that ranks first may not be the
#' strongest pair in the model, and its share of first places is at least as high as among all pairs. Some pair with the
#' treatment ranks first even if nothing changes the effect of the treatment.
#'
#' With `categories = "separate"`, each arm of the treatment is paired with the other predictors, but not with another
#' arm. A pair of two arms says nothing about what changes the effect of the treatment. To score such pairs too, leave
#' out `pairs_with`.
#'
#' If you already have a fit with all pairs, [restrict_pairs()] gives the same ranking without fitting again.
#'
#' **Reading the scores.**
#' * A score is never negative, and noise makes it larger than 0 even when a pair does not
#'   interact. Compare pairs with each other instead of testing whether a score is above 0.
#' * Scores are in the units of the outcome, so they change if you change its units. Compare pairs
#'   within one model, not between models with different outcomes.
#' * SHAP splits an interaction equally between the two variables. A score covers one half.
#' * Use the scores to find interactions, not to measure them. In our simulations, `bits` often ranked the real pair
#'   first but showed the interaction as too small. See [plot.bits_fit()].
#'
#' **Limits.**
#' * Only predictors inside `bart()` are scored. A predictor outside it enters as a straight line. A formula can have
#'   only one `bart()` term.
#' * BART splits on one category of a categorical predictor at a time. By default, SHAP still treats all of its
#'   categories as one variable, so there is one score per pair, such as `site : x1`. Before version 0.3, and
#'   with `categories = "separate"`, each category has its own score, such as `site.B : x1`. If a column of `data` is
#'   called `site.B` too, the category is called `site[B]`.
#' * With as many predictors as rows, or more, `bits` can miss even a strong interaction. We tried this with only four
#'   simulated datasets of 100 rows and 150 predictors, and the real pair was not at the top in any of them. Without a
#'   term outside `bart()` and with a numeric outcome, the prior for the noise then starts from the standard deviation of
#'   the outcome, because the usual linear regression cannot estimate the noise.
#' * Pairs with a categorical predictor that has more than two categories tend to rank too high, even without
#'   an interaction. See [summary.bits_fit()].
#' * A yes/no outcome must be coded 0 and 1. Its scores are on the probit scale.
#' * Transformations such as `log(x1)` and products such as `x1 * x2` are not supported for the
#'   outcome or the scored predictors. Add them to `data` as columns first.
#' * Rows with a missing outcome are dropped. Rows with missing predictors are dropped if the model
#'   has nothing outside `bart()`. Otherwise the function stops and names the columns.
#'
#' @return A data frame with one row per posterior draw (4000 by default) and one column per pair,
#'   named like `x2 : x1`. The draws of the first chain come first, then those of the second, and so on.
#'
#' @seealso [fit_interaction()] gives the same scores and also keeps the fitted trees.
#'
#' @references
#' Chipman HA, George EI, McCulloch RE (2010). BART: Bayesian additive regression trees.
#' *The Annals of Applied Statistics*, 4(1), 266-298. \doi{10.1214/09-AOAS285}
#'
#' Heisig JP, Schaeffer M (2019). Why you should always include a random slope for the lower-level variable involved in
#' a cross-level interaction. *European Sociological Review*, 35(2), 258-279. \doi{10.1093/esr/jcy053}
#'
#' Lundberg SM, et al. (2020). From local explanations to global understanding with explainable AI
#' for trees. *Nature Machine Intelligence*, 2, 56-67. \doi{10.1038/s42256-019-0138-9}
#'
#' @examplesIf interactive()
#' # x3 and x4 interact, and each of 10 clinics has its own level
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200), x4 = rnorm(200),
#'                 clinic = factor(rep(1:10, 20)))
#' d$y <- d$x1 + d$x2 + d$x3 * d$x4 + rnorm(10)[d$clinic] + rnorm(200, 0, 0.3)
#'
#' scores <- calc.interaction(y ~ bart(x1 + x2 + x3 + x4) + (1 | clinic), d)
#'
#' # average score of each pair, highest first
#' sort(colMeans(scores), decreasing = TRUE)
#'
#' # 95% interval for the score of one pair
#' quantile(scores[["x4 : x3"]], c(0.025, 0.975))
#' @export
calc.interaction <- function(formula, data, power = 2,
                             base = 0.95, n_trees = 50,
                             chains = 4, warmup = 1000, draws = 1000, cores = 4, seed = 42,
                             categories = c("together", "separate"), pairs_with = NULL,
                             k = NULL, adapt_delta = NULL) {
  fit_interaction(formula, data, power = power, base = base, n_trees = n_trees,
                  chains = chains, warmup = warmup, draws = draws, cores = cores, seed = seed,
                  categories = categories, pairs_with = pairs_with, k = k, adapt_delta = adapt_delta)$scores
}

# Column names such as `x 2` stop stan4bart, so give them simple names for the fit. `original` has the user's names,
# named by the simple ones
simplify_names <- function(formula, data) {
  odd <- names(data)[make.names(names(data)) != names(data)]
  start <- "bits_name_"
  while (any(startsWith(names(data), start))) start <- paste0(start, "_")  # never reuse a name from the data
  simple <- sprintf("%s%d_", start, seq_along(odd))
  if (length(odd) > 0) {
    names(data)[match(odd, names(data))] <- simple
    renamed <- do.call(substitute, list(formula, stats::setNames(lapply(simple, as.name), odd)))
    formula <- as.formula(renamed, env = environment(formula))
  }
  list(formula = formula, data = data, original = stats::setNames(odd, simple))
}

# Puts the user's names back. A category of a factor is named after its column, such as `my site.B`
restore_names <- function(columns, original) {
  for (simple in names(original)) {
    renamed <- startsWith(columns, simple)
    columns[renamed] <- paste0(original[[simple]], substring(columns[renamed], nchar(simple) + 1))
  }
  columns
}

# Fits the BART model that fit_interaction() scores, and returns what keep_model() keeps of it
fit_bart <- function(formula, data, power, base, n_trees, chains, warmup, draws, cores, seed, categories,
                     pairs_with, k = NULL, adapt_delta = NULL) {
  # the fixed seed below also resets the user's random numbers, so put them back at the end, even after an error
  state <- random_state()
  on.exit(restore_random_state(state))
  user_formula <- formula
  user_data <- data
  simplified <- simplify_names(formula, data)
  formula <- simplified$formula
  data <- simplified$data
  # text becomes a factor, so that dbarts and find_predictors() see the same categories even if some rows are left out
  text <- vapply(data, is.character, logical(1))
  data[text] <- lapply(data[text], as.factor)
  # stan4bart needs a term outside bart(), such as (1 | group). If there is none, use bart2 instead
  term_labels <- attr(terms(formula, data = data), "term.labels")
  in_bart <- grepl("^bart\\(", term_labels)
  has_groups <- any(grepl("|", term_labels, fixed = TRUE))
  uses_bart2 <- !has_groups && (all(in_bart) || !any(in_bart))
  check_input(user_formula, user_data, uses_stan4bart = !uses_bart2, categories, pairs_with)
  if (uses_bart2){
    if (!is.null(adapt_delta)) {
      stop("`adapt_delta` requires a model fitted by stan4bart. This model uses dbarts.", call. = FALSE)
    }
    predictors <- names(separate_data(formula,data)[[2]])
    bart_formula <- reformulate(paste0("`", predictors, "`"), response = formula[[2]])
    # same chains, iterations and seed as the stan4bart call below
    # bart2 inspects the call. Omitting k preserves its outcome-specific prior. The predictions of the training rows are
    # not kept, because they are not used and take much memory
    bart_call <- quote(dbarts::bart2(bart_formula, data = data, power = power, base = base, n.trees = n_trees,
                                     n.chains = chains, n.threads = cores, n.burn = warmup, n.samples = draws,
                                     seed = seed, keepTrees = TRUE,
                                     sigest = noise_estimate(data, formula[[2]], predictors),
                                     keepTrainingFits = FALSE))
    if (!is.null(k)) bart_call$k <- as.double(k)
    bart_model <- eval(bart_call)
  }
  else{
    # stan4bart reads the formula from its own call, so the call must hold the formula itself and not its name here.
    # do.call() does that. `data` stays a name, because the whole table would otherwise become part of the call
    bart_args <- list(power = power, base = base, n.trees = n_trees, keepTrees = TRUE)
    if (!is.null(k)) bart_args$k <- as.double(k)
    args <- list(formula = formula, data = quote(data), chains = chains,
                 iter = warmup + draws, warmup = warmup, cores = cores, seed = seed,
                 verbose = 1, bart_args = bart_args)
    if (!is.null(adapt_delta)) args$stan_args <- list(adapt_delta = as.double(adapt_delta))
    bart_model <- do.call(stan4bart, args)
  }
  kept <- keep_model(bart_model)
  predictors <- find_predictors(kept$X, data)
  names(predictors) <- restore_names(names(predictors), simplified$original)
  colnames(kept$X) <- restore_names(colnames(kept$X), simplified$original)
  c(kept, list(predictors = predictors, info = describe_model(bart_model, user_formula, user_data)))
}

# The estimate of the noise that the prior of a dbarts model starts from. dbarts takes it from a linear regression, which
# is what NA asks for. With about as many columns as rows, nothing is left over to estimate the noise, and dbarts stops.
# Then use the standard deviation of the outcome, like the BART package. A yes/no model does not use it
noise_estimate <- function(data, outcome, predictors) {
  data <- data[stats::complete.cases(data[c(as.character(outcome), predictors)]), ]
  y <- as.numeric(data[[as.character(outcome)]])
  if (all(y %in% 0:1)) return(NA_real_)
  X <- dbarts::makeModelMatrixFromDataFrame(data[predictors])
  if (ncol(X) < nrow(X) - 1 || stats::lm.fit(cbind(1, X), y)$rank < nrow(X)) return(NA_real_)
  stats::sd(y)
}

# Which columns of BART's table belong to which predictor: a list with one element per predictor, holding its column
# numbers and, for a categorical predictor, its categories. dbarts gives a predictor with more than two categories one
# column per category, and one with two categories a single column for the second. It leaves out unused categories, and
# notes in the attribute `drop` how many rows each category has
find_predictors <- function(X, data) {
  drop <- attr(X, "drop")
  found <- list()
  used <- 0
  for (name in names(drop)) {
    if (is.logical(drop[[name]])) {  # numeric
      n_columns <- sum(!drop[[name]])
      categories <- NULL
    } else {
      categories <- levels(as.factor(data[[name]]))[drop[[name]] > 0]
      n_columns <- if (length(categories) > 2) length(categories) else length(categories) - 1
    }
    if (n_columns > 0) found[[name]] <- list(columns = used + seq_len(n_columns), categories = categories)
    used <- used + n_columns
  }
  if (used != ncol(X)) stop("Could not match the columns of the BART model to the predictors.", call. = FALSE)
  found
}

# The same kind of list, with every column of the table as a predictor of its own. `variables` comes from
# find_predictors(). Without it, the names are those of the columns
separate_predictors <- function(X, variables = NULL) {
  names <- colnames(X)
  if (!is.null(variables)) {
    origin <- column_origin(variables)
    names <- separate_names(names, origin$variable, origin$category)
  }
  stats::setNames(lapply(seq_len(ncol(X)), function(k) list(columns = k, categories = NULL)), names)
}

# Which variable of the data each column of BART's table comes from, and which category it stands for, or NA if the
# variable is not categorical. This identifies a column even if its name does not
column_origin <- function(variables) {
  category <- lapply(variables, function(part) {
    if (is.null(part$categories)) return(rep(NA_character_, length(part$columns)))
    if (length(part$columns) == 1) part$categories[2] else part$categories
  })
  data.frame(variable = rep(names(variables), lengths(category)), category = unlist(category, use.names = FALSE))
}

# The names of the predictors with categories = "separate". Category A of `site` is called `site.A`, like its column. If
# another predictor has that name too, such as a column of the data, the category is called `site[A]` instead
separate_names <- function(columns, variable, category) {
  unclear <- columns %in% columns[duplicated(columns)] & !is.na(category)
  ifelse(unclear, paste0(variable, "[", category, "]"), columns)
}

# The predictor number of each column of BART's table
predictor_numbers <- function(predictors) rep(seq_along(predictors), lengths(lapply(predictors, `[[`, "columns")))

# The same scores for a model that is already fitted
bart_explain <- function(bart_model, dat.orig){
  kept <- keep_model(bart_model)
  X <- as.matrix(dat.orig[, colnames(kept$X), drop = FALSE])
  score_pairs(kept$trees, X, kept$scale, separate_predictors(X), separator = ":")
}

# What scores and plots need from a fitted model. The trees are copied into a plain table, because a model from
# stan4bart or dbarts loses its trees when it is saved to a file and opened again
keep_model <- function(bart_model) {
  trees <- as.data.frame(dbarts::extract(bart_model, "trees"))
  if (is.null(trees$chain)) trees$chain <- 1  # the column is left out when there is only one chain
  n_draws <- max(trees$sample)
  n_chains <- max(trees$chain)
  # number the draws 1, 2, ... through the chains. Every draw is kept, even if its trees cannot hold an interaction
  draw <- (trees$chain - 1) * n_draws + trees$sample
  list(trees = data.frame(posterior_sample = as.integer(draw), tree = as.integer(trees$tree), n = as.integer(trees$n),
                          var = as.integer(trees$var), value = trees$value),
       X = bart_predictors(bart_model),
       scale = outcome_scale(bart_model, n_chains))
}

# Scores the pairs in every draw: a data frame with one row per draw and one column per pair. `pairs` has the pairs to
# score, as rows of pair_table() in the same order. By default, these are all pairs.
# `scale` puts the scores in the outcome's units, with one factor per chain. `predictors` comes from find_predictors()
score_pairs <- function(trees, X, scale, predictors, separator = " : ",
                        pairs = pair_table(names(predictors), separator)) {
  n <- length(predictors)
  chosen <- if (nrow(pairs) < choose(n, 2)) pair_number(pairs, n) else numeric()
  scores <- score_trees(trees, X, predictor_numbers(predictors), scale, chosen)
  names(scores) <- pairs$pair
  as.data.frame(scores, optional = TRUE)
}

# The pairs in the order of the score columns: x2 : x1, x3 : x1, ..., x3 : x2, ... `first` and `second` are the numbers
# of the two predictors. Use them to find a pair, because a name can itself contain " : "
pair_table <- function(names, separator = " : ") {
  place <- which(lower.tri(diag(length(names))), arr.ind = TRUE)
  name_pairs(names, unname(place[, "row"]), unname(place[, "col"]), separator)
}

name_pairs <- function(names, first, second, separator = " : ") {
  separator <- rep(separator, length(first))  # so that no pairs give an empty table
  data.frame(pair = paste0(names[first], separator, names[second]), first = first, second = second)
}

# The row of each pair in pair_table() for `n` predictors
pair_number <- function(pairs, n) (pairs$second - 1) * n - pairs$second * (pairs$second + 1) / 2 + pairs$first

# The pairs to score, as rows of pair_table() in the same order. `names` has the predictors, and `variable` the variable
# of the data that each one comes from: with categories = "separate", a variable can have several predictors.
# With `pairs_with`, these are the pairs of one of its variables with a different variable. They are made directly,
# because the table of all pairs can be very large
choose_pairs <- function(names, variable, pairs_with) {
  if (is.null(pairs_with)) return(pair_table(names))
  chosen <- which(variable %in% pairs_with)
  one <- rep(chosen, each = length(names))
  other <- rep(seq_along(names), length(chosen))
  # a pair of two chosen predictors comes up twice, so keep it once
  keep <- variable[one] != variable[other] & (!other %in% chosen | other > one)
  first <- pmax(one, other)[keep]
  second <- pmin(one, other)[keep]
  o <- order(second, first)
  name_pairs(names, first[o], second[o])
}
