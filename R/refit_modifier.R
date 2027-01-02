#' Estimate how the treatment effect changes with one characteristic, with a second model
#'
#' The trees of [fit_interaction()] are good at finding a characteristic that changes the treatment effect, but they
#' often show the change as too small. This function takes one characteristic, such as age, and estimates the change
#' again with a linear mixed model in which the treatment effect follows a smooth curve.
#'
#' **The result is exploratory.** The curve uses the same data that made you choose the characteristic, so it can look
#' clearer than it is. The function therefore gives no intervals. To choose and estimate with different patients or
#' clinics, use [discover_modifier()] from the start. Splitting the data after you have seen the ranking does not help.
#'
#' @param fit The result of [fit_interaction()], with a numeric or 0/1 outcome and `(1 + treatment | clinic)` as its
#'   group term. For several visits per patient, `(1 | patient)` must be there too.
#' @param data The data that the model was fitted to, with the same rows in the same order.
#' @param treatment The name of the 0/1 treatment. It must be randomized within the groups.
#' @param modifier The name of the numeric patient characteristic, one of the predictors in `bart()`.
#' @param group The name of the column that identifies the group, such as the clinic.
#' @param patient The name of the column that identifies the patient. If patients have several rows, such as visits, it
#'   is needed, and `(1 | patient)` must be in the formula of the first model. Without it, the function takes each row
#'   for a different patient. Two patients cannot have the same identifier, also not in different groups.
#' @param adjust The predictors to hold constant, as a formula such as `~ bmi + sex`. By default, these are all other
#'   predictors of the first model, each as a straight line or as categories. The modifier itself is always in the model
#'   as a curve. Choose the terms before you look at the curve. A term with only one value in the rows used, such as a
#'   rare category that none of these patients has, is left out, and `summary()` says so.
#' @param df How flexible the curve is: the number of degrees of freedom of the natural spline. Do not choose it by
#'   looking at the result.
#' @param breaks The cut points between the regions, as in [treatment_support()].
#'
#' @details
#' **Model.** With `age` as the modifier, the second model is
#' `lme4::lmer(y ~ treatment * splines::ns(age, 4) + bmi + (1 + treatment | clinic))`, fitted with REML. The curve is
#' the difference between the predictions with and without the treatment at each age, minus the average of this
#' difference over all patients. So 0 is the average effect. Differences between clinics are averaged out.
#'
#' **Several visits per patient.** The second model then also has the term `(1 | patient)`. The group, the treatment and
#' the modifier must stay the same over all visits of a patient, but other predictors may change. Each visit is a row of
#' the model, but each patient counts once in the average effect, the regions, their averages and the plot, however many
#' visits there are.
#'
#' **Yes/no outcomes.** The outcome must be 0 or 1, with one row per patient. The second model is the same linear mixed
#' model, so the curve shows the change of the risk difference: 0.1 means that the treatment changes the risk by 10
#' percentage points more than on average. `bits` scores interactions on another scale, the probit scale. The two can
#' disagree. If a characteristic raises the risk itself, the same treatment effect on the probit scale means a larger
#' risk difference where the risk is close to 50% than where it is close to 0% or 100%. So the curve can change although
#' the first model sees no interaction. The model does not know that a risk is between 0 and 1, so the ends of a steep
#' curve can show changes that are not possible.
#'
#' **How good is the curve?** We compared it with the curve of the trees in simulated datasets with 20 clinics and 400
#' or 1,000 patients, in which one known characteristic changed the effect. For strong U-shapes, the average error was
#' 58% to 64% smaller, and the change had 98% to 100% of its true size in the median dataset, instead of 31% to 67%.
#' For straight lines, the error was 12% to 53% smaller. For curves that level off, it was about the same or up to 16%
#' smaller. But when nothing changed the effect, the error was 77% to 167% larger than that of the trees. So the curve
#' can show a change where there is none.
#'
#' With several visits or a yes/no outcome, we did not compare the curve with the trees. For strong U-shapes of a known
#' characteristic, the change had 98% to 101% of its true size in the median dataset with several visits, and 92% to
#' 101% with a yes/no outcome. This used 10 of the 20 clinics. When `bits` had first chosen the characteristic in the
#' other clinics, sometimes the wrong one, it was less. With several visits, it was 32% with 200 patients and 75% with
#' 400. With a yes/no outcome, it was 23% to 32% with 400 patients and 78% to 89% with 1,000.
#'
#' **What does it cost to use the same data twice?** In simulated datasets in which no characteristic changed the
#' effect, the same data chose the characteristic and estimated the curve. A test of the curve then gave p < 0.05 in
#' 17% to 23% of them. With several visits, it was 11% to 22%. So do not test the curve.
#'
#' **Limits.**
#' * The study must have a numeric or 0/1 outcome, and a 0/1 treatment that varies within clinics and stays the same for
#'   each patient. Yes/no outcomes with several visits per patient are not possible.
#' * A smooth curve cannot follow a sudden jump. It turns a threshold into a slope. In our simulation, the average error
#'   for thresholds was 7% to 98% larger than that of the trees.
#' * The model allows only one characteristic to change the effect. If another one does too and is correlated with it,
#'   the curve shows a mix of both.
#' * The function checks the number of rows, the type of the outcome (numeric or yes/no) and the values of the
#'   predictors in `data` against the fit. With `keep_trees = FALSE`, it cannot check the predictors. It never notices
#'   other changes of the outcome or the groups, because a fit does not keep them.
#'
#' @return An object of class `bits_modifier`, a list with:
#' * `status`: `"ok"`, or why there is no curve.
#' * `mode`: `"same"`, because the same data are used twice.
#' * `modifier`: the name of the modifier.
#' * `choice`: `NULL`, because you chose the modifier. [discover_modifier()] gives `"clear"` or `"unclear"`.
#' * `ranking`: how the predictors rank by their interaction score with the treatment, or `NULL` if the fit does not
#'   have all of these pairs.
#' * `curve`: 101 values of the modifier over its range, the `change` of the effect compared with the average effect,
#'   and whether the value is inside the range of both arms (`supported`).
#' * `regions`: the counts of [treatment_support()], the average value of the modifier, and the average `change` of the
#'   rows in each region. `overlap_0` and `overlap_1` count the patients of each arm in the range of the modifier that
#'   both arms have within the region. `support` is `"none"` if there is no such range, `"partial"` if some patients of
#'   the region lie outside the range that both arms share in all data, `"one arm"`, `"no patients"`, or `"full"`.
#' * `average_effect`: the average treatment effect in the second model.
#' * `interval`: whether there are intervals, and why not.
#' * `diagnostics`: rows left out, warnings of the first model (`screen_warnings`), and whether the second model
#'   converged and is singular. `first_model` has the settings of the first model, its chains, the draws of each chain,
#'   the number of divergent transitions, the share of first places of the modifier in each chain (`by_chain`), and the
#'   versions.
#' * `provenance`: formulas, settings, versions and sizes. `values_checked` says if the values of the predictors were
#'   compared with the fit.
#' * `basis`, `histogram`: the spline and the counts that the plot uses.
#'
#' It holds no values of single patients. `print()` shows the main result, `summary()` adds counts and diagnostics, and
#' `plot()` draws the curve above the number of patients in each arm.
#'
#' @seealso [discover_modifier()], [contrast_by_region()] for the curve of the trees.
#'
#' @examplesIf interactive()
#' set.seed(1)
#' d <- data.frame(treatment = rbinom(600, 1, 0.5), age = rnorm(600, 60, 10), bmi = rnorm(600, 27, 4),
#'                 clinic = factor(rep(1:20, 30)))
#' z <- (d$age - 60) / 10
#' d$y <- d$treatment * 0.7 * (z^2 - 1) + rnorm(20)[d$clinic] + rnorm(600)
#' fit <- fit_interaction(y ~ bart(treatment + age + bmi) + (1 + treatment | clinic), d)
#' curve <- refit_modifier(fit, d, "treatment", "age", group = "clinic")
#' curve
#' plot(curve)
#' @export
refit_modifier <- function(fit, data, treatment, modifier, group, patient = NULL, adjust = NULL, df = 4,
                           breaks = NULL) {
  if (!inherits(fit, "bits_fit") || !is.list(fit$info$variables)) {
    stop("`fit` must be a result of fit_interaction() from bits 0.4 or later.", call. = FALSE)
  }
  if (!is.data.frame(data)) stop("`data` must be the data frame that the model was fitted to.", call. = FALSE)
  check_one_name(treatment, names(fit$info$variables), "treatment", "the predictors of the fit")
  check_one_name(modifier, names(fit$info$variables), "modifier", "the predictors of the fit")
  check_one_name(group, names(data), "group", "the columns of `data`")
  if (!is.null(patient)) check_one_name(patient, names(data), "patient", "the columns of `data`")
  if (treatment == modifier) stop("`treatment` and `modifier` must be two different predictors.", call. = FALSE)
  check_whole_number(df, "df", smallest = 2)

  formula <- as.formula(fit$formula)
  design <- study_design(formula, data, treatment, group, patient)
  adjust <- adjust_terms(adjust, design, treatment, modifier, group)
  n <- nrow(data)
  data <- rows_of_fit(fit, data)
  check_outcome_type(fit, design)
  check_columns(data, c(all.vars(adjust), group, patient))
  check_infinite(data[c(design$outcome, modifier, all.vars(adjust))])
  check_study(data, design, treatment, modifier, group, patient)

  second <- modifier_model(data, design, treatment, modifier, group, patient, adjust, df, breaks)
  others <- setdiff(names(fit$info$variables), treatment)
  pairs <- fit$info$pairs
  this <- match(treatment, names(fit$info$variables))
  complete <- identical(fit$settings$categories, "together") &&
    sum(pairs$first == this | pairs$second == this) == length(others)
  ranking <- if (complete) rank_candidates(fit, treatment, others)
  first_model <- describe_first_model(fit, ranking, modifier)
  attr(ranking, "by_chain") <- NULL
  new_modifier("same", modifier, ranking, second, design,
               treatment, adjust, group, patient, df, breaks, formula = fit$formula, warnings = fit$info$warnings,
               left_out = n - nrow(data), estimation = data,
               reason = "the same data chose the modifier. See ?refit_modifier.",
               settings = list(fit_seed = fit$settings$seed, values_checked = !is.null(fit$X)),
               first_model = first_model)
}

# Stops if the outcome in the data is of another type than in the fit. Fits from before version 0.4 do not know their
# type
check_outcome_type <- function(fit, design) {
  type <- fit$info$outcome_type
  if (is.null(type) || is.na(type)) return(invisible())
  here <- if (design$yes_no) "yes/no" else "numeric"
  if (type != here) {
    stop("The model was fitted to a ", type, " outcome, but `", design$outcome, "` is ", here, " in `data`. ",
         "Use the data that the model was fitted to.", call. = FALSE)
  }
}

# stop if a column is not there or has missing values
check_columns <- function(data, names) {
  unknown <- setdiff(names, names(data))
  if (length(unknown) > 0) stop("`data` has no column: ", paste(unknown, collapse = ", "), ".", call. = FALSE)
  missing <- names[vapply(data[names], anyNA, NA)]
  if (length(missing) > 0) {
    stop("Missing values in: ", paste(unique(missing), collapse = ", "), ".", call. = FALSE)
  }
}

# puts a `bits_modifier` together. `second` comes from modifier_model(), or is NULL if there was nothing to estimate
new_modifier <- function(mode, modifier, ranking, second, design, treatment, adjust, group, patient, df, breaks,
                         formula, warnings, left_out, estimation, discovery = estimation, reason, settings,
                         interval = "none", status = second$status, choice = NULL, first_model = NULL) {
  size <- function(data) {
    c(rows = nrow(data), patients = if (design$visits) length(unique(data[[patient]])) else nrow(data),
      groups = length(unique(data[[group]])), if (design$yes_no) c(events = sum(data[[design$outcome]])))
  }
  model <- if (!is.null(modifier)) {
    paste0(as_term(design$outcome), " ~ ", as_term(treatment), " * ns(", as_term(modifier), ", ", df, ")",
           sub("^~ *1", "", paste(trimws(deparse(adjust)), collapse = " ")),
           " + (1 + ", as_term(treatment), " | ", as_term(group), ")",
           if (design$visits) paste0(" + (1 | ", as_term(patient), ")"))
  }
  structure(list(status = status, mode = mode, modifier = modifier, choice = choice, ranking = ranking,
                 curve = second$curve, regions = second$regions, average_effect = second$average_effect,
                 interval = if (interval == "none") list(type = "none", reason = reason)
                            else list(type = interval, level = 0.95, method = "Wald, 1.96 standard errors"),
                 diagnostics = list(rows_left_out = left_out, screen_warnings = warnings, first_model = first_model,
                                    second_model = second$fit),
                 provenance = c(list(versions = second_model_versions(), outcome = design$outcome,
                                     treatment = treatment, group = group, patient = patient, visits = design$visits,
                                     yes_no = design$yes_no,
                                     formula = formula, second_model = model, df = df, breaks = breaks,
                                     discovery = size(discovery), estimation = size(estimation)), settings),
                 basis = second$basis, histogram = second$histogram),
            class = "bits_modifier")
}
