#' Find a characteristic that changes the treatment effect, and estimate the change with other patients
#'
#' Splits the data once. The first part chooses one characteristic with [fit_interaction()], and the second part
#' estimates how the treatment effect changes with it, with the mixed model of [refit_modifier()]. So the curve is not
#' estimated from the same outcomes that chose the characteristic.
#'
#' @inheritParams refit_modifier
#' @param formula The formula of the first model, with one `bart()` term and `(1 + treatment | clinic)`, such as
#'   `y ~ bart(treatment + age + bmi) + (1 + treatment | clinic)`.
#' @param data A data frame with one row per patient, or one row per visit if the formula has `(1 | patient)`. Rows with
#'   missing values in the columns used are left out before the split. All visits of a patient go to the same part.
#' @param candidates The names of the characteristics that can be chosen. They must be numeric, belong to the patients
#'   and not to the clinics, be measured before the treatment, and be in `bart()`. If many patients share one value,
#'   such as 0 pack-years, a curve may not be possible. Then the function stops before it fits a model.
#' @param split What is split:
#'   * `"clinic"`: half of the groups choose, and the others estimate. The two parts share no group.
#'   * `"patient"`: half of the patients choose, and the others estimate. Both parts contain the same groups, so the
#'     result is still exploratory.
#'   * `"none"`: all patients are used for both. The result is exploratory, as with [refit_modifier()].
#'
#'   There is no default, because the choice decides what the result means.
#' @param proportion The share of the groups or patients that choose. The others estimate.
#' @param split_seed,fit_seed Whole numbers that fix the split and the first model. Choose them once. Do not try several
#'   and keep the nicest result.
#' @param interval `"none"`, or `"regional"` for 95% confidence intervals of the average change in each region. These
#'   need a numeric outcome, `split = "clinic"` and at least 10 groups with both arms in the part that estimates,
#'   because fewer were not tested. With several visits, all groups in this part also need at least 15
#'   patients on average. There are never intervals for single points of the curve.
#' @param ... Other settings of [fit_interaction()], such as `n_trees` or `cores`.
#'
#' @details
#' **What happens.**
#' 1. Rows with missing values are left out, and the data are split. The outcome is not used for this.
#' 2. The first model is fitted to the first part. The candidate with the highest average interaction score with the
#'    treatment is chosen.
#' 3. The second model is fitted once to the second part. `df`, `breaks` and `adjust` are fixed before.
#'
#' The first model gives a warning that the treatment is in two parts of the model, and `summary()` repeats it. This is
#' expected with this formula, see [calc.interaction()].
#'
#' If no candidate has a score above 0, or two share the highest score, there is no curve, and `status` says why. The
#' function never tries the second candidate instead.
#'
#' **Is the choice clear?** One candidate almost always ranks first, even if nothing changes the treatment effect. So
#' being chosen is no evidence by itself. The result calls the choice clear if the chosen candidate ranks first in more
#' than 80% of the draws, and otherwise unclear. An unclear choice still gives a curve, but do not build on it.
#'
#' We found this limit with 2,800 simulated datasets and tested it on 17,900 others:
#'
#' | Datasets | Number | Clear choices | Right among the clear ones |
#' |---|---|---|---|
#' | Numeric, a true modifier among the candidates | 2,900 | 1,525 | 1,520 (99.7%) |
#' | Several visits, the same | 1,200 | 298 | 295 (99.0%) |
#' | Yes/no, the same | 2,400 | 1,181 | 1,180 (99.9%) |
#' | No modifier | 11,200 | 22 | 0 |
#' | True modifier not among the candidates | 200 | 6 | 0 |
#'
#' * The percentages are about datasets with a true modifier among the candidates. They are not the probability that
#'   your result is right, because you do not know if there is a modifier. With two modifiers, either one counted as
#'   right.
#' * When nothing changed the effect, 0% to 1.5% of the choices were clear, depending on the setting.
#' * **Unclear does not mean wrong.** With a real modifier, 73% of the unclear choices were right as well. But you
#'   cannot see which ones, or whether there is a modifier at all.
#' * **Clear choices can be rare** with few patients, above all for U-shapes. With eight correlated candidates and a
#'   strong change, the choice was clear in this share of 100 datasets per setting:
#'
#' | Data | Patients who choose | Line | U-shape | Threshold |
#' |---|---|---|---|---|
#' | Numeric | 200 | 23% | 4% | 42% |
#' | Numeric | 500 | 84% | 63% | 99% |
#' | Visits | 200 | 14% | 5% | 29% |
#' | Visits | 400 | 56% | 14% | 73% |
#' | Yes/no | 500 | 15% | 0% | 61% |
#' | Yes/no | 1,000 | 70% | 24% | 99% |
#'
#' * **Clear holds only among your candidates.** If the true modifier is not one of them, a clear choice is always
#'   wrong. We tested this with two candidates only. So name every characteristic that is plausible.
#' * If two characteristics change the effect, a clear choice was one of them, but the result does not tell you about
#'   the other.
#' * We tested 2 to 20 candidates, 200 to 1,000 patients (yes/no outcomes: 500 or 1,000) in 10 or 20 clinics in the part
#'   that chooses, and the default settings of [fit_interaction()]. With fewer patients or other settings, `print()`
#'   says NOT TESTED. Do not rely on a clear choice then. With one candidate, there is nothing to choose, so the result
#'   does not say clear or unclear.
#'
#' **Another seed can change the label.** We fitted 1,641 of the simulated datasets with a real modifier among the
#' candidates again, with five other seeds each. A clear choice kept its characteristic in at least 99% of the new fits.
#' But the label, clear or unclear, changed in this share of them:
#'
#' | Share of first places | Numeric | Several visits | Yes/no |
#' |---|---|---|---|
#' | Up to 50% | 0% | 2.5% | 0% |
#' | 50% to 70% | 6.4% | 14.8% | 4.8% |
#' | 70% to 75% | 21.6% | 31.2% | 24.0% |
#' | 75% to 78% | 31.6% | 46.4% | 48.4% |
#' | 78% to 80% | 50.3% | 43.6% | 50.9% |
#' | 80% to 82% | 40.9% | 42.3% | 46.8% |
#' | 82% to 85% | 40.8% | 46.7% | 39.6% |
#' | 85% to 90% | 15.2% | 47.4% | 13.2% |
#' | 90% to 95% | 4.8% | 28.8% | 4.8% |
#' | Above 95% | 0.2% | 12.5% | 0.2% |
#'
#' `print()` gives the rate for your result if the share is above 50%. Do not fit again with other seeds until
#' a choice is clear.
#'
#' These rates hold if a true modifier is among the candidates, which you cannot know. Without one, the label of a clear
#' choice changed more often, in 79 of 140 new fits. With several visits and a share above 95%, the rate was higher next
#' to 95% than next to 100%.
#'
#' **Another seed hardly corrects a wrong clear choice.** All 37 wrong clear choices of the simulation were fitted again
#' as well. The same wrong characteristic ranked highest in 177 of the 185 new fits, and it was clear again in 84. Where
#' nothing changed the effect, most of these choices followed a pattern that was in the data by chance. We looked at
#' this only after the results. So a choice that comes back with every seed can still be wrong. Only other data can show
#' that.
#'
#' **What the choice rests on.** `print()` also shows the chains and draws of the first model, the share of first places
#' in each chain, R-hat and the number of divergent transitions. They do not change the verdict. In our simulation,
#' clear choices were right about as often with a high R-hat or many divergent transitions as without. We looked at this
#' only after the results. If the shares of the chains differ a lot, another seed could give another choice.
#'
#' **The price of a split.** Each part has only some of the patients, so the right characteristic is missed more often,
#' and the curve is less precise. With `split = "clinic"`, each part also has only some of the clinics. An independent
#' curve from other clinics of the same study does not show that the result holds in another study.
#'
#' We tried all three ways on the same simulated datasets, with 20 clinics and eight candidates. The right one was
#' chosen in this share of the datasets, for a U-shape and without or with correlated predictors:
#'
#' | Change of the effect | Patients | `"none"` | `"patient"` | `"clinic"` |
#' |---|---|---|---|---|
#' | Weak | 400 | 56%, 60% | 41%, 40% | 31%, 33% |
#' | Strong | 400 | 93%, 95% | 68%, 67% | 63%, 72% |
#' | Weak | 1,000 | 95%, 91% | 72%, 73% | 78%, 70% |
#' | Strong | 1,000 | 100%, 100% | 100%, 97% | 99%, 100% |
#'
#' With several visits or a yes/no outcome, a strong change and correlated predictors, the right one of six (visits) or
#' eight (yes/no) candidates was chosen in this share of 100 datasets per setting. For yes/no outcomes, the ranges are
#' over 10%, 30% and 50% events:
#'
#' | Data | Patients | Change | `"none"` | `"clinic"` |
#' |---|---|---|---|---|
#' | Visits | 200 | Line, U-shape | 78%, 65% | 58%, 43% |
#' | Visits | 400 | Line, U-shape | 97%, 89% | 86%, 66% |
#' | Yes/no | 400 | Line | 71% to 87% | 47% to 72% |
#' | Yes/no | 400 | U-shape | 49% to 65% | 26% to 38% |
#' | Yes/no | 1,000 | Line | 91% to 99% | 75% to 96% |
#' | Yes/no | 1,000 | U-shape | 90% to 96% | 70% to 73% |
#'
#' **Yes/no outcomes: a characteristic with a strong effect of its own is chosen more often.** In our simulation, such a
#' characteristic did not change the treatment effect on the probit scale, but was still chosen in 33% to 63% of the
#' datasets. By chance, it would be 12.5%. The risk difference can change with it all the same, see [refit_modifier()].
#' We tested this choice with at least 10% events. With fewer, be careful with the choice and the curve.
#'
#' **What the intervals say.** `interval = "regional"` gives the estimate plus and minus 1.96 standard errors, for the
#' average change of the patients in a region compared with the average effect. It says nothing about a single patient,
#' and all intervals together contain the truth less often than each one. A region has no interval if one arm has no
#' patients there, or if the values of the two arms do not overlap. Then the estimate rests only on the shape of the
#' curve. `overlap` in the printed table is the share of patients in the range that both arms have within the region. If
#' it is low, do not trust the interval, even if there is one. We did not test how high it must be. One unusual patient
#' can widen this range, so also look at the patient counts in the plot.
#'
#' With few patients, the outer regions often have no overlap by chance. In a simulation of the second model alone, with
#' 200 patients who estimate, more than half of the outer regions with patients in both arms had no interval for this
#' reason. With 500, it was 4%. Inner regions lost none. The shares below are from before this rule, so they also count
#' intervals of regions without overlap.
#'
#' * With the right characteristic, 93% to 96% of the intervals of each region contained the truth for lines and
#'   U-shapes, 92% to 96% for curves that level off, and 88% to 96% for thresholds.
#' * When `bits` had chosen, rightly or wrongly, it was 91% to 98% on average over the regions.
#' * We tested 10 clinics that estimate, with 20 or 50 patients on average, and the default `proportion`, `df`, `adjust`
#'   and `breaks`. If you change these, do it before you see the data. With fewer patients per clinic, the intervals can
#'   be too narrow. In a small extra test, 87% contained the truth with 4 patients per clinic, 93% with 6, and 94% with
#'   10.
#' * Beyond 2 standard deviations, the intervals are very wide.
#' * Intervals for single points contained the truth in only 6% to 70% of cases close to a jump. You cannot see from
#'   the curve whether there is a jump, so the function does not offer them.
#'
#' These numbers are for one row per patient and a numeric outcome.
#'
#' **Intervals with several visits.** We tested 1 to 7 visits per patient and 10 clinics that estimate.
#'
#' * With the right characteristic and 20 or 50 patients per clinic on average, 92% to 96% of the intervals of each
#'   region contained the truth for lines and U-shapes. With 10 patients per clinic, it was 91% to 96%. For the outer
#'   regions, it stayed unclear whether this meets our limit of 90%. So the function needs 15 patients. We chose this
#'   number between the tested ones and did not test it.
#' * When `bits` had chosen, it was 93% to 95% on average over the regions with 20 patients per clinic.
#' * In the worst region, only 81% contained the truth for thresholds, and 88% for curves that level off.
#'
#' **No intervals for yes/no outcomes.** We tested them for risk differences, with 5% to 50% events and 400 to 2,000
#' patients, before a choice by `bits`. Our rule was that 90% to 98% contain the truth in each region of every setting
#' with lines and U-shapes. No share of events met it. With 5% events, only 70% contained the truth in the worst region,
#' and with 10% events 82%. With 20% or more events, it was 88% to 99.8%. So the function gives only the curve.
#'
#' We did not test fewer than 20 clinics, or treatments given to whole clinics.
#'
#' @return An object of class `bits_modifier`, as described in [refit_modifier()]. `mode` is `"clinic"`, `"patient"` or
#'   `"same"`, `choice` is `"clear"`, `"unclear"`, or `NULL` with fewer than two candidates or without a chosen one,
#'   and `ranking` has one row per candidate:
#' * `modifier`: the candidate.
#' * `mean`: its average interaction score with the treatment.
#' * `first`, `top3`: the share of draws in which it ranks first, or among the first three, among the candidates. If
#'   several candidates have the same score in a draw, each of them counts as first.
#' * `sole`: the share of draws in which it ranks first alone. It is lower than `first` only if there were such ties,
#'   and then `print()` shows it too.
#' * `rhat`, `ess_bulk`: whether the chains agree, as in [diagnose_interactions()]. `NA` without the package
#'   `posterior`.
#'
#' @seealso [refit_modifier()] for a fit that you already have.
#'
#' @examplesIf interactive()
#' set.seed(1)
#' d <- data.frame(treatment = rbinom(1000, 1, 0.5), age = rnorm(1000, 60, 10), bmi = rnorm(1000, 27, 4),
#'                 clinic = factor(rep(1:20, 50)))
#' z <- (d$age - 60) / 10
#' d$y <- d$treatment * 0.7 * (z^2 - 1) + rnorm(20)[d$clinic] + rnorm(1000)
#' result <- discover_modifier(y ~ bart(treatment + age + bmi) + (1 + treatment | clinic), d, "treatment",
#'                             candidates = c("age", "bmi"), group = "clinic", split = "clinic")
#' result
#' plot(result)
#' @export
discover_modifier <- function(formula, data, treatment, candidates, group, patient = NULL, adjust = NULL, split,
                              proportion = 0.5, split_seed = 1, fit_seed = 42, df = 4, breaks = NULL,
                              interval = "none", ...) {
  if (missing(split) || !is.character(split) || length(split) != 1 || !split %in% c("clinic", "patient", "none")) {
    stop("Choose `split`: \"clinic\", \"patient\" or \"none\". See ?discover_modifier for what each one means.",
         call. = FALSE)
  }
  if (!identical(interval, "none") && !identical(interval, "regional")) {
    stop("`interval` must be \"none\" or \"regional\". Intervals for single points of the curve were wrong near jumps ",
         "in our simulation, so there are none.", call. = FALSE)
  }
  if (!is.data.frame(data)) stop("`data` must be a data frame.", call. = FALSE)
  check_positive(proportion, "proportion", below = 1)
  check_whole_number(split_seed, "split_seed", smallest = 0)
  check_whole_number(fit_seed, "fit_seed", smallest = 0)
  check_whole_number(df, "df", smallest = 2)
  settings <- list(...)
  allowed <- c("power", "base", "n_trees", "chains", "warmup", "draws", "cores", "k", "adapt_delta")
  if (length(settings) > 0 && (is.null(names(settings)) || !all(names(settings) %in% allowed))) {
    stop("Unknown argument: ", paste(setdiff(names(settings), allowed), collapse = ", "),
         ". Only these settings of fit_interaction() can be changed: ", paste(allowed, collapse = ", "), ".",
         call. = FALSE)
  }
  check_one_name(treatment, names(data), "treatment", "the columns of `data`")
  check_one_name(group, names(data), "group", "the columns of `data`")
  if (!is.null(patient)) check_one_name(patient, names(data), "patient", "the columns of `data`")

  # everything that does not need the outcome is checked and fixed before the first model
  design <- study_design(formula, data, treatment, group, patient)
  check_one_name(treatment, design$predictors, "treatment", "the predictors in bart()")
  if (!is.character(candidates) || length(candidates) == 0 || anyDuplicated(candidates) ||
      !all(candidates %in% setdiff(design$predictors, treatment))) {
    stop("`candidates` must be names of different predictors in bart(), without the treatment.", call. = FALSE)
  }
  adjusted <- lapply(candidates, function(name) adjust_terms(adjust, design, treatment, name, group))
  other_terms <- c(lapply(design$outside, str2lang), adjusted)
  used <- unique(c(design$outcome, design$predictors, unlist(lapply(other_terms, all.vars)),
                   group, patient))
  unknown <- setdiff(used, names(data))
  if (length(unknown) > 0) stop("`data` has no column: ", paste(unknown, collapse = ", "), ".", call. = FALSE)
  complete <- stats::complete.cases(data[used])
  data <- data[complete, , drop = FALSE]
  check_infinite(data[used])
  if (nrow(data) == 0) stop("No row is without missing values.", call. = FALSE)
  check_study(data, design, treatment, candidates, group, patient)

  if (interval == "regional" && design$yes_no) {
    stop("There are no intervals for yes/no outcomes. In our simulation, they were not reliable enough. ",
         "See ?discover_modifier.", call. = FALSE)
  }
  if (interval == "regional" && split != "clinic") {
    stop("`interval = \"regional\"` needs `split = \"clinic\"`. With other splits, the same patients or groups choose ",
         "the modifier and estimate the curve.", call. = FALSE)
  }

  first <- split_rows(data, treatment, group, split, proportion, split_seed, if (design$visits) patient)
  part <- function(rows) {
    x <- data[rows, , drop = FALSE]
    factors <- vapply(x, is.factor, NA)
    x[factors] <- lapply(x[factors], droplevels)
    x
  }
  discovery <- part(first)
  estimation <- if (split == "none") discovery else part(!first)
  check_study(discovery, design, treatment, candidates, group, patient, "the part that chooses the modifier")
  check_study(estimation, design, treatment, candidates, group, patient, "the part that estimates the curve")
  arms <- table(as.character(estimation[[group]]), estimation[[treatment]])
  n_groups <- sum(rowSums(arms > 0) == 2)
  if (interval == "regional" && n_groups < 10) {
    stop("`interval = \"regional\"` needs at least 10 groups with both arms in the part that estimates ",
         "the curve. Here, there are ", n_groups, ". Fewer were not tested.", call. = FALSE)
  }
  n_patients <- if (design$visits) length(unique(estimation[[patient]])) else nrow(estimation)
  per_group <- n_patients / length(unique(estimation[[group]]))
  if (interval == "regional" && design$visits && per_group < 15) {
    stop("With several visits, `interval = \"regional\"` needs at least 15 patients per group on average in the part ",
         "that estimates the curve. Here, there are ", floor(10 * per_group) / 10, ". Use `interval = \"none\"` for ",
         "the curve alone.", call. = FALSE)
  }
  if (interval == "regional" && per_group < 10) {
    warning("The intervals rest on only ", floor(10 * per_group) / 10, " patients per group on average. With fewer ",
            "than 10, they were too narrow in a small simulation. See ?discover_modifier.", call. = FALSE)
  }
  # whatever is chosen, the second model must be possible. It is better to stop now than after the first model
  for (k in seq_along(candidates)) {
    modifier_basis(estimation, candidates[k], df)
    modifier_regions(estimation[[candidates[k]]], breaks)
    adjust_matrix(estimation, adjusted[[k]])
  }

  fit <- tryCatch(
    do.call(fit_interaction, c(list(formula, discovery, seed = fit_seed, pairs_with = treatment, keep_trees = FALSE),
                               settings)),
    error = function(e) conditionMessage(e))
  modifier <- second <- ranking <- first_model <- NULL
  if (is.character(fit)) {
    status <- paste0("no curve: the first model failed with the message: ", fit)
    warnings <- character()
  } else {
    warnings <- fit$info$warnings
    ranking <- rank_candidates(fit, treatment, candidates)
    modifier <- attr(ranking, "nominee")
    status <- if (!is.null(attr(ranking, "tied"))) {
      paste("no curve: several candidates share the highest score:", paste(attr(ranking, "tied"), collapse = ", "))
    } else "no curve: no candidate has a score above 0"
    first_model <- describe_first_model(fit, ranking, modifier)
    attr(ranking, "nominee") <- attr(ranking, "tied") <- attr(ranking, "by_chain") <- NULL
  }
  adjust <- if (!is.null(modifier)) adjusted[[match(modifier, candidates)]]
  if (!is.null(modifier)) {
    second <- modifier_model(estimation, design, treatment, modifier, group, patient, adjust, df, breaks,
                             intervals = interval == "regional")
    status <- second$status
  }
  new_modifier(c(clinic = "clinic", patient = "patient", none = "same")[[split]], modifier, ranking, second, design,
               treatment, adjust, group, patient, df, breaks, formula = paste(trimws(deparse(formula)), collapse = " "),
               warnings = warnings, left_out = sum(!complete), estimation = estimation, discovery = discovery,
               reason = switch(split,
                               none = "the same data chose the modifier. See ?discover_modifier.",
                               patient = "the same groups chose the modifier. See ?discover_modifier.",
                               clinic = if (design$yes_no) {
                                 "they were not reliable for yes/no outcomes. See ?discover_modifier."
                               } else "use `interval = \"regional\"` for intervals of the regions."),
               interval = interval,
               settings = list(split = split, proportion = proportion, split_seed = split_seed, fit_seed = fit_seed),
               status = status, choice = judge_choice(ranking, modifier), first_model = first_model)
}

# Which rows choose the modifier. Whole groups, or patients within each group and arm. Where the number is not whole,
# chance decides whether to round up or down. The random numbers of the user are not affected. With `patient`, all rows
# of a patient stay together
split_rows <- function(data, treatment, group, split, proportion, seed, patient = NULL) {
  if (split == "none") return(rep(TRUE, nrow(data)))
  state <- random_state()
  on.exit(restore_random_state(state))
  set.seed(seed)
  some <- function(n) {
    size <- floor(n * proportion)
    size <- size + (stats::runif(1) < n * proportion - size)
    sample.int(n, size)
  }
  groups <- as.character(data[[group]])
  if (split == "clinic") {
    all <- sort(unique(groups))
    chosen <- some(length(all))
    if (min(length(chosen), length(all) - length(chosen)) < 3) {
      stop("With ", length(all), " groups, `split = \"clinic\"` leaves fewer than 3 groups in one part.", call. = FALSE)
    }
    return(groups %in% all[chosen])
  }
  if (!is.null(patient)) {
    ids <- as.character(data[[patient]])
    once <- !duplicated(ids)
    data <- data[once, , drop = FALSE]
    groups <- groups[once]
  }
  first <- logical(nrow(data))
  strata <- split(seq_len(nrow(data)), list(groups, as.numeric(data[[treatment]])), drop = TRUE)
  for (rows in strata) first[rows[some(length(rows))]] <- TRUE
  if (is.null(patient)) first else first[match(ids, ids[once])]
}
