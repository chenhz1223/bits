#' Count the data behind a treatment effect in each region of a modifier
#'
#' A curve of the treatment effect says little where one arm has few patients. This function splits the rows of a fit
#' into regions of one modifier, such as age, and counts the rows, patients and groups of each arm.
#'
#' @param fit The result of [fit_interaction()].
#' @param treatment The name of a 0/1 predictor in `bart()`.
#' @param modifier The name of another predictor in `bart()`, a number or a category.
#' @param data The data that the model was fitted to, with the same rows in the same order.
#' @param breaks The cut points between the regions of a numeric modifier. By default, these are 2 and 1 standard
#'   deviations below and above the mean of the rows used, slightly rounded, so that each tail is a region of its own.
#'   A value equal to a cut point belongs to the lower region. For a skewed modifier, choose cut points that make sense
#'   in your field.
#' @param patient,group The names of the columns in `data` that identify the patient, if patients have several rows,
#'   and the group, such as the clinic. Without them, patients or groups are not counted. Each patient needs an
#'   identifier of their own: if the numbers start again in each clinic, combine clinic and number first.
#'
#' @details Rows with missing values in the variables of the model are left out, as in the fit. The function stops if
#' the number of rows does not match the fit, or if a predictor has other values in `data` than in the fit.
#' A fit with `keep_trees = FALSE` does not keep these values, so there only the number of rows is checked. `patient`
#' and `group` cannot be checked against the fit.
#'
#' If the treatment varies within groups, `groups_both` counts the groups that have both arms in a region. If each group
#' has only one arm, as in a cluster-randomized trial, it is always 0. Then look at the number of groups in each arm.
#'
#' The counts describe the data. No count is enough by itself to trust a curve, so there is no limit to pass.
#'
#' @return A data frame with one row per region and these columns. Numeric regions go from low to high:
#'
#' * `region`: the values of the modifier.
#' * `rows_0`, `rows_1`: the rows without and with the treatment.
#' * `patients`, `patients_0`, `patients_1`: different patients, in total and in each arm, if `patient` is given. A
#'   patient whose modifier changes between visits can count in several regions.
#' * `groups`, `groups_0`, `groups_1`, `groups_both`: different groups, in total and in each arm, and groups with both
#'   arms, if `group` is given.
#'
#' No identifiers are kept.
#'
#' @examplesIf interactive()
#' set.seed(1)
#' d <- data.frame(treatment = rbinom(300, 1, 0.5), age = rnorm(300, 60, 10),
#'                 clinic = factor(rep(1:10, 30)))
#' d$y <- d$treatment * (d$age - 60) / 10 + rnorm(10)[d$clinic] + rnorm(300)
#' fit <- fit_interaction(y ~ bart(treatment + age) + (1 + treatment | clinic), d)
#' treatment_support(fit, "treatment", "age", d, group = "clinic")
#' @export
treatment_support <- function(fit, treatment, modifier, data, breaks = NULL, patient = NULL, group = NULL) {
  if (!inherits(fit, "bits_fit") || !is.list(fit$info$variables)) {
    stop("`fit` must be a result of fit_interaction() from bits 0.4 or later.", call. = FALSE)
  }
  check_one_name(treatment, names(fit$info$variables), "treatment", "the predictors of the fit")
  check_one_name(modifier, names(fit$info$variables), "modifier", "the predictors of the fit")
  if (treatment == modifier) stop("`treatment` and `modifier` must be two different predictors.", call. = FALSE)
  if (!is.data.frame(data)) stop("`data` must be the data frame that the model was fitted to.", call. = FALSE)
  if (!is.null(patient)) check_one_name(patient, names(data), "patient", "the columns of `data`")
  if (!is.null(group)) check_one_name(group, names(data), "group", "the columns of `data`")

  data <- rows_of_fit(fit, data)
  structure(count_support(data, treatment, modifier, breaks, patient, group), values_checked = !is.null(fit$X))
}

# The counts of treatment_support() for the rows of `data`
count_support <- function(data, treatment, modifier, breaks = NULL, patient = NULL, group = NULL) {
  arm <- data[[treatment]]
  if (!(is.numeric(arm) || is.logical(arm)) || !setequal(arm, c(0, 1))) {
    stop("`treatment` must be a 0/1 predictor with both arms in the rows used.", call. = FALSE)
  }
  for (id in c(patient, group)) {
    if (anyNA(data[[id]])) stop("Missing values in `", id, "`.", call. = FALSE)
  }
  if (!is.null(patient) && !is.null(group)) {
    pairs <- unique(data.frame(patient = as.character(data[[patient]]), group = as.character(data[[group]])))
    if (anyDuplicated(pairs$patient)) {
      stop("Some values of `", patient, "` occur in several groups. If they are different patients, give each patient ",
           "their own identifier. If patients really change groups, count patients and groups in two calls.",
           call. = FALSE)
    }
  }

  region <- modifier_regions(data[[modifier]], breaks)
  # how many different values of `id` each region has in the chosen rows
  count <- function(id, rows) {
    vapply(levels(region), function(r) length(unique(id[rows & region == r])), integer(1), USE.NAMES = FALSE)
  }
  row <- seq_along(arm)
  result <- data.frame(region = levels(region), rows_0 = count(row, arm == 0), rows_1 = count(row, arm == 1))
  if (!is.null(patient)) {
    result$patients <- count(data[[patient]], TRUE)
    result$patients_0 <- count(data[[patient]], arm == 0)
    result$patients_1 <- count(data[[patient]], arm == 1)
  }
  if (!is.null(group)) {
    result$groups <- count(data[[group]], TRUE)
    result$groups_0 <- count(data[[group]], arm == 0)
    result$groups_1 <- count(data[[group]], arm == 1)
    result$groups_both <- result$groups_0 + result$groups_1 - result$groups
  }
  by_group <- !is.null(group) && all(tapply(arm, as.character(data[[group]]), function(x) length(unique(x))) == 1)
  structure(result, class = c("bits_support", "data.frame"), treatment = treatment, modifier = modifier,
            by_group = by_group)
}

check_one_name <- function(x, allowed, argument, where) {
  if (!is.character(x) || length(x) != 1 || is.na(x) || !x %in% allowed) {
    stop("`", argument, "` must be the name of one of ", where, ".", call. = FALSE)
  }
}

# The rows of `data` that the model used, checked against the fit
rows_of_fit <- function(fit, data) {
  predictors <- names(fit$info$variables)
  if (!all(predictors %in% names(data))) {
    stop("`data` has no column: ", paste(setdiff(predictors, names(data)), collapse = ", "), ".", call. = FALSE)
  }
  # the outcome, the terms that are left after a minus sign, and offsets
  all_terms <- stats::terms(stats::as.formula(fit$formula), data = data)
  offsets <- as.list(attr(all_terms, "variables"))[-1][attr(all_terms, "offset")]
  in_model <- c(all.vars(all_terms[[2]]), all.vars(parse(text = attr(all_terms, "term.labels"))),
                unlist(lapply(offsets, all.vars)), predictors)
  data <- data[stats::complete.cases(data[names(data) %in% in_model]), , drop = FALSE]
  if (nrow(data) != fit$info$rows) {
    stop("The model used ", fit$info$rows, " rows, but `data` has ", nrow(data), " without missing values. ",
         "Use the data that the model was fitted to.", call. = FALSE)
  }
  if (!is.null(fit$X)) {
    for (name in predictors) {
      kept <- predictor_values(list(X = fit$X, predictors = fit$info$variables), name)
      same <- if (is.factor(kept)) identical(as.character(kept), as.character(data[[name]]))
              else isTRUE(all.equal(as.numeric(kept), as.numeric(data[[name]]), check.attributes = FALSE))
      if (!same) {
        stop("`", name, "` has other values in `data` than in the fit. Use the data that the model was fitted to, ",
             "in the same order.", call. = FALSE)
      }
    }
  }
  data
}

# 1 and 2 standard deviations on both sides of the mean, rounded to a hundredth of the standard deviation or finer, so
# that the labels show the cut points as they are used
default_breaks <- function(x) {
  round(mean(x) + c(-2, -1, 1, 2) * stats::sd(x), 2 - floor(log10(stats::sd(x))))
}

# The region of each value: a factor with the levels in order, also the empty ones
modifier_regions <- function(x, breaks = NULL) {
  if (inherits(x, c("Date", "POSIXt", "difftime"))) {
    stop("`modifier` is a date or a time. Turn it into a number before fitting, such as years since the start.",
         call. = FALSE)
  }
  numeric <- is.numeric(x) && length(unique(x)) > 2
  if (!is.null(breaks)) {
    if (!is.numeric(x)) stop("`breaks` needs a numeric modifier.", call. = FALSE)
    if (!is.numeric(breaks) || length(breaks) == 0 || any(!is.finite(breaks)) || anyDuplicated(breaks)) {
      stop("`breaks` must be different numbers.", call. = FALSE)
    }
  } else if (!numeric) {
    return(droplevels(as.factor(x)))
  } else {
    breaks <- default_breaks(x)
  }
  breaks <- sort(breaks)
  text <- vapply(breaks, function(b) format(b, digits = 15), character(1))
  n <- length(breaks)
  labels <- c(paste("up to", text[1]), if (n > 1) paste(text[-n], "to", text[-1]), paste("above", text[n]))
  factor(labels[findInterval(x, breaks, left.open = TRUE) + 1], levels = labels)
}

#' @export
print.bits_support <- function(x, ...) {
  if (is.null(attr(x, "modifier")) || !all(c("region", "rows_0", "rows_1") %in% names(x))) {  # a part of the table
    print(as.data.frame(unclass(x), stringsAsFactors = FALSE), ...)
    return(invisible(x))
  }
  cat("Data per region of `", attr(x, "modifier"), "`, without (0) and with (1) `", attr(x, "treatment"), "`:\n",
      sep = "")
  print(as.data.frame(unclass(x), stringsAsFactors = FALSE), row.names = FALSE, ...)
  empty <- x$rows_0 == 0 | x$rows_1 == 0
  if (any(empty)) {
    cat("\nNo rows in at least one arm: ", paste(x$region[empty], collapse = "; "),
        ". There, an estimated effect rests on data from other regions.\n", sep = "")
  }
  if (isTRUE(attr(x, "by_group"))) {
    cat("\nEach group has only one arm, so `groups_both` is 0. Compare the number of groups per arm.\n")
  }
  if (isFALSE(attr(x, "values_checked"))) {
    cat("\nThe fit does not keep the values of the predictors, so only the number of rows was checked.\n")
  }
  invisible(x)
}
