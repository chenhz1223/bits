#' Rank a smaller set of pairs without refitting
#'
#' Select pairs from an existing fit. Scores stay the same. The next call to
#' `summary()` recomputes rankings and first-place shares among the selected pairs.
#'
#' @param fit A [fit_interaction()] result with predictor metadata (bits 0.4 or later).
#'   Fits saved with `keep_trees = FALSE` also work.
#' @param pairs_with One or more original variable names, as in [fit_interaction()].
#'   Keep pairs involving at least one of these variables. With separate categories,
#'   exclude pairs of categories of the same variable.
#'
#' @details Choose the candidate set from the scientific question. Removing competitors
#' can increase first-place shares even under the null. A majority is not a test of
#' interaction. A request that would require any missing scores fails.
#'
#' @return A new `bits_fit` with the requested score columns. The original fit is unchanged.
#' @examplesIf interactive()
#' all_pairs <- fit_interaction(mpg ~ wt + hp + disp + drat, mtcars, keep_trees = FALSE)
#' summary(restrict_pairs(all_pairs, "wt"))
#' @export
restrict_pairs <- function(fit, pairs_with) {
  if (!inherits(fit, "bits_fit") || !is.list(fit$info$variables)) {
    stop("Use a bits_fit with original variable information from bits 0.4 or later.", call. = FALSE)
  }
  if (!is.character(pairs_with) || !length(pairs_with) || anyNA(pairs_with)) {
    stop("`pairs_with` must contain original variable names.", call. = FALSE)
  }
  pairs_with <- unique(pairs_with)
  unknown <- setdiff(pairs_with, names(fit$info$variables))
  if (length(unknown)) {
    stop("Unknown original variable(s): ", paste(unknown, collapse = ", "),
         ". A predictor with only one value in the rows used is not in the fit.", call. = FALSE)
  }
  predictors <- names(fit$predictors)
  variable <- if (identical(fit$settings$categories, "separate")) {
    column_origin(fit$info$variables)$variable
  } else predictors
  pairs <- choose_pairs(predictors, variable, pairs_with)
  if (!nrow(pairs)) stop("No pairs between different variables.", call. = FALSE)

  # Match by both predictor numbers. Display labels can contain the separator.
  available <- fit$info$pairs
  key <- function(x) paste(x$first, x$second)
  index <- match(key(pairs), key(available))
  if (anyNA(index) || !identical(names(fit$scores)[index], pairs$pair)) {
    stop("Some requested pairs are missing. Use the original fit with all their scores.", call. = FALSE)
  }
  fit$scores <- fit$scores[index]
  fit$settings$pairs_with <- pairs_with
  fit$info$pairs <- pairs
  fit
}
