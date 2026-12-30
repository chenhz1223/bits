#' Direct treatment contrasts from the BART component
#'
#' For each training row and posterior draw, evaluate the trees twice, setting treatment
#' to 1 and 0 while keeping the other columns fixed. Return the difference (1 minus 0).
#'
#' @param fit A [fit_interaction()] result with retained trees and original variable metadata.
#' @param treatment Name of a numeric 0/1 predictor in the trees. Both arms must occur.
#' @param center Subtract the average contrast over model rows in each draw? The default
#'   isolates variation around the sample mean. Each row has equal weight, including repeated visits.
#'
#' @details This experimental diagnostic includes all modifiers in the trees. It excludes
#' every term outside `bart()`, including random slopes and any separate treatment
#' coefficient. For binary outcomes the difference is on the latent probit scale.
#' This calculation does not recover a risk difference or establish a causal effect.
#' Use a single treatment column. Derived copies such as treatment products would remain fixed.
#' Check overlap between arms before interpreting the contrasts. Selection with `pairs_with`
#' affects the ranking only and leaves the contrast unchanged.
#'
#' @return A numeric matrix, one row per row of `fit$X` and one column per posterior
#'   draw in the order of `fit$scores`. Rows excluded during fitting are absent. Attributes
#'   `units`, `treatment` and `centered` describe the contrast. Memory for the matrix is
#'   about 8 bytes per row per draw.
#' @examplesIf interactive()
#' fit <- fit_interaction(mpg ~ am + wt + hp, mtcars)
#' delta <- contrast_treatment(fit, "am")
#' plot(fit$X[, "wt"], rowMeans(delta), ylab = "Centered tree contrast")
#' @export
contrast_treatment <- function(fit, treatment, center = TRUE) {
  if (!inherits(fit, "bits_fit")) stop("Use a bits_fit.", call. = FALSE)
  check_trees(fit, "contrast_treatment()")
  if (!is.logical(center) || length(center) != 1L || is.na(center)) {
    stop("`center` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.list(fit$info$variables)) stop("Use a bits_fit from bits 0.4 or later.", call. = FALSE)
  if (!is.character(treatment) || length(treatment) != 1L || is.na(treatment) ||
      !treatment %in% names(fit$info$variables)) {
    stop("Name one original predictor in the trees.", call. = FALSE)
  }
  part <- fit$info$variables[[treatment]]
  X <- fit$X
  if (!is.null(part$categories) || length(part$columns) != 1L ||
      !setequal(X[, part$columns], c(0, 1))) {
    stop("Use a numeric 0/1 treatment with both arms present.", call. = FALSE)
  }
  storage.mode(X) <- "double"
  n <- nrow(fit$scores)
  if (!length(fit$scale) || n %% length(fit$scale) != 0 || any(!is.finite(fit$scale))) {
    stop("Invalid chain scales.", call. = FALSE)
  }
  trees <- fit$trees
  o <- order(trees$posterior_sample, trees$tree)
  scale <- rep(fit$scale, each = n / length(fit$scale))
  delta <- contrast_cpp(trees$posterior_sample[o], trees$tree[o], trees$var[o], trees$value[o],
                        X, part$columns, scale, center)
  attr(delta, "units") <- fit$info$units
  attr(delta, "treatment") <- treatment
  attr(delta, "centered") <- center
  delta
}
