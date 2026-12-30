#' Compare the treatment contrast between regions of a modifier
#'
#' Averages [contrast_treatment()] over the rows in each region of one modifier, such as age, and puts the counts of
#' [treatment_support()] next to it. `plot()` draws both with the same regions, so you can see how much data each part
#' of the curve rests on.
#'
#' @inheritParams treatment_support
#' @param fit The result of [fit_interaction()], with its trees.
#' @param center `TRUE` subtracts the average contrast over all rows in each draw, so 0 is the average of the rows used.
#'
#' @details The contrast is averaged over the draws and over the rows of a region. Each row has the same weight, so a
#' patient with more visits counts more.
#'
#' The patients in a region also differ in their other characteristics, which can change their contrast too. The
#' contrast covers all of this. It is therefore not the same as the shape plot of one pair, which shows half of what
#' SHAP gives to that pair. Terms outside `bart()`, such as `(1 + treatment | clinic)`, are left out. See
#' [contrast_treatment()] for the other limits. For a yes/no outcome, the contrast is on the probit scale and is not a
#' difference in risk. It is a causal effect only if the design of the study supports that. `pairs_with` changes the
#' ranking of the pairs, not this contrast.
#'
#' In the plot, a hollow point marks a region in which one arm has no rows. The contrast there rests on other regions.
#'
#' **The averages are estimates, and strong changes often look too small.** BART pulls effects towards 0, most
#' strongly where there is little data. A curve that looks flat, or an end that looks weak, is therefore no evidence
#' that the effect is the same everywhere.
#'
#' **Why there are no intervals.** We tested 95% posterior intervals of these averages in 200 simulated datasets with
#' 1,000 patients, each with one and with two modifiers, and they were misleading. For a U-shape, they contained the
#' true average in only 38% to 52% of the fits closer than 1 standard deviation to the mean of the modifier, in 82% to
#' 90% between 1 and 2, and in 27% to 55% beyond 2. For a threshold, it was 96% to 99% when the predictors were not
#' correlated, and 77% to 95% with a correlation of 0.6. In the middle, the average of many rows has a narrow interval,
#' so even a small error makes it miss. At the ends, the estimate is pulled towards 0 so strongly that even a wide
#' interval misses. So do not compute such an interval from [contrast_treatment()] either.
#'
#' @return A data frame with the columns of [treatment_support()], followed by `contrast`, which is `NA` for a region
#'   without rows. `plot()` gives a `ggplot` object.
#'
#' @examplesIf interactive()
#' set.seed(1)
#' d <- data.frame(treatment = rbinom(300, 1, 0.5), age = rnorm(300, 60, 10),
#'                 clinic = factor(rep(1:10, 30)))
#' d$y <- d$treatment * (d$age - 60) / 10 + rnorm(10)[d$clinic] + rnorm(300)
#' fit <- fit_interaction(y ~ bart(treatment + age) + (1 + treatment | clinic), d)
#' by_age <- contrast_by_region(fit, "treatment", "age", d, group = "clinic")
#' by_age
#' plot(by_age)
#' @export
contrast_by_region <- function(fit, treatment, modifier, data, breaks = NULL, patient = NULL, group = NULL,
                               center = TRUE) {
  support <- treatment_support(fit, treatment, modifier, data, breaks, patient, group)
  contrast <- contrast_treatment(fit, treatment, center)
  # treatment_support() has checked that these rows are the rows of the fit
  region <- modifier_regions(rows_of_fit(fit, data)[[modifier]], breaks)
  # rows with the same weight, so averaging over the draws first gives the same number. NA for a region without rows
  support$contrast <- as.vector(tapply(rowMeans(contrast), region, mean))
  structure(support, class = c("bits_contrast", class(support)), units = fit$info$units, centered = center)
}

#' @export
print.bits_contrast <- function(x, digits = 3, ...) {
  print.bits_support(x, digits = digits, ...)
  if (!is.null(attr(x, "units"))) {
    cat("\n`contrast` is the average treatment contrast of the trees ",
        if (startsWith(attr(x, "units"), "probit")) "on the " else "in the ", attr(x, "units"),
        if (attr(x, "centered")) ", minus its average over all rows", ".\n",
        "These are estimates, and strong changes often look too small. See ?contrast_by_region.\n", sep = "")
  }
  invisible(x)
}

#' @export
plot.bits_contrast <- function(x, ...) {
  if (is.null(attr(x, "units"))) {
    stop("Plot the whole result of contrast_by_region(), not a part of it.", call. = FALSE)
  }
  panels <- c(paste0("Contrast", if (attr(x, "centered")) ", centered", "\n(", gsub("`", "", attr(x, "units")), ")"),
              "Rows per arm")
  region <- factor(x$region, levels = x$region)
  panel <- function(i) factor(panels[i], levels = panels)
  contrasts <- data.frame(region, value = x$contrast, panel = panel(1),
                          both = x$rows_0 > 0 & x$rows_1 > 0)
  contrasts <- contrasts[!is.na(contrasts$value), ]
  counts <- data.frame(region = rep(region, 2), value = c(x$rows_0, x$rows_1), panel = panel(2),
                       arm = factor(rep(0:1, each = nrow(x))))
  side <- ggplot2::position_dodge(width = 0.7)
  ggplot2::ggplot(counts, ggplot2::aes(x = .data$region, y = .data$value)) +
    ggplot2::geom_hline(data = data.frame(panel = panel(1)), ggplot2::aes(yintercept = 0), colour = "grey60",
                        linewidth = 0.4) +
    # hollow if an arm has no rows
    ggplot2::geom_point(data = contrasts, shape = ifelse(contrasts$both, 16, 21), colour = "grey30", fill = "white",
                        size = 2.8) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$arm), position = side, width = 0.62) +
    ggplot2::geom_text(ggplot2::aes(label = .data$value, group = .data$arm), position = side, vjust = -0.4, size = 3.2,
                       colour = "grey30") +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$panel), scales = "free_y", switch = "y") +
    # many labels go in two lines
    ggplot2::scale_x_discrete(drop = FALSE, guide = ggplot2::guide_axis(n.dodge = if (nrow(x) > 7) 2 else 1)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.12))) +
    ggplot2::scale_fill_manual(values = category_colors[1:2], name = attr(x, "treatment")) +
    ggplot2::labs(x = attr(x, "modifier"), y = NULL,
                  subtitle = paste0("Average contrast of the rows in each region.",
                                    if (attr(x, "centered")) " 0 is the average of all rows.",
                                    "\nEstimates: strong changes often look too small.",
                                    if (!all(contrasts$both)) "\nHollow point: no rows in one arm.")) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
                   strip.placement = "outside", panel.spacing.y = ggplot2::unit(14, "pt"))
}
