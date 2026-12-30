#' Compare the treatment contrast between regions of a modifier
#'
#' Averages [contrast_treatment()] over the rows in each region of one modifier, such as age, and puts the counts of
#' [treatment_support()] next to it. `plot()` draws both with the same regions, so you can see how much data each part
#' of the curve rests on.
#'
#' @inheritParams treatment_support
#' @param fit The result of [fit_interaction()], with its trees.
#' @param center `TRUE` subtracts the average contrast over all rows in each draw, so 0 is the average of the rows used.
#' @param level Width of the intervals, such as 0.95 for a 95% interval.
#'
#' @details The contrast is averaged over the rows of a region within each draw. The table then has the average and the
#' interval of these averages over the draws. So the interval is about the average of the region, not about a single
#' patient. Each interval is for one region by itself, not for all regions together. Each row has the same weight, so a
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
#' BART pulls effects towards 0, most strongly where there is little data. An interval that contains 0 is therefore no
#' evidence that the region does not differ from the average, or, with `center = FALSE`, that the treatment has no
#' effect there.
#'
#' **Take care at the ends of a curve.** A strong change there probably looks too small, and its interval can miss the
#' truth. We looked at the contrast of single rows in 300 simulated datasets with a U-shape and 400 or 1,000 patients.
#' Closer than 1 standard deviation to the mean of the modifier, 95% intervals contained the truth for 93% to 97% of the
#' rows. Beyond 2 standard deviations, it was only 20% to 66%. We have not yet tested the averages of regions.
#'
#' @return A data frame with the columns of [treatment_support()], followed by `contrast`, `lower` and `upper`. These
#'   three are `NA` for a region without rows. `plot()` gives a `ggplot` object.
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
                               center = TRUE, level = 0.95) {
  check_level(level)
  support <- treatment_support(fit, treatment, modifier, data, breaks, patient, group)
  contrast <- contrast_treatment(fit, treatment, center)
  # treatment_support() has checked that these rows are the rows of the fit
  region <- modifier_regions(rows_of_fit(fit, data)[[modifier]], breaks)
  rows <- tabulate(region, nlevels(region))
  sums <- rowsum(contrast, as.integer(region))  # regions x draws, without the empty regions
  drawn <- vapply(seq_along(rows), function(r) {
    if (rows[r] == 0) return(rep(NA_real_, 3))
    average <- sums[as.character(r), ] / rows[r]
    c(mean(average), stats::quantile(average, c((1 - level) / 2, (1 + level) / 2), names = FALSE))
  }, numeric(3))
  support$contrast <- drawn[1, ]
  support$lower <- drawn[2, ]
  support$upper <- drawn[3, ]
  structure(support, class = c("bits_contrast", class(support)), units = fit$info$units, centered = center,
            level = level)
}

#' @export
print.bits_contrast <- function(x, digits = 3, ...) {
  print.bits_support(x, digits = digits, ...)
  if (!is.null(attr(x, "level"))) {
    cat("\n`contrast` is the average treatment contrast of the trees ",
        if (startsWith(attr(x, "units"), "probit")) "on the " else "in the ", attr(x, "units"),
        if (attr(x, "centered")) ", minus its average over all rows", ", with ", 100 * attr(x, "level"),
        "% posterior intervals.\n", sep = "")
  }
  invisible(x)
}

#' @export
plot.bits_contrast <- function(x, ...) {
  if (is.null(attr(x, "level"))) {
    stop("Plot the whole result of contrast_by_region(), not a part of it.", call. = FALSE)
  }
  panels <- c(paste0("Contrast", if (attr(x, "centered")) ", centered", "\n(", gsub("`", "", attr(x, "units")), ")"),
              "Rows per arm")
  region <- factor(x$region, levels = x$region)
  panel <- function(i) factor(panels[i], levels = panels)
  contrasts <- data.frame(region, value = x$contrast, lower = x$lower, upper = x$upper, panel = panel(1),
                          both = x$rows_0 > 0 & x$rows_1 > 0)
  contrasts <- contrasts[!is.na(contrasts$value), ]
  counts <- data.frame(region = rep(region, 2), value = c(x$rows_0, x$rows_1), panel = panel(2),
                       arm = factor(rep(0:1, each = nrow(x))))
  side <- ggplot2::position_dodge(width = 0.7)
  ggplot2::ggplot(counts, ggplot2::aes(x = .data$region, y = .data$value)) +
    ggplot2::geom_hline(data = data.frame(panel = panel(1)), ggplot2::aes(yintercept = 0), colour = "grey60",
                        linewidth = 0.4) +
    ggplot2::geom_linerange(data = contrasts, ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                            colour = "grey30", linewidth = 0.8) +
    # hollow if an arm has no rows
    ggplot2::geom_point(data = contrasts, shape = ifelse(contrasts$both, 16, 21), colour = "grey30", fill = "white",
                        size = 2) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$arm), position = side, width = 0.62) +
    ggplot2::geom_text(ggplot2::aes(label = .data$value, group = .data$arm), position = side, vjust = -0.4, size = 3.2,
                       colour = "grey30") +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$panel), scales = "free_y", switch = "y") +
    # many labels go in two lines
    ggplot2::scale_x_discrete(drop = FALSE, guide = ggplot2::guide_axis(n.dodge = if (nrow(x) > 7) 2 else 1)) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.12))) +
    ggplot2::scale_fill_manual(values = category_colors[1:2], name = attr(x, "treatment")) +
    ggplot2::labs(x = attr(x, "modifier"), y = NULL,
                  subtitle = paste0("Average contrast of the rows in each region, with ", 100 * attr(x, "level"),
                                    "% posterior intervals.\nEach row used by the model has the same weight.",
                                    if (attr(x, "centered")) " 0 is the average of all rows.",
                                    if (!all(contrasts$both)) "\nHollow point: no rows in one arm.")) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
                   strip.placement = "outside", panel.spacing.y = ggplot2::unit(14, "pt"))
}
