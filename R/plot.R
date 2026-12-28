#' Plot how strongly the pairs interact
#'
#' Draws the scores of a fit, either as the highest pairs with their intervals or as a heatmap of all pairs.
#'
#' @param x A fit from [fit_interaction()].
#' @param type `"strength"` for the highest pairs with intervals, or `"heatmap"` for the average score of
#'   every pair.
#' @param pairs How many pairs to show in the strength plot.
#' @param level Width of the interval in the strength plot, such as 0.95 for a 95% interval.
#' @param ... Not used.
#'
#' @details
#' The plots show the same numbers as [summary.bits_fit()]. Scores are in the units of the outcome, or on
#' the probit scale for a yes/no outcome.
#'
#' The strength plot starts at 0 because scores are never negative. A pair whose interval is far from 0 and
#' far from the other pairs stands out. An interval above 0 is not a test: noise alone also gives scores
#' above 0.
#'
#' The colors of the heatmap run from 0 to the highest score in this fit. A dark cell is therefore strong
#' only compared with the other pairs, so check the numbers in the legend.
#'
#' @return A `ggplot` object, which can be changed with the functions of the `ggplot2` package. Inside a
#'   loop or a function, use [print()] to draw it.
#'
#' @examplesIf interactive()
#' # x3 and x4 interact
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200), x4 = rnorm(200))
#' d$y <- d$x1 + d$x2 + d$x3 * d$x4 + rnorm(200, 0, 0.3)
#'
#' fit <- fit_interaction(y ~ x1 + x2 + x3 + x4, d)
#' plot(fit)
#' plot(fit, type = "heatmap")
#'
#' # change the plot with ggplot2
#' plot(fit) + ggplot2::ggtitle("Simulated data")
#' @importFrom ggplot2 .data
#' @export
plot.bits_fit <- function(x, type = c("strength", "heatmap"), pairs = 10, level = 0.95, ...) {
  type <- match.arg(type)
  check_whole_number(pairs, "pairs")
  ranking <- summary(x, level = level)
  if (type == "strength") plot_strength(ranking, pairs, level) else plot_heatmap(ranking, colnames(x$X))
}

# the highest pairs, strongest at the top: a point for the average score and a line for the interval
plot_strength <- function(ranking, pairs, level) {
  shown <- utils::head(ranking, pairs)
  shown$pair <- factor(shown$pair, levels = rev(shown$pair))
  ggplot2::ggplot(shown, ggplot2::aes(x = .data$mean, y = .data$pair)) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data$lower, xmax = .data$upper), colour = "#2370cd", linewidth = 0.8) +
    ggplot2::geom_point(colour = "#2370cd", size = 2.8) +
    ggplot2::scale_x_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0.01, 0.05))) +
    ggplot2::labs(x = paste0("Interaction score (average and ", 100 * level, "% interval)"), y = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank())
}

# the average score of every pair, with the predictors in the order of the model
plot_heatmap <- function(ranking, predictors) {
  place <- which(lower.tri(diag(length(predictors))), arr.ind = TRUE)
  cells <- data.frame(row = predictors[place[, "row"]], column = predictors[place[, "col"]])
  cells$mean <- ranking$mean[match(paste(cells$row, cells$column, sep = " : "), ranking$pair)]
  cells$row <- factor(cells$row, levels = rev(predictors[-1]))
  cells$column <- factor(cells$column, levels = predictors[-length(predictors)])
  ggplot2::ggplot(cells, ggplot2::aes(x = .data$column, y = .data$row, fill = .data$mean)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1) +
    ggplot2::scale_fill_gradient(low = "#cce3fd", high = "#0e3d7e", limits = c(0, NA), name = "Average\nscore") +
    ggplot2::coord_equal() +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}
