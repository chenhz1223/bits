#' Plot how strongly the pairs interact
#'
#' Draws the highest pairs with their intervals, a heatmap of all pairs, or the shape of one interaction.
#'
#' @param x A fit from [fit_interaction()].
#' @param type `"strength"` for the highest pairs with intervals, `"heatmap"` for the average score of
#'   every pair, or `"shape"` for how one pair interacts.
#' @param pairs How many pairs to show in the strength plot.
#' @param level Width of the intervals in the strength and shape plots, such as 0.95 for a 95% interval.
#' @param pair The two predictors to show in the shape plot, such as `c("x3", "x4")`. The first one goes on
#'   the x-axis and the second one sets the color. By default, this is the pair with the highest average score.
#' @param ... Not used.
#'
#' @details
#' The strength plot and the heatmap show the same numbers as [summary.bits_fit()]. Scores are in the units
#' of the outcome, or on the probit scale for a yes/no outcome.
#'
#' The strength plot starts at 0 because scores are never negative. A pair whose interval is far from 0 and
#' far from the other pairs stands out. An interval above 0 is not a test: noise alone also gives scores
#' above 0.
#'
#' The colors of the heatmap run from 0 to the highest score in this fit. A dark cell is therefore strong
#' only compared with the other pairs, so check the numbers in the legend.
#'
#' The shape plot has one point per row of the data. Its height is the interaction value: how much the two
#' predictors together move the prediction for that row up or down, beyond what each does alone. The point
#' is the average over the draws and the pale line is the interval. As in the scores, SHAP splits an
#' interaction equally between the two predictors, so the height is one half of the full effect. The score
#' of a pair is the average distance of these values from 0, taken in each draw. BART pulls effects towards
#' 0, most strongly in small datasets, so the values tend to be smaller than the true ones.
#'
#' Points are blue where the second predictor is low, gray near its median and orange where it is high. If
#' the interaction is a product, `x3 * x4`, the points form a cross: the orange ones rise from left to right
#' and the blue ones fall. Some shape can appear even when nothing interacts, so look at the ranking and the
#' size of the values first.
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
#' plot(fit, type = "shape", pair = c("x3", "x4"))
#'
#' # change the plot with ggplot2
#' plot(fit) + ggplot2::ggtitle("Simulated data")
#' @importFrom ggplot2 .data
#' @export
plot.bits_fit <- function(x, type = c("strength", "heatmap", "shape"), pairs = 10, level = 0.95, pair = NULL, ...) {
  type <- match.arg(type)
  check_whole_number(pairs, "pairs")
  ranking <- summary(x, level = level)
  switch(type,
         strength = plot_strength(ranking, pairs, level),
         heatmap = plot_heatmap(ranking, colnames(x$X)),
         shape = plot_shape(x, if (is.null(pair)) highest_pair(x) else pair, level))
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

# the two predictors of the pair with the highest average score
highest_pair <- function(fit) {
  place <- which(lower.tri(diag(ncol(fit$X))), arr.ind = TRUE)  # the pairs, in the order of the score columns
  colnames(fit$X)[rev(place[which.max(colMeans(fit$scores)), ])]
}

# one point per row: the average signed value of the pair, with its interval over the draws
plot_shape <- function(fit, pair, level) {
  columns <- match(pair, colnames(fit$X))
  if (length(pair) != 2 || anyNA(columns) || columns[1] == columns[2]) {
    stop("`pair` must name two different predictors of the fit: ", paste(colnames(fit$X), collapse = ", "), ".",
         call. = FALSE)
  }
  values <- pair_values(fit$trees, fit$X, columns)
  # put the values in the outcome's units. Columns are draws, and each draw uses the factor of its chain
  values <- values * rep(fit$scale, each = length(values) / length(fit$scale))
  ends <- apply(values, 1, quantile, probs = c((1 - level) / 2, (1 + level) / 2), names = FALSE)
  second <- fit$X[, columns[2]]
  points <- data.frame(x = fit$X[, columns[1]], second = second, value = rowMeans(values),
                       lower = ends[1, ], upper = ends[2, ])
  # two values, such as a category that is present or not, are easier to tell apart with two separate colors
  if (length(unique(second)) <= 2) {
    points$second <- factor(second)
    colors <- ggplot2::scale_colour_manual(values = c("#257de0", "#f47230"), name = pair[2])
  } else {
    # blue below the middle value of the second predictor, orange above it
    colors <- ggplot2::scale_colour_gradient2(low = "#257de0", mid = "grey80", high = "#f47230",
                                              midpoint = stats::median(second), name = pair[2])
  }
  ggplot2::ggplot(points, ggplot2::aes(x = .data$x, y = .data$value, colour = .data$second)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), alpha = 0.25, linewidth = 0.4) +
    ggplot2::geom_point(size = 2) +
    colors +
    ggplot2::labs(x = pair[1], y = paste0("Interaction value (average and ", 100 * level, "% interval)")) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}
