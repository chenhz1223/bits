#' Plot how strongly the pairs interact
#'
#' Draws the highest pairs with their intervals, the average scores of each chain, a heatmap of all pairs, or the shape
#' of one interaction.
#'
#' @param x A fit from [fit_interaction()].
#' @param type `"strength"` for the highest pairs with intervals, `"chains"` for the average score of the highest pairs
#'   in each chain, `"heatmap"` for the average score of every pair, or `"shape"` for how one pair interacts.
#' @param pairs How many pairs to show in the strength plot and in the plot of the chains.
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
#' The plot of the chains shows whether a new fit would give similar scores. Each circle is the average score of a pair
#' in one chain, and the vertical mark is the average over all chains. Each chain starts from the beginning, so circles
#' that are far apart mean that the score is uncertain. To judge the order of two pairs, use [compare_pairs()], because
#' their circles can overlap even when every chain favors the same pair. [diagnose_interactions()] gives the numbers and
#' explains what to do. Chains that agree are not evidence for an interaction.
#'
#' The colors of the heatmap run from 0 to the highest score in this fit. A dark cell is therefore strong
#' only compared with the other pairs, so check the numbers in the legend. If only some pairs were scored, with
#' `pairs_with` in [fit_interaction()], the strength plot, the plot of the chains and the heatmap show only these.
#'
#' The shape plot has one point per row of the data. Its height is the interaction value: how much the two
#' predictors together move the prediction for that row up or down, beyond what each does alone. The point
#' is the average over the draws and the pale line is the interval. As in the scores, SHAP splits an
#' interaction equally between the two predictors, so the height is one half of the full effect. The score
#' of a pair is the average distance of these values from 0, taken in each draw. BART pulls effects towards
#' 0, most strongly in small datasets, so the values tend to be smaller than the true ones.
#' The shape plot does not work for a fit with `keep_trees = FALSE`.
#'
#' **Use the shape plot to see the form of an interaction, not its size.** We simulated 6,400 datasets in which one
#' patient characteristic changes the effect of a randomized treatment, with 400 or 1,000 patients in 20 clinics. The
#' effect changed in a straight line, leveled off, jumped at a threshold, or was U-shaped. `(1 + treatment | clinic)`
#' was in all models.
#'
#' | True shape | Real pair highest | Size of the curve, 1 is correct | Points inside their 95% interval |
#' |---|---|---|---|
#' | Straight line | 62% to 100% | 0.30 to 0.86 | 82% to 90% |
#' | Levels off | 78% to 100% | 0.43 to 0.93 | 84% to 91% |
#' | Threshold | 76.5% to 100% | 0.49 to 0.94 | 84% to 96% |
#' | U-shape | 39% to 100% | 0.09 to 0.66 | 57% to 77% |
#'
#' Each range covers 8 settings. "Real pair highest" is the share of datasets in which the real pair had the highest
#' average score. For the size, the heights were doubled first, because they show one half of the effect. The sizes are
#' medians, and the last column shows averages. The lowest sizes, and the lowest shares for the real pair, were always
#' in settings with 400 patients and a weak interaction. The typical curve was too flat in every setting, and the
#' intervals often missed the truth. U-shapes need more data to be found, and look much flatter than they are.
#'
#' The intervals were least reliable at the ends of a curve that keeps changing there. For patients 2 or more standard
#' deviations from the mean of the characteristic, they contained the truth for 38% to 70% of the points with a straight
#' line, and for 22% to 60% with a U-shape. Closer than 1 standard deviation, it was 90% to 94% and 53% to 74%. The ends
#' were not worse for effects that had leveled off or passed a threshold.
#'
#' **Longer chains do not repair the curves.** We fitted 200 of these datasets again, 40 in each of 3 settings with a
#' U-shape and 2 with a threshold, with chains 10 times as long (`warmup = 10000`, `draws = 10000`). The average size
#' of the curve rose by 0.01 at most, and the share of points inside their interval by about 2 points at most. R-hat of
#' the real pair was above 1.10 in up to 43% of the datasets with the default settings, and in none with the longer
#' chains. So a good R-hat does not mean that the size of a curve is right. 40 chains of the default length did not
#' change the size either. The longer chains took about 8 times as long to run.
#'
#' Points are blue where the second predictor is low, gray near its median and orange where it is high. If
#' the interaction is a product, `x3 * x4`, the points form a cross: the orange ones rise from left to right
#' and the blue ones fall. Some shape can appear even when nothing interacts, so look at the ranking and the
#' size of the values first.
#'
#' A categorical predictor can be either of the two. As the second one, it has one color per category, up to
#' 7. As the first one, it has one place on the x-axis per category, and the points are spread out sideways
#' to keep them apart.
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
#' plot(fit, type = "chains")
#' plot(fit, type = "heatmap")
#' plot(fit, type = "shape", pair = c("x3", "x4"))
#'
#' # change the plot with ggplot2
#' plot(fit) + ggplot2::ggtitle("Simulated data")
#' @importFrom ggplot2 .data
#' @export
plot.bits_fit <- function(x, type = c("strength", "chains", "heatmap", "shape"), pairs = 10, level = 0.95,
                          pair = NULL, ...) {
  type <- match.arg(type)
  check_whole_number(pairs, "pairs")
  check_level(level)
  if (type == "shape") check_trees(x, "The shape plot")
  switch(type,
         strength = plot_strength(summary(x, level = level), pairs, level, some_pairs_title(x)),
         chains = plot_chains(x, pairs),
         heatmap = plot_heatmap(mean_scores(x$scores), names(x$predictors), scored_pairs(x), some_pairs_title(x)),
         shape = plot_shape(x, if (is.null(pair)) highest_pair(x) else pair, level))
}

# a line above the plot if only some pairs were scored, or NULL
some_pairs_title <- function(fit) {
  pairs_with <- fit$settings$pairs_with
  if (!is.null(pairs_with)) paste0("Only pairs with ", paste(pairs_with, collapse = " or "))
}

# the highest pairs, strongest at the top: a point for the average score and a line for the interval
plot_strength <- function(ranking, pairs, level, title = NULL) {
  shown <- utils::head(ranking, pairs)
  shown$pair <- factor(shown$pair, levels = rev(shown$pair))
  ggplot2::ggplot(shown, ggplot2::aes(x = .data$mean, y = .data$pair)) +
    ggplot2::geom_linerange(ggplot2::aes(xmin = .data$lower, xmax = .data$upper), colour = "#2370cd", linewidth = 0.8) +
    ggplot2::geom_point(colour = "#2370cd", size = 2.8) +
    ggplot2::scale_x_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0.01, 0.05))) +
    ggplot2::labs(x = paste0("Interaction score (average and ", 100 * level, "% posterior score interval)"), y = NULL,
                  subtitle = title) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank())
}

# the highest pairs, strongest at the top: a circle for the average score in each chain and a mark for all of them
plot_chains <- function(fit, pairs) {
  chains <- fit_info(fit)$chains
  if (is.na(chains)) {
    stop("This fit does not say which draws belong to which chain. Fit the model again.", call. = FALSE)
  }
  if (chains < 2) stop("This fit has only one chain, so there is nothing to compare.", call. = FALSE)
  means <- mean_scores(fit$scores)
  shown <- utils::head(order(-means), pairs)
  by_chain <- lapply(fit$scores[shown], function(x) colMeans(matrix(x, ncol = chains)))
  names <- factor(names(fit$scores)[shown], levels = rev(names(fit$scores)[shown]))
  points <- data.frame(pair = rep(names, each = chains), chain = rep(seq_len(chains), length(shown)),
                       mean = unlist(by_chain, use.names = FALSE))
  overall <- data.frame(pair = names, mean = unname(means[shown]))
  ggplot2::ggplot(points, ggplot2::aes(x = .data$mean, y = .data$pair)) +
    ggplot2::geom_point(data = overall, shape = "|", colour = "grey45", size = 7) +
    ggplot2::geom_point(shape = 21, colour = "#2370cd", fill = "#2370cd59", size = 2.8) +
    ggplot2::scale_x_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0.01, 0.05))) +
    ggplot2::labs(x = "Average score in each chain (circles) and in all chains (mark)", y = NULL,
                  subtitle = some_pairs_title(fit)) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank())
}

# the average score of every scored pair, with the predictors in the order of the model
plot_heatmap <- function(means, predictors, pairs = pair_table(predictors), title = NULL) {
  cells <- data.frame(row = predictors[pairs$first], column = predictors[pairs$second], mean = unname(means))
  cells$row <- factor(cells$row, levels = rev(predictors[-1]))
  cells$column <- factor(cells$column, levels = predictors[-length(predictors)])
  ggplot2::ggplot(cells, ggplot2::aes(x = .data$column, y = .data$row, fill = .data$mean)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1) +
    ggplot2::scale_fill_gradient(low = "#cce3fd", high = "#0e3d7e", limits = c(0, NA), name = "Average\nscore") +
    ggplot2::coord_equal() +
    ggplot2::labs(x = NULL, y = NULL, subtitle = title) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

# the two predictors of the pair with the highest average score
highest_pair <- function(fit) {
  if (all(fit$scores == 0)) {
    stop("No positive pair scores, so there is no highest pair to draw. Name two predictors in `pair`.", call. = FALSE)
  }
  highest <- scored_pairs(fit)[leaders(mean_scores(fit$scores)), ]
  if (nrow(highest) > 1) {
    stop("Several pairs share the highest average score: ", paste0("`", highest$pair, "`", collapse = ", "),
         ". Name two predictors in `pair`.", call. = FALSE)
  }
  pair <- c(highest$second, highest$first)
  # the second one sets the color, so it should not be the one with many categories
  if (length(fit$predictors[[pair[2]]]$categories) > length(category_colors)) pair <- rev(pair)
  names(fit$predictors)[pair]
}

# the values of one predictor in the rows of the model: numbers, or a factor if it is categorical
predictor_values <- function(fit, predictor) {
  part <- fit$predictors[[predictor]]
  columns <- fit$X[, part$columns, drop = FALSE]
  if (is.null(part$categories)) return(columns[, 1])
  # with two categories there is only a column for the second one
  category <- if (ncol(columns) == 1) 1 + columns[, 1] else max.col(columns, ties.method = "first")
  factor(part$categories[category], levels = part$categories)
}

category_colors <- c("#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2")

# one point per row: the average signed value of the pair, with its interval over the draws
plot_shape <- function(fit, pair, level) {
  numbers <- pair_numbers(fit, pair, "pair")
  first <- predictor_values(fit, numbers[1])
  second <- predictor_values(fit, numbers[2])
  if (is.factor(second) && nlevels(second) > length(category_colors)) {
    stop("`", pair[2], "` has ", nlevels(second), " categories, and colors can show at most ", length(category_colors),
         ". Put it on the x-axis by naming it first in `pair`.", call. = FALSE)
  }
  values <- pair_values(fit$trees, fit$X, numbers, predictor_numbers(fit$predictors))
  # The average and the interval of each row, over the draws. A few rows at a time, because copies of the whole table
  # would need much memory. Columns are draws, and each draw uses the factor of its chain to get the outcome's units
  factors <- rep(fit$scale, each = ncol(values) / length(fit$scale))
  blocks <- split(seq_len(nrow(values)), ceiling(seq_len(nrow(values)) / 100))
  drawn <- do.call(cbind, lapply(blocks, function(rows) {
    block <- values[rows, , drop = FALSE] * rep(factors, each = length(rows))
    rbind(rowMeans(block), apply(block, 1, quantile, probs = c((1 - level) / 2, (1 + level) / 2), names = FALSE))
  }))
  # two numbers, such as 0 and 1, are easier to tell apart with two separate colors
  if (length(unique(second)) <= 2) second <- factor(second)
  points <- data.frame(x = first, second = second, value = drawn[1, ], lower = drawn[2, ],
                       upper = drawn[3, ])
  if (is.factor(second)) {
    colors <- ggplot2::scale_colour_manual(values = category_colors, name = pair[2])
  } else {
    # blue below the middle value of the second predictor, orange above it
    colors <- ggplot2::scale_colour_gradient2(low = "#257de0", mid = "grey80", high = "#f47230",
                                              midpoint = stats::median(second), name = pair[2])
  }
  # rows of the same category would cover each other, so spread them out sideways
  spread <- if (is.factor(first)) ggplot2::position_jitter(width = 0.25, height = 0, seed = 1) else "identity"
  ggplot2::ggplot(points, ggplot2::aes(x = .data$x, y = .data$value, colour = .data$second)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linewidth = 0.4) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$lower, ymax = .data$upper), alpha = 0.25, linewidth = 0.4,
                            position = spread) +
    ggplot2::geom_point(size = 2, position = spread) +
    colors +
    ggplot2::labs(x = pair[1], y = paste0("Interaction value\n(average and ", 100 * level, "% posterior interval)")) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}
