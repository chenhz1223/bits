# The plots, on hand-made scores. What is checked is the data that ggplot2 draws

hand_made <- list(scores = data.frame(`b : a` = c(1, 2, 1, 0), `c : a` = c(4, 1, 5, 0), `c : b` = c(3, 0, 6, 0),
                                      check.names = FALSE),
                  X = matrix(0, 4, 3, dimnames = list(NULL, c("a", "b", "c"))))
hand_made$predictors <- separate_predictors(hand_made$X)
class(hand_made) <- "bits_fit"

test_that("the strength plot draws the numbers of the ranking table, strongest at the top", {
  p <- plot(hand_made, level = 0.5)
  s <- summary(hand_made, level = 0.5)
  # y is 1 for the lowest line, so the first pair of the table has the highest y
  lines <- ggplot2::layer_data(p, 1)
  points <- ggplot2::layer_data(p, 2)
  lines <- lines[order(-lines$y), ]
  points <- points[order(-points$y), ]
  expect_equal(points$x, s$mean)
  expect_equal(lines$xmin, s$lower)
  expect_equal(lines$xmax, s$upper)
  expect_equal(rev(levels(p$data$pair)), s$pair)
  expect_match(ggplot2::get_labs(p)$x, "50% posterior score interval", fixed = TRUE)
})

test_that("`pairs` limits the strength plot to the highest pairs", {
  p <- plot(hand_made, pairs = 2)
  expect_equal(as.character(p$data$pair), c("c : a", "c : b"))
  expect_equal(nrow(plot(hand_made, pairs = 50)$data), 3)
})

test_that("each cell of the heatmap has the score of its own pair", {
  p <- plot(hand_made, type = "heatmap")
  means <- setNames(p$data$mean, paste(p$data$row, p$data$column))
  expect_equal(means[c("b a", "c a", "c b")], c("b a" = 1, "c a" = 2.5, "c b" = 2.25))
  expect_equal(nrow(ggplot2::layer_data(p)), 3)
})

test_that("wrong settings are refused", {
  expect_error(plot(hand_made, type = "pie"), "should be one of")
  expect_error(plot(hand_made, type = "shape", level = 1), "level")
  expect_error(plot(hand_made, type = "heatmap", level = 1), "level")
  expect_error(plot(hand_made, pairs = 0), "`pairs` must be one whole number", fixed = TRUE)
})

test_that("a real fit can be drawn, also with a categorical predictor", {
  skip_on_cran()
  d <- sim_data()
  d$site <- factor(rep(c("A", "B", "C"), length.out = nrow(d)))
  capture.output(fit <- fit_interaction(y ~ x1 + x3 + x4 + site, d, n_trees = 10))
  strength <- plot(fit)
  heatmap <- plot(fit, type = "heatmap")
  file <- tempfile(fileext = ".pdf")
  on.exit(unlink(file))
  grDevices::pdf(file)
  expect_no_warning(print(strength))
  expect_no_warning(print(heatmap))
  grDevices::dev.off()
  expect_equal(as.character(strength$data$pair[1]), "x4 : x3")
  expect_false(anyNA(heatmap$data$mean))
  expect_equal(nrow(heatmap$data), ncol(fit$scores))
})

test_that("the plot of the chains has the average score of each pair in each chain", {
  scores <- data.frame(a = c(1, 3, 5, 7), b = c(4, 4, 6, 6), c = 0)
  names(scores) <- c("x2 : x1", "x3 : x1", "x3 : x2")
  fit <- structure(list(scores = scores, scale = c(1, 1), predictors = list(x1 = list(), x2 = list(), x3 = list()),
                        settings = list(chains = 2, draws = 2)), class = "bits_fit")
  p <- plot(fit, type = "chains", pairs = 2)
  expect_equal(as.character(p$data$pair), rep(c("x3 : x1", "x2 : x1"), each = 2))
  expect_equal(p$data$chain, c(1, 2, 1, 2))
  expect_equal(p$data$mean, c(4, 6, 2, 6))
  expect_equal(p$layers[[1]]$data$mean, c(5, 4))
  expect_equal(levels(p$data$pair), c("x2 : x1", "x3 : x1"))
  fit$scale <- 1
  expect_error(plot(fit, type = "chains"), "does not say which draws")
  fit$settings <- list(chains = 1, draws = 4)
  expect_error(plot(fit, type = "chains"), "only one chain")
})
