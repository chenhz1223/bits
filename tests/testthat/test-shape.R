# The signed values of one pair, and the plot of them

test_that("the values of one pair agree with the slow checker", {
  for (case in readRDS(test_path("fixtures", "python_scores.rds"))[c("groups", "rows exactly on a split")]) {
    pair <- ncol(case$X) - 1:0  # the last two predictors: x3 and x4 in the first case
    draws <- split(case$trees, case$trees$posterior_sample)[1:min(3, max(case$trees$posterior_sample))]
    slow <- sapply(draws, function(draw) {
      Reduce(`+`, lapply(split(draw, draw$tree), function(tree) slow_shap_tree(tree, case$X)))[, pair[1], pair[2]]
    })
    fast <- pair_values(do.call(rbind, draws), case$X, pair)
    expect_gt(max(abs(slow)), 0)
    expect_equal(fast, unname(slow), tolerance = 1e-10)
    # the order of the two predictors does not change the value
    expect_identical(pair_values(do.call(rbind, draws), case$X, rev(pair)), fast)
  }
})

test_that("the average distance from 0 is the score, for every pair", {
  case <- readRDS(test_path("fixtures", "python_scores.rds"))[["groups"]]
  for (a in 2:ncol(case$X)) for (b in 1:(a - 1)) {
    expect_equal(colMeans(abs(pair_values(case$trees, case$X, c(a, b)))), case$scores[, a, b], tolerance = 1e-10)
  }
})

test_that("the shape plot shows the true interaction, in the outcome's units", {
  skip_on_cran()
  for (formula in list(y ~ x1 + x2 + x3 + x4, y ~ bart(x1 + x2 + x3 + x4) + (1 | g))) {
    d <- sim_data(n = 600, group_sd = 1)
    d$y <- 100 * d$y
    capture.output(fit <- fit_interaction(formula, d, n_trees = 50, warmup = 200, draws = 200))
    p <- plot(fit, type = "shape", pair = c("x4", "x3"))
    # the true value is one half of 100 * x3 * x4, after removing the averages
    truth <- 100 * (d$x3 - mean(d$x3)) * (d$x4 - mean(d$x4)) / 2
    expect_gt(cor(p$data$value, truth), 0.9)
    # BART pulls values towards 0, less so with more data, so the slope is somewhat below 1.
    # Forgetting the half or the outcome's units would put it far outside these limits
    slope <- unname(coef(lm(p$data$value ~ truth))[2])
    expect_gt(slope, 0.6)
    expect_lt(slope, 1.1)
    expect_equal(p$data$x, d$x4, ignore_attr = TRUE)
    expect_equal(p$data$second, d$x3, ignore_attr = TRUE)
    expect_true(all(p$data$lower <= p$data$value & p$data$value <= p$data$upper))
    # by default, the pair with the highest score
    expect_equal(plot(fit, type = "shape")$data$x, d$x3, ignore_attr = TRUE)
  }
})

test_that("a categorical predictor can be the color or the x-axis, and wrong pairs are refused", {
  skip_on_cran()
  d <- sim_data()
  d$site <- factor(rep(c("A", "B", "C"), length.out = nrow(d)))
  capture.output(fit <- fit_interaction(y ~ x3 + x4 + site, d, n_trees = 10, warmup = 100, draws = 50))
  # `site` as the color: one color per category
  p <- plot(fit, type = "shape", pair = c("x3", "site"))
  expect_equal(p$data$second, d$site)
  expect_equal(length(unique(ggplot2::layer_data(p, 3)$colour)), 3)
  # `site` on the x-axis: each point stays next to its category, and its line stays with it
  p <- plot(fit, type = "shape", pair = c("site", "x3"))
  expect_equal(p$data$x, d$site)
  points <- ggplot2::layer_data(p, 3)
  expect_equal(round(as.numeric(points$x)), as.integer(d$site))
  expect_equal(points$x, ggplot2::layer_data(p, 2)$x)
  for (pair in list("x3", c("x3", "x3"), c("x3", "site.B"), c("x3", "x4", "site"))) {
    expect_error(plot(fit, type = "shape", pair = pair), "must name two different predictors", fixed = TRUE)
  }
})

test_that("a predictor with many categories goes on the x-axis", {
  skip_on_cran()
  d <- sim_data()
  d$site <- factor(rep(letters[1:8], length.out = nrow(d)))
  d$y <- d$x3 + rep(c(-3, 3), length.out = nrow(d)) * d$x3
  capture.output(fit <- fit_interaction(y ~ site + x3, d, n_trees = 10, warmup = 100, draws = 50))
  expect_equal(plot(fit, type = "shape")$data$x, d$site)
  expect_error(plot(fit, type = "shape", pair = c("x3", "site")), "`site` has 8 categories", fixed = TRUE)
})

test_that("without positive scores, the pair must be named", {
  fit <- readRDS(test_path("fixtures", "fit_v0.3.0.rds"))$fit
  fit$scores[] <- 0
  expect_error(plot(fit, type = "shape"), "Name two predictors in `pair`", fixed = TRUE)
  expect_s3_class(plot(fit, type = "shape", pair = c("x1", "x3")), "ggplot")
})
