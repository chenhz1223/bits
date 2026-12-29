# fit_interaction() keeps what the scores were made from

fit_quietly <- function(...) {
  capture.output(fit <- fit_interaction(..., n_trees = 10))
  fit
}

test_that("fit_interaction() and calc.interaction() give the same scores", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  fit <- fit_quietly(y ~ x1 + x2 + x3 + x4, d)
  expect_identical(fit$scores, scores(y ~ x1 + x2 + x3 + x4, d))
  expect_s3_class(fit, "bits_fit")
})

test_that("the scores can be made again from a fit that was saved and opened", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  d$yes <- as.integer(d$y > 0)
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file))
  for (f in list(y ~ bart(x1 + x2 + x3 + x4) + (1 | g), y ~ x1 + x2 + x3 + x4, yes ~ x1 + x2 + x3 + x4)) {
    fit <- fit_quietly(f, d)
    saveRDS(fit, file)
    opened <- readRDS(file)
    expect_identical(opened, fit)
    # a model that lost its trees would give only zeros here
    expect_identical(score_pairs(opened$trees, opened$X, opened$scale, opened$predictors), fit$scores)
    expect_gt(mean(opened$scores[["x4 : x3"]]), 0)
  }
})

test_that("the kept trees and predictors belong together", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  d$y[1:5] <- NA
  fit <- fit_quietly(y ~ bart(x1 + x2 + x3 + x4) + (1 | g), d)
  # rows with a missing outcome are not in the model
  expect_equal(unname(fit$X), unname(as.matrix(d[-(1:5), c("x1", "x2", "x3", "x4")])), ignore_attr = TRUE)
  expect_equal(max(fit$trees$n), 145)
  expect_equal(max(fit$trees$posterior_sample), nrow(fit$scores))
  expect_length(fit$scale, 4)
})

test_that("a fit does not carry the user's other data", {
  skip_on_cran()
  run <- function() {
    unrelated <- rnorm(1e6)
    fit_quietly(y ~ x1 + x2 + x3 + x4, sim_data())
  }
  fit <- run()
  expect_type(fit$formula, "character")
  expect_equal(length(serialize(fit, NULL)), length(serialize(fit_quietly(y ~ x1 + x2 + x3 + x4, sim_data()), NULL)))
})

test_that("printing a fit is short and names the highest pair first", {
  skip_on_cran()
  fit <- fit_quietly(y ~ x1 + x2 + x3 + x4, sim_data())
  shown <- capture.output(print(fit))
  expect_lt(length(shown), 17)
  expect_match(shown[3], "150 rows, 4 scored predictors, 4 chains with 1000 draws each", fixed = TRUE)
  expect_equal(shown[4], "Scores are in the units of `y`.")
  expect_match(shown[8], "^ *x4 : x3")
})
