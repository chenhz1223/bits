test_that("fewer than two predictors gives a clear error", {
  skip_on_cran()
  expect_error(scores(y ~ x1, sim_data()), "at least 2 predictors")
  expect_error(scores(y ~ bart(x1) + (1 | g), sim_data()), "at least 2 predictors")
})

test_that("scored terms that are not columns are named", {
  d <- sim_data()
  expect_error(scores(y ~ x1 + nope, d), "Not found: nope")
  expect_error(scores(y ~ bart(x1 + nope) + (1 | g), d), "Not found: nope")
  expect_error(scores(y ~ exp(x1) + x2, d), "Not found: exp(x1)", fixed = TRUE)
  expect_error(scores(y ~ bart(exp(x1) + x2) + (1 | g), d), "Not found: exp(x1)", fixed = TRUE)
  expect_error(scores(y ~ x1 * x2, d), "Not found: x1:x2")
  expect_error(scores(exp(y) ~ x1 + x2, d), "outcome must be a column")
})

test_that("an outcome that is not numeric gives a clear error", {
  d <- sim_data()
  d$y <- factor(d$y > 0)
  expect_error(scores(y ~ x1 + x2, d), "Code a yes/no outcome as 0 and 1")
  expect_error(scores(y ~ bart(x1 + x2) + (1 | g), d), "Code a yes/no outcome as 0 and 1")
  d$y <- as.character(d$y)
  expect_error(scores(y ~ x1 + x2, d), "Code a yes/no outcome as 0 and 1")
})

test_that("missing predictor or group values are named in models with groups", {
  d <- sim_data()
  d$x1[1:3] <- NA
  d$g[4] <- NA
  expect_error(scores(y ~ bart(x1 + x2) + (1 | g), d), "Missing values in: x1, g")
  expect_error(scores(y ~ x1 + bart(x2 + x3) + (1 | g), d), "Missing values in: x1, g")
  # stan4bart also fails if the variable is only mentioned to leave it out
  expect_error(scores(y ~ bart(. - g - x1) + (1 | g), d), "Missing values in: .*x1")
})

test_that("input that works is not blocked", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  d$x1[1:3] <- NA
  ran <- function(formula, data) nrow(passed_to_shap(formula, data, n_trees = 3)$result)
  expect_equal(ran(y ~ x1 + x2, d), 4000)                          # dbarts drops the rows
  expect_equal(ran(y ~ bart(x2 + x3) + (1 | g), d), 4000)          # x1 is not used
  expect_equal(ran(y ~ exp(x4) + bart(x2 + x3) + (1 | g), d), 4000) # a transformation outside bart()
  expect_equal(ran(y ~ bart(. - g) + (1 | g), d[c("x2", "x3", "g", "y")]), 4000)
  d$y[5] <- NA
  expect_equal(ran(y ~ bart(x2 + x3) + (1 | g), d), 4000)          # a missing outcome is dropped
  expect_equal(ran(y ~ x2 + x3, transform(d, y = y > 0)), 4000)    # TRUE/FALSE outcome
})

test_that("a formula given as text stops with an error", {
  expect_error(scores("y ~ x1 + x2", sim_data()))
})
