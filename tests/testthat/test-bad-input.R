test_that("fewer than two predictors gives a clear error", {
  skip_on_cran()
  expect_error(scores(y ~ x1, sim_data()), "at least 2 predictors")
  expect_error(scores(y ~ bart(x1) + (1 | g), sim_data()), "at least 2 predictors")
})

test_that("unknown columns stop with an error", {
  skip_on_cran()
  d <- sim_data()
  expect_error(scores(y ~ x1 + nope, d))
  expect_error(scores(y ~ bart(x1 + nope) + (1 | g), d))
  expect_error(scores(y ~ bart(x1 + x2) + (1 | nope), d))
})

test_that("input the function does not support stops with an error", {
  skip_on_cran()
  d <- sim_data()
  expect_error(scores("y ~ x1 + x2", d))
  expect_error(scores(y ~ x1 * x2, d))
  expect_error(scores(y ~ exp(x1) + x2, d))
  d$y <- factor(d$y > 0)
  expect_error(suppressWarnings(scores(y ~ x1 + x2, d)))
})
