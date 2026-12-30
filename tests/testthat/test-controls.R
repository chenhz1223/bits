test_that("k and adapt_delta are checked before sampling", {
  d <- sim_data()
  for (bad in list(0, -1, Inf, NA_real_, 1:2, "2", TRUE)) {
    expect_error(fit_interaction(y ~ x1 + x2, d, k = bad), "`k`")
    expect_error(calc.interaction(y ~ x1 + x2, d, adapt_delta = bad), "`adapt_delta`")
  }
  expect_error(fit_interaction(y ~ x1 + x2, d, adapt_delta = 1), "below 1")
  expect_error(fit_interaction(y ~ x1 + x2, d, adapt_delta = 0.95), "uses dbarts")
})

test_that("the controls reach the right backend and NULL leaves the prior alone", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  f <- y ~ bart(x1 + x2) + (1 | g)
  seen <- NULL
  observe <- function(...) {
    seen <<- list(...)
    stop("captured")
  }
  local_mocked_bindings(stan4bart = observe)
  expect_error(calc.interaction(f, d, k = 3L, adapt_delta = 0.95), "captured")
  expect_identical(seen$bart_args$k, 3)
  expect_identical(seen$stan_args, list(adapt_delta = 0.95))
  expect_error(fit_interaction(f, d), "captured")
  expect_false("k" %in% names(seen$bart_args))
  expect_false("stan_args" %in% names(seen))
  local_mocked_bindings(bart2 = observe, .package = "dbarts")
  expect_error(fit_interaction(y ~ x1 + x2, d, k = 1.5), "captured")
  expect_identical(seen$k, 1.5)
  expect_error(fit_interaction(y ~ x1 + x2, d), "captured")
  expect_false("k" %in% names(seen))
})

test_that("a saved fit and a comparison record changes to sampling and shrinkage", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  capture.output(fit <- fit_interaction(y ~ bart(x1 + x2 + x3) + (1 | g), d, n_trees = 5,
                                        cores = 1, chains = 2, warmup = 60, draws = 40,
                                        keep_trees = FALSE, k = 1.5, adapt_delta = 0.95))
  expect_equal(fit$settings$k, 1.5)
  expect_equal(fit$settings$adapt_delta, 0.95)
  old <- fit
  old$settings$k <- old$settings$adapt_delta <- NULL
  notes <- fit_differences(old, fit)
  expect_true(any(grepl("`k`", notes)))
  expect_true(any(grepl("`adapt_delta`", notes)))
})

test_that("fixed k works for both outcome types and changes the plain fit", {
  skip_on_cran()
  d <- sim_data()
  d$binary <- as.integer(d$y > 0)
  run <- function(f, ...) {
    capture.output(x <- calc.interaction(f, d, n_trees = 6, chains = 1, warmup = 50,
                                         draws = 30, cores = 1, ...))
    x
  }
  f <- y ~ x1 + x2 + x3 + x4
  expect_identical(run(f), run(f, k = 2))
  expect_false(identical(run(f, k = 1), run(f, k = 3)))
  expect_true(all(is.finite(as.matrix(run(binary ~ x1 + x2 + x3, k = 1.5)))))
  x <- run(binary ~ bart(x1 + x2 + x3) + (1 | g), k = 1.5, adapt_delta = 0.95)
  expect_true(all(is.finite(as.matrix(x))))
})
