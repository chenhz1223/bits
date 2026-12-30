# The options for chains, warm-up, draws, cores and seed

grouped <- y ~ bart(x1 + x2 + x3 + x4) + (1 | g)
plain <- y ~ x1 + x2 + x3 + x4

fit_short <- function(formula, chains = 2, warmup = 60, draws = 40, cores = 2, ...) {
  capture.output(fit <- fit_interaction(formula, sim_data(group_sd = 1), n_trees = 10, chains = chains,
                                        warmup = warmup, draws = draws, cores = cores, ...))
  fit
}

test_that("the options reach both models", {
  skip_on_cran()
  seen <- list()
  stop_with <- function(...) {
    seen <<- list(...)
    stop("not fitted")
  }
  local_mocked_bindings(stan4bart = stop_with)
  expect_error(fit_short(grouped, chains = 3, warmup = 70, draws = 50, cores = 2, seed = 7), "not fitted")
  expect_equal(seen[c("chains", "iter", "warmup", "cores", "seed")],
               list(chains = 3, iter = 120, warmup = 70, cores = 2, seed = 7))

  local_mocked_bindings(bart2 = stop_with, .package = "dbarts")
  expect_error(fit_short(plain, chains = 3, warmup = 70, draws = 50, cores = 2, seed = 7), "not fitted")
  expect_equal(seen[c("n.chains", "n.burn", "n.samples", "n.threads", "seed")],
               list(n.chains = 3, n.burn = 70, n.samples = 50, n.threads = 2, seed = 7))
})

test_that("calc.interaction() has the same options and defaults, and passes them on", {
  # it returns only the scores, so there are no trees to keep
  options <- as.list(formals(fit_interaction))
  expect_equal(as.list(formals(calc.interaction)), options[names(options) != "keep_trees"])
  passed <- NULL
  local_mocked_bindings(fit_interaction = function(...) {
    passed <<- list(...)
    list(scores = "scores")
  })
  expect_equal(calc.interaction(plain, "data", 1, 0.5, 20, chains = 3, warmup = 70, draws = 50, cores = 2, seed = 7,
                                categories = "separate", pairs_with = "x1"), "scores")
  expect_equal(passed, list(plain, "data", power = 1, base = 0.5, n_trees = 20, chains = 3, warmup = 70, draws = 50,
                            cores = 2, seed = 7, categories = "separate", pairs_with = "x1",
                            k = NULL, adapt_delta = NULL))
})

test_that("the result has the chains and draws that were asked for, also with one chain", {
  skip_on_cran()
  for (formula in list(grouped, plain)) {
    for (chains in c(1, 3)) {
      fit <- fit_short(formula, chains = chains)
      expect_equal(nrow(fit$scores), chains * 40)
      expect_length(fit$scale, chains)
      expect_equal(max(fit$trees$posterior_sample), chains * 40)
      expect_gt(mean(fit$scores[["x4 : x3"]]), 0)
    }
  }
  expect_match(capture.output(print(fit_short(plain, chains = 1)))[3], "1 chain with 40 draws each", fixed = TRUE)
})

test_that("another seed gives other scores, and the same seed gives the same ones", {
  skip_on_cran()
  first <- fit_short(plain, seed = 1)$scores
  expect_identical(fit_short(plain, seed = 1)$scores, first)
  expect_false(identical(fit_short(plain, seed = 2)$scores, first))
})

test_that("one core also leaves the user's random numbers alone", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  for (formula in list(grouped, plain)) {
    set.seed(5)
    expected <- runif(1)
    set.seed(5)
    capture.output(fit_interaction(formula, d, n_trees = 10, chains = 2, warmup = 60, draws = 40, cores = 1))
    expect_equal(runif(1), expected)
  }
})

test_that("wrong settings of the trees are refused before the fit", {
  local_mocked_bindings(fit_bart = function(...) stop("it started to fit"))
  bad <- list(power = 0, power = -1, power = Inf, power = c(1, 2), power = "2", power = NA_real_,
              base = 0, base = 1, base = 1.5, base = NULL)
  for (k in seq_along(bad)) {
    message <- paste0("`", names(bad)[k], "` must be one number above 0")
    expect_error(do.call(fit_interaction, c(list(plain, sim_data()), bad[k])), message, fixed = TRUE)
  }
  expect_error(fit_interaction(plain, sim_data(), base = 1), "and below 1.", fixed = TRUE)
  # unusual but possible
  expect_error(fit_interaction(plain, sim_data(), power = 1000, base = 0.01, n_trees = 1), "it started to fit")
})

test_that("settings that are not whole numbers are refused", {
  bad <- list(n_trees = 0, n_trees = 1.5, chains = 0, chains = 1.5, warmup = 0, draws = NA, draws = c(10, 20),
              cores = "2", seed = -1, seed = Inf)
  for (k in seq_along(bad)) {
    call <- c(list(plain, sim_data()), bad[k])
    expect_error(do.call(fit_interaction, call), paste0("`", names(bad)[k], "` must be one whole number"), fixed = TRUE)
  }
})
