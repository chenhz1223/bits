# Whether the chains agree, on hand-made scores with a known answer

# a fit with the given draws of each pair, one matrix per pair with one column per chain
hand_fit <- function(...) {
  pairs <- list(...)
  structure(list(scores = as.data.frame(lapply(pairs, as.vector), optional = TRUE), scale = rep(1, ncol(pairs[[1]])),
                 predictors = list(a = NULL, b = NULL, c = NULL),
                 info = list(chains = ncol(pairs[[1]]), draws = nrow(pairs[[1]]))), class = "bits_fit")
}
noise <- function(mean, seed, draws = 200, chains = 4) {
  set.seed(seed)
  matrix(abs(rnorm(draws * chains, mean, 0.1)), draws)
}

test_that("the numbers are those of the posterior package, chain by chain", {
  skip_if_not_installed("posterior")
  x <- noise(1, 1)
  y <- noise(1.1, 2)
  y[1:20, 2] <- 0
  d <- diagnose_interactions(hand_fit(`b : a` = x, `c : a` = y))
  expect_equal(d$pair, c("c : a", "b : a"))
  expect_equal(d$rhat, c(posterior::rhat(y), posterior::rhat(x)))
  expect_equal(d$ess_bulk, c(posterior::ess_bulk(y), posterior::ess_bulk(x)))
  expect_equal(d$ess_tail, c(posterior::ess_tail(y), posterior::ess_tail(x)))
  expect_equal(d$mcse, c(posterior::mcse_mean(y), posterior::mcse_mean(x)))
  expect_equal(c(d$chain_low[1], d$chain_high[1]), range(colMeans(y)))
  expect_equal(c(d$first_low[1], d$first_high[1]), range(colMeans(y > x)))
  expect_equal(d$zero, c(20 / 800, 0))
  expect_true(all(is.na(d$problem)))
})

test_that("a chain that was shifted on purpose is noticed", {
  skip_if_not_installed("posterior")
  good <- noise(1, 1)
  shifted <- good
  shifted[, 3] <- shifted[, 3] + 0.5
  d <- diagnose_interactions(hand_fit(good = good, shifted = shifted))
  expect_equal(d$pair, c("shifted", "good"))
  expect_lt(d$rhat[2], 1.02)
  expect_gt(d$rhat[1], 1.3)
  expect_lt(d$ess_bulk[1], d$ess_bulk[2] / 10)
  expect_gt(d$chain_high[1] - d$chain_low[1], 0.4)
})

test_that("always 0, stuck chains and one chain are told apart, and never look like good news", {
  skip_if_not_installed("posterior")
  zero <- matrix(0, 100, 2)
  stuck <- cbind(rep(1, 100), rep(2, 100))
  half <- cbind(rep(0, 100), noise(0.5, 1, 100, 1))
  d <- diagnose_interactions(hand_fit(zero = zero, stuck = stuck, half = half))
  expect_equal(d$pair, c("stuck", "half", "zero"))
  expect_equal(d$problem, c("each chain is constant, and the chains disagree",
                            "1 of 2 chains always gives the same score",
                            "always scores 0"))
  expect_true(all(is.na(d[d$pair != "half", c("mcse", "rhat", "ess_bulk", "ess_tail")])))
  expect_equal(c(d$chain_low[1], d$chain_high[1]), c(1, 2))
  expect_output(print(d), "`zero`: always scores 0.", fixed = TRUE)

  same <- diagnose_interactions(hand_fit(same = matrix(1, 100, 2)))
  expect_equal(same$problem, "every draw gives the same score")

  one <- diagnose_interactions(hand_fit(x = noise(1, 1, chains = 1)))
  expect_true(all(is.na(one[c("rhat", "chain_low", "chain_high", "first_low", "first_high")])))
  expect_gt(one$ess_bulk, 100)
  expect_output(print(one), "There is only one chain", fixed = TRUE)
})

test_that("showing fewer pairs does not change their numbers", {
  skip_if_not_installed("posterior")
  fit <- hand_fit(p = noise(1, 1), q = noise(1.1, 2), r = noise(0.9, 3))
  expect_equal(diagnose_interactions(fit, top = 2), diagnose_interactions(fit)[1:2, ])
  expect_equal(nrow(diagnose_interactions(fit, top = 50)), 3)
})

test_that("a saved version 0.3.0 fit can be checked if its chains are known", {
  skip_if_not_installed("posterior")
  saved <- readRDS(test_path("fixtures", "fit_v0.3.0.rds"))
  d <- diagnose_interactions(saved$fit, top = 6)
  expect_equal(d$pair, saved$summary$pair)
  expect_equal(d$mean, saved$summary$mean)
  expect_equal((d$first_low + d$first_high) / 2, saved$summary$first)  # it has two chains
  saved$fit$settings$chains <- 3
  expect_error(diagnose_interactions(saved$fit), "which draws belong to which chain", fixed = TRUE)
})

test_that("wrong input is refused", {
  expect_error(diagnose_interactions(1), "must be a fit from fit_interaction()", fixed = TRUE)
  fit <- hand_fit(x = noise(1, 1))
  expect_error(diagnose_interactions(fit, top = 0), "`top` must be one whole number", fixed = TRUE)
})
