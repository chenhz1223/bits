# The models are fitted with a fixed seed. That must not change the random numbers the user draws afterwards

next_number <- function(seed, run) {
  set.seed(seed)
  run()
  runif(1)
}

test_that("the user's random numbers continue as if nothing had run", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  plain <- function() passed_to_shap(y ~ x3 + x4, d, n_trees = 2)
  grouped <- function() passed_to_shap(y ~ bart(x3 + x4) + (1 | g), d, n_trees = 2)
  for (seed in 1:2) {
    expected <- next_number(seed, function() NULL)
    expect_equal(next_number(seed, plain), expected)
    expect_equal(next_number(seed, grouped), expected)
  }
})

test_that("random numbers are restored after an error", {
  skip_on_cran()
  d <- sim_data()
  # one predictor: the model is fitted before the error
  failing <- function() expect_error(scores(y ~ x1, d), "at least 2 predictors")
  expect_equal(next_number(1, failing), next_number(1, function() NULL))
})

test_that("a session with no random numbers yet stays that way", {
  skip_on_cran()
  d <- sim_data()
  before <- random_state()
  on.exit(restore_random_state(before))
  restore_random_state(NULL)
  passed_to_shap(y ~ x3 + x4, d, n_trees = 2)
  expect_null(random_state())
})
