top_pair <- function(r) names(which.max(colMeans(r)))

test_that("the real pair is found with groups", {
  skip_if_no_shap()
  d <- sim_data(group_sd = 1)
  r <- scores(y ~ bart(x1 + x2 + x3 + x4) + (1 | g), d, n_trees = 50)
  expect_equal(top_pair(r), "x4 : x3")
  others <- colMeans(r)[names(r) != "x4 : x3"]
  expect_gt(mean(r[["x4 : x3"]]), 5 * max(others))
})

test_that("the real pair is found, at the right size, without groups", {
  skip_if_no_shap()
  d <- sim_data()
  r <- scores(y ~ x1 + x2 + x3 + x4, d, n_trees = 50)
  expect_equal(top_pair(r), "x4 : x3")
  # BART divides the outcome by its range. The true mean score is half the mean of |x3 * x4|, centered
  truth <- mean(abs((d$x3 - mean(d$x3)) * (d$x4 - mean(d$x4)))) / 2
  expect_equal(mean(r[["x4 : x3"]]) * diff(range(d$y)), truth, tolerance = 0.2)
})

test_that("bart() makes no difference without groups", {
  skip_if_no_shap()
  d <- sim_data()
  expect_equal(scores(y ~ bart(x1 + x2 + x3 + x4), d), scores(y ~ x1 + x2 + x3 + x4, d))
})

test_that("a pair scores much lower when there is no interaction", {
  skip_if_no_shap()
  real <- mean(scores(y ~ x1 + x2 + x3 + x4, sim_data())[["x4 : x3"]])
  none <- colMeans(scores(y ~ x1 + x2 + x3 + x4, sim_data(b = 0)))
  expect_lt(max(none), real / 3)
})

test_that("the right pair is named when a predictor is outside bart()", {
  skip_if_no_shap()
  r <- scores(y ~ x1 + bart(x2 + x3 + x4) + (1 | g), sim_data(group_sd = 1))
  expect_equal(top_pair(r), "x4 : x3")
})

test_that("two predictors give one named column", {
  skip_if_no_shap()
  d <- sim_data(group_sd = 1)
  expect_equal(names(scores(y ~ bart(x3 + x4) + (1 | g), d)), "x4 : x3")
  expect_equal(names(scores(y ~ x3 + x4, d)), "x4 : x3")
})

test_that("a yes/no outcome coded 0 and 1 works", {
  skip_if_no_shap()
  d <- sim_data()
  d$y <- as.integer(d$x1 + 2 * d$x3 * d$x4 > 0)
  expect_equal(top_pair(scores(y ~ x1 + x2 + x3 + x4, d)), "x4 : x3")
})

test_that("bart_explain() names the right pair", {
  skip_if_no_shap()
  d <- sim_data(group_sd = 1)
  capture.output(m <- stan4bart::stan4bart(y ~ x1 + bart(x3 + x4) + (1 | g), d, chains = 2, cores = 1,
    iter = 200, warmup = 100, seed = 1, verbose = -1, bart_args = list(n.trees = 10, keepTrees = TRUE)))
  capture.output(r <- bart_explain(m, d))
  expect_equal(dim(r), c(200, 1))
  expect_equal(names(r), "x4:x3")
})
