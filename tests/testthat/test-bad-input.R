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

test_that("a formula or data of the wrong kind gives a clear error", {
  expect_error(scores("y ~ x1 + x2", sim_data()), "`formula` must be a formula with an outcome", fixed = TRUE)
  expect_error(scores(~ x1 + x2, sim_data()), "`formula` must be a formula with an outcome", fixed = TRUE)
  expect_error(scores(y ~ x1 + x2, as.matrix(sim_data()[1:4])), "`data` must be a data frame", fixed = TRUE)
})

test_that("an outcome with only one value gives a clear error", {
  d <- sim_data()
  for (y in list(1, NA_real_, c(2, NA))) {
    d$y <- rep(y, length.out = nrow(d))
    expect_error(scores(y ~ x1 + x2, d), "at least two different values")
    expect_error(scores(y ~ bart(x1 + x2) + (1 | g), d), "at least two different values")
  }
  expect_error(scores(y ~ x1 + x2, d[0, ]), "at least two different values")
})

test_that("a model with groups can use a function defined next to the formula", {
  skip_on_cran()
  run <- function(cores) {
    double <- function(x) 2 * x
    d <- sim_data(group_sd = 1)
    capture.output(r <- calc.interaction(y ~ double(x4) + bart(x1 + x2) + (1 | g), d, n_trees = 3, chains = 2,
                                         warmup = 50, draws = 30, cores = cores))
    r
  }
  expect_equal(nrow(run(1)), 60)
  expect_equal(nrow(run(2)), 60)
})

test_that("the outcome cannot also be a predictor", {
  d <- sim_data()
  for (formula in list(y ~ x1 + x2 + y, y ~ bart(x1 + x2 + y) + (1 | g), y ~ bart(x1 + x2) + y + (1 | g),
                       y ~ bart(x1 + x2) + I(y^2) + (1 | g), y ~ bart(x1 + x2) + (1 + y | g),
                       y ~ bart(x1 + x2) + offset(y) + (1 | g), y ~ . + y)) {
    expect_error(scores(formula, d), "The outcome `y` cannot also be a predictor", fixed = TRUE)
  }
  names(d)[names(d) == "y"] <- "the outcome"
  expect_error(scores(`the outcome` ~ x1 + `the outcome`, d), "The outcome `the outcome` cannot", fixed = TRUE)
})

test_that("a model can have as many predictors as rows, or more", {
  set.seed(1)
  n <- 30
  d <- as.data.frame(matrix(rnorm(n * 40), n))
  d$y <- 10 * d$V1 + rnorm(n)
  estimate <- function(predictors, data = d) noise_estimate(data, as.name("y"), predictors)
  # with 28 predictors, one row is left to estimate the noise. dbarts then uses its own estimate, as before
  expect_identical(estimate(paste0("V", 1:28)), NA_real_)
  expect_equal(estimate(paste0("V", 1:29)), sd(d$y))
  expect_equal(estimate(paste0("V", 1:40)), sd(d$y))
  d$V1[1] <- NA  # this row is left out
  expect_equal(estimate(paste0("V", 1:28), d), sd(d$y[-1]))
  # many categories do not count twice, and a yes/no model needs no estimate
  few <- data.frame(y = d$y[1:4], a = c("a", "b", "c", "c"), b = c("a", "b", "c", "c"), stringsAsFactors = TRUE)
  expect_identical(estimate(c("a", "b"), few), NA_real_)
  expect_identical(estimate(paste0("V", 1:40), transform(d, y = as.numeric(y > 0))), NA_real_)

  skip_on_cran()
  for (predictors in c(28, 29, 40)) {
    d$V1[1] <- 0
    formula <- reformulate(paste0("V", seq_len(predictors)), "y")
    capture.output(r <- calc.interaction(formula, d, n_trees = 5, chains = 1, warmup = 20, draws = 20, cores = 1))
    expect_equal(dim(r), c(20, choose(predictors, 2)))
  }
})

test_that("a formula can have only one bart() term", {
  d <- sim_data()
  for (formula in list(y ~ bart(x1 + x2) + bart(x3 + y), y ~ bart(x1 + x2) + bart(x3 + y) + (1 | g),
                       y ~ bart(x1 + x2) + bart(x3), y ~ x4 + bart(x1 + x2):bart(x3))) {
    expect_error(scores(formula, d), "more than one bart() term", fixed = TRUE)
  }
})

test_that("a formula that leaves the outcome out is not blocked", {
  d <- sim_data()
  check <- function(formula, groups) check_input(formula, d, uses_stan4bart = groups, categories = "together")
  expect_no_error(check(y ~ ., FALSE))
  expect_no_error(check(y ~ . - y, FALSE))
  expect_no_error(check(y ~ bart(. - g - y) + (1 | g), TRUE))
  expect_no_error(check(y ~ bart(. - g) + (1 + x1 | g), TRUE))
})

test_that("the outcome must vary in the rows that the model uses", {
  d <- sim_data()
  for (rare in list(1, 0, TRUE)) {
    d$y <- if (isTRUE(rare)) rep(FALSE, nrow(d)) else rep(1 - rare, nrow(d))
    d$y[1:5] <- rare
    d$x1 <- replace(rnorm(nrow(d)), 1:5, NA)
    expect_error(scores(y ~ x1 + x2, d), "Rows left: .* Predictors with missing values: x1\\.")
    expect_no_error(check_input(y ~ x2 + x3, d, uses_stan4bart = FALSE, categories = "together"))  # x1 is not used
  }
  # without its 2s, this outcome would give a yes/no model
  d <- sim_data()
  d$y <- rep(0:1, length.out = nrow(d))
  d$y[1:5] <- 2
  d$x1[1:5] <- NA
  expect_error(scores(y ~ x1 + x2, d), "would be treated as a yes/no outcome")
  d$x1 <- NA_real_
  expect_error(scores(y ~ x1 + x2, d), "Rows left: 0 of")
  # a yes/no outcome can have missing values, also as NaN
  for (missing in c(NA, NaN)) {
    d <- sim_data()
    d$y <- replace(rep(0:1, length.out = nrow(d)), 1:5, missing)
    expect_no_error(check_input(y ~ x1 + x2, d, uses_stan4bart = FALSE, categories = "together"))
  }
})

test_that("a copy of the outcome under another name is rejected", {
  d <- sim_data()
  d$copy <- d$y
  for (formula in list(y ~ x1 + copy, y ~ ., y ~ bart(x1 + copy) + (1 | g), y ~ bart(x1 + x2) + copy + (1 | g))) {
    expect_error(scores(formula, d), "same values as the outcome, or do so after rescaling: copy. Remove", fixed = TRUE)
  }
  check <- function(formula, groups) check_input(formula, d, uses_stan4bart = groups, categories = "together")
  expect_no_error(check(y ~ . - copy, FALSE))
  expect_no_error(check(y ~ bart(. - g - copy) + (1 | g), TRUE))
  d$copy[1] <- d$copy[1] + 1
  expect_no_error(check(y ~ x1 + copy, FALSE))
  # only the rows that the model uses count, and a TRUE/FALSE outcome equals its copy with 0 and 1
  d$x1[1] <- NA
  expect_error(check(y ~ x1 + copy, FALSE), "rescaling: copy")
  d$y <- d$x2 > 0
  d$copy <- as.numeric(d$y)
  expect_error(check(y ~ x1 + copy, FALSE), "rescaling: copy")
})

test_that("a copy of the outcome in other units or as text is rejected, and a possible copy gives a warning", {
  d <- sim_data()
  check <- function(other, y = d$y, rows = seq_len(nrow(d))) {
    d$y <- y
    d$other <- other
    check_input(y ~ x1 + other, d[rows, ], uses_stan4bart = FALSE, categories = "together")
  }
  yes <- as.numeric(d$x2 > 0)
  grade <- rep(1:3, length.out = nrow(d))

  for (copy in list(2.2 * d$y - 5, -d$y / 1e6, 1e6 + d$y, as.character(d$y), factor(d$y), paste0(" ", d$y))) {
    expect_error(check(copy), "after rescaling: other. Remove", fixed = TRUE)
  }
  expect_error(check(10 * grade, grade), "after rescaling: other.", fixed = TRUE)
  expect_error(check(as.character(yes), yes), "after rescaling: other.", fixed = TRUE)
  expect_error(check(d$y, rows = 1:4), "after rescaling: other.", fixed = TRUE)

  # chance, or a very strong effect, could also look like this
  for (label in list(ifelse(yes == 1, "yes", "no"), factor(yes, labels = c("no", "yes")), yes + 1, 1 - yes, yes == 0)) {
    expect_warning(check(label, yes), "match the outcome one to one: other. Remove", fixed = TRUE)
  }
  expect_warning(check(c("low", "middle", "high")[grade], grade), "one to one: other.", fixed = TRUE)
  expect_warning(check(2 * d$y, rows = 1:4), "one to one: other.", fixed = TRUE)

  # close to the outcome, but not the same
  expect_silent(check(replace(2 * d$y, 1, 0)))
  expect_silent(check(d$y + 1e-6 * d$x3))
  expect_silent(check(d$y^3))
  expect_silent(check(paste("patient", seq_len(nrow(d)))))
  expect_silent(check(c("a", "b", "b")[grade], grade))
  expect_silent(check(ifelse(yes == 1, "yes", "no")))
  expect_silent(check(replace(yes, 1, 1 - yes[1]), yes))
  expect_silent(check(rep("same", nrow(d))))
})

test_that("an offset stops in models that would ignore it", {
  d <- sim_data()
  for (formula in list(y ~ x1 + x2 + offset(5 * x3), y ~ bart(x1 + x2) + offset(x3))) {
    expect_error(fit_interaction(formula, d), "Subtract it from the outcome")
  }
  d$y <- as.numeric(d$y > 0)
  expect_error(calc.interaction(y ~ x1 + x2 + offset(x3), d), "Remove it from the formula")
})
