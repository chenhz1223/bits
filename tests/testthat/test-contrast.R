test_that("two-chain tree contrasts agree with direct dbarts predictions draw by draw", {
  skip_on_cran()
  d <- sim_data()
  d$trt <- as.numeric(d$x3 > 0)
  m <- dbarts::bart2(y ~ trt + x1 + x4, data = d, n.chains = 2, n.threads = 1, n.burn = 50,
                     n.samples = 20, n.trees = 8, keepTrees = TRUE, verbose = FALSE, seed = 2)
  arm <- function(t) {
    data <- d
    data$trt <- t
    p <- stats::predict(m, newdata = data, type = "ev", combineChains = FALSE)
    t(rbind(p[1, , ], p[2, , ]))
  }
  expected <- arm(1) - arm(0)
  expect_gt(max(abs(expected)), 0)
  fit <- keep_model(m)
  fit$info <- list(variables = find_predictors(fit$X, d), units = "units of y")
  fit$scores <- data.frame(dummy = seq_len(40))
  class(fit) <- "bits_fit"
  raw <- contrast_treatment(fit, "trt", center = FALSE)
  expect_equal(dim(raw), dim(expected))
  expect_equal(as.vector(raw), as.vector(expected), tolerance = 1e-10)
  centered <- contrast_treatment(fit, "trt")
  expect_equal(as.vector(centered), as.vector(sweep(expected, 2, colMeans(expected))), tolerance = 1e-10)
  expect_equal(colMeans(centered), numeric(40), tolerance = 1e-10)
  expect_error(contrast_treatment(fit, "x1"), "0/1")
  expect_error(contrast_treatment(fit, "missing"), "original predictor")
  expect_error(contrast_treatment(fit, "trt", NA), "center")
  fit$trees <- NULL
  expect_error(contrast_treatment(fit, "trt"), "keep_trees")
})

test_that("contrast traversal handles unequal scales, repeated splits, equality and missing nodes", {
  X <- cbind(trt = c(0, 1), z = c(0, 1))
  # Draw 1 splits on z and then trt on both branches. Draw 2 splits only on z.
  v <- c(2L, 1L, -1L, -1L, 1L, -1L, -1L, 2L, -1L, -1L)
  a <- c(0, 0.5, 1, 3, 0.5, 1, -2, 0, 1, 2)
  run <- function(vars) contrast_cpp(rep(1:2, c(7, 3)), rep(1L, 10), vars, a, X, 1L, c(2, 3), FALSE)
  expect_equal(run(v), cbind(c(4, -6), c(0, 0)))
  v[7] <- 1L
  expect_error(run(v), "missing child")
})

test_that("a binary grouped outcome stays on the probit scale", {
  skip_on_cran()
  d <- sim_data()
  d$trt <- as.numeric(d$x3 > 0)
  d$binary <- as.numeric(d$y > 0)
  capture.output(fit <- fit_interaction(binary ~ bart(trt + x1 + x4) + (1 | g), d,
                                        n_trees = 6, chains = 2, cores = 1, warmup = 60, draws = 30))
  delta <- contrast_treatment(fit, "trt")
  expect_identical(attr(delta, "units"), "probit scale")
  expect_equal(dim(delta), c(nrow(d), 60))
  expect_true(all(is.finite(delta)))
})

test_that("contrasts of a grouped model agree with stan4bart, with categories, missing rows and unequal chain scales", {
  skip_on_cran()
  d <- sim_data()
  d$trt <- as.numeric(d$x3 > 0)
  d$region <- factor(rep(c("north", "south", "west"), length.out = nrow(d)))
  d$y[c(3, 77)] <- NA
  formula <- y ~ bart(trt + x1 + x4 + region) + (1 + trt | g)
  capture.output(suppressWarnings(
    fit <- fit_interaction(formula, d, n_trees = 8, chains = 2, cores = 1, warmup = 60, draws = 30, seed = 3)))
  used <- stats::complete.cases(d)
  delta <- contrast_treatment(fit, "trt", center = FALSE)
  expect_equal(dim(delta), c(sum(used), 60))

  # Fit the same model without bits, and let stan4bart predict its tree part for both arms
  args <- list(formula = formula, data = quote(d), chains = 2, cores = 1, warmup = 60, iter = 90, seed = 3,
               verbose = 1, bart_args = list(power = 2, base = 0.95, n.trees = 8, keepTrees = TRUE))
  capture.output(suppressWarnings(m <- do.call(stan4bart::stan4bart, args)))
  arm <- function(t) {
    data <- d[used, ]
    data$trt <- t
    matrix(stats::predict(m, newdata = data, type = "indiv.bart"), nrow = sum(used))
  }
  expected <- arm(1) - arm(0)
  expect_gt(max(abs(expected)), 0)
  expect_equal(as.vector(delta), as.vector(expected), tolerance = 1e-8)
  expect_false(fit$scale[1] == fit$scale[2])
})

test_that("contrasts have one row per row used, do not depend on the ranked pairs, and are 0 without the treatment", {
  skip_on_cran()
  d <- sim_data()
  d$trt <- as.numeric(d$x3 > 0)
  fit <- fit_interaction(y ~ trt + x1 + x4, d, n_trees = 6, chains = 2, cores = 1, warmup = 50, draws = 20)
  d$x1[c(3, 40)] <- NA
  capture.output(suppressWarnings(
    dropped <- fit_interaction(y ~ trt + x1 + x4, d, n_trees = 6, chains = 2, cores = 1, warmup = 50, draws = 20)))
  expect_equal(dim(contrast_treatment(dropped, "trt")), c(nrow(d) - 2, 40))
  expect_identical(contrast_treatment(restrict_pairs(fit, "x1"), "trt"), contrast_treatment(fit, "trt"))
  # trees that never split on the treatment
  fit$trees$var[fit$trees$var == match("trt", colnames(fit$X))] <- match("x1", colnames(fit$X))
  expect_true(all(contrast_treatment(fit, "trt", center = FALSE) == 0))
})
