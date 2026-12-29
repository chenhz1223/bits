# Fits without the trees and the predictor table

test_that("a fit without trees gives the same results as a full one, also after saving", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  d$site <- factor(rep(c("A", "B", "C"), 50))
  d$y[1:3] <- NA
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file))
  for (formula in list(y ~ x1 + x3 + x4 + site, y ~ bart(x1 + x3 + x4) + (1 | g))) {
    fit <- function(...) {
      capture.output(r <- fit_interaction(formula, d, n_trees = 10, chains = 2, warmup = 50, draws = 50, cores = 1,
                                          ...))
      r
    }
    full <- fit()
    saveRDS(fit(keep_trees = FALSE), file)
    small <- readRDS(file)
    expect_null(small$trees)
    expect_null(small$X)
    same <- setdiff(names(full), c("trees", "X"))
    expect_identical(unclass(small)[same], unclass(full)[same])
    expect_lt(object.size(small), object.size(full) / 2)
    expect_equal(small$info$rows, 147)
    expect_identical(summary(small), summary(full))
    expect_identical(capture.output(print(small)), capture.output(print(full)))
    pair1 <- c("x3", "x4")
    pair2 <- c("x1", "x3")
    expect_identical(compare_pairs(small, pair1, pair2), compare_pairs(full, pair1, pair2))
    if (requireNamespace("posterior", quietly = TRUE)) {
      expect_identical(diagnose_interactions(small), diagnose_interactions(full))
    }
    for (type in c("strength", "heatmap")) expect_equal(plot(small, type = type)$data, plot(full, type = type)$data)
    # there is nothing to compare the predictor values with, and a note says so
    expect_equal(compare_rankings(small, full), compare_rankings(full, full), ignore_attr = TRUE)
    expect_length(fit_differences(small, full), 0)
    expect_output(print(compare_rankings(small, full)), "The predictor values could not be compared", fixed = TRUE)
    expect_error(plot(small, type = "shape"), "The shape plot needs the trees.*`keep_trees = TRUE`")
    expect_error(tree_summary(small), "tree_summary() needs the trees", fixed = TRUE)
  }
})

test_that("`keep_trees` must be TRUE or FALSE", {
  d <- data.frame(y = 1:3, a = 1:3, b = 1:3)
  for (value in list(NA, "yes", 1, c(TRUE, FALSE), NULL)) {
    expect_error(fit_interaction(y ~ a + b, d, keep_trees = value), "`keep_trees` must be TRUE or FALSE", fixed = TRUE)
  }
})
