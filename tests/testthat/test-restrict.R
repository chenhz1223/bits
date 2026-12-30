test_that("re-ranking a compact fit agrees with scoring the subset from the start", {
  skip_on_cran()
  d <- sim_data()
  d$site <- factor(rep(LETTERS[1:3], length.out = nrow(d)))
  run <- function(mode, chosen = NULL) {
    capture.output(fit <- fit_interaction(y ~ x1 + x3 + x4 + site, d, categories = mode,
                                          keep_trees = FALSE, pairs_with = chosen, cores = 1,
                                          n_trees = 6, chains = 2, warmup = 50, draws = 30))
    fit
  }
  for (mode in c("together", "separate")) {
    original <- run(mode)
    size <- ncol(original$scores)
    some <- restrict_pairs(original, c("site", "x1", "site"))
    small <- restrict_pairs(some, "site")
    direct <- run(mode, "site")
    expect_identical(small$scores, direct$scores)
    expect_equal(summary(small), summary(direct))
    expect_identical(small$info$pairs, direct$info$pairs)
    expect_null(small$trees)
    expect_equal(ncol(original$scores), size)
    expect_lt(ncol(small$scores), size)
    expect_error(restrict_pairs(small, "x1"), "missing")
    expect_error(restrict_pairs(original, "absent"), "Unknown")
    expect_error(restrict_pairs(original, NA_character_), "original variable")
    expect_error(restrict_pairs(original, character()), "original variable")
  }
})

test_that("post-fit ranking needs original variable metadata", {
  expect_error(restrict_pairs(structure(list(), class = "bits_fit"), "x1"), "original variable")
})
