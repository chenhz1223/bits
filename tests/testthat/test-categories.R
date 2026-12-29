# A categorical predictor scored as one variable

# x3 has opposite effects in the sites, and no row has the site "closed"
site_data <- function(sites = c("A", "B", "C")) {
  d <- sim_data(b = 0)
  d$site <- factor(rep(sites, length.out = nrow(d)), levels = c("closed", sites))
  d$y <- d$y + ifelse(d$site == sites[1], -2, 2) * d$x3
  d
}

fit_site <- function(formula, d, ...) {
  capture.output(fit <- fit_interaction(formula, d, n_trees = 20, warmup = 200, draws = 50, ...))
  fit
}

test_that("C++ agrees with the slow checker when columns belong to one predictor", {
  set.seed(2)
  X <- matrix(rnorm(20 * 7), 20)
  predictor <- c(1, 2, 2, 2, 3, 4, 4)
  # splits down to depth 4, so that many paths use several columns of the same predictor and two others
  random_tree <- function(depth, n) {
    if (depth == 0) return(data.frame(n = n, var = -1, value = rnorm(1)))
    n_left <- sample(seq(100, n - 100), 1)
    rbind(data.frame(n = n, var = sample(7, 1), value = rnorm(1)),
          random_tree(depth - 1, n_left), random_tree(depth - 1, n - n_left))
  }
  trees <- do.call(rbind, lapply(1:6, function(i) {
    cbind(posterior_sample = (i + 1) %/% 2, tree = (i - 1) %% 2 + 1, random_tree(4, 1e7))
  }))
  slow <- slow_scores(trees, X, predictor)
  fast <- score_array(trees, X, predictor)
  expect_equal(dim(fast), c(3, 4, 4))
  expect_gt(largest_gap(slow, 0 * slow), 0.1)
  expect_lt(largest_gap(fast, slow), 1e-10)
  expect_equal(colMeans(abs(pair_values(trees, X, c(4, 2), predictor))), fast[, 4, 2], tolerance = 1e-10)
})

test_that("columns are matched to predictors and categories, with and without groups", {
  skip_on_cran()
  d <- site_data()
  d$sex <- rep(c("m", "f", "f"), length.out = nrow(d))[order(d$x1)]
  d$old <- d$x2 > 0
  for (formula in list(y ~ x3 + site + sex + old + x4, y ~ bart(x3 + site + sex + old + x4) + (1 | g))) {
    fit <- fit_site(formula, d)
    expect_equal(names(fit$predictors), c("x3", "site", "sex", "old", "x4"))
    expect_equal(colnames(fit$X), c("x3", "site.A", "site.B", "site.C", "sex.m", "old", "x4"))
    expect_equal(unname(lapply(fit$predictors, `[[`, "columns")), list(1, 2:4, 5, 6, 7))
    expect_equal(fit$predictors$site$categories, c("A", "B", "C"))
    expect_equal(as.character(predictor_values(fit, "site")), as.character(d$site))
    expect_equal(as.character(predictor_values(fit, "sex")), d$sex)
    expect_equal(ncol(fit$scores), 10)
  }
})

test_that("text works like a factor, also when missing outcomes leave a category without rows", {
  skip_on_cran()
  d <- site_data(c("A", "B", "C", "D"))
  d$y[d$site == "B"] <- NA
  as_text <- transform(d, site = as.character(site))
  for (formula in list(y ~ x3 + x4 + site, y ~ bart(x3 + x4 + site) + (1 | g))) {
    fit <- fit_site(formula, as_text)
    expect_equal(fit$predictors$site$categories, c("A", "C", "D"))
    expect_equal(as.character(predictor_values(fit, "site")), as_text$site[!is.na(d$y)])
    expect_equal(names(fit$scores), names(fit_site(formula, d)$scores))
  }
})

test_that("an interaction with a categorical predictor is one pair, and ranks first", {
  skip_on_cran()
  for (formula in list(y ~ x1 + x2 + x3 + site, y ~ bart(x1 + x2 + x3 + site) + (1 | g))) {
    fit <- fit_site(formula, site_data())
    expect_equal(summary(fit)$pair[1], "site : x3")
    expect_equal(ncol(fit$scores), 6)
  }
})

test_that("`categories = \"separate\"` gives one score per category", {
  skip_on_cran()
  fit <- fit_site(y ~ x3 + site, site_data(), categories = "separate")
  expect_equal(names(fit$scores), c("site.A : x3", "site.B : x3", "site.C : x3", "site.B : site.A",
                                    "site.C : site.A", "site.C : site.B"))
  expect_equal(fit$settings$categories, "separate")
  expect_error(fit_site(y ~ x3 + site, site_data(), categories = "both"), "should be one of")
})

test_that("with two categories, only the name changes", {
  skip_on_cran()
  d <- site_data(c("A", "B"))
  together <- fit_site(y ~ x1 + x3 + site, d)$scores
  separate <- fit_site(y ~ x1 + x3 + site, d, categories = "separate")$scores
  expect_equal(names(together), c("x3 : x1", "site : x1", "site : x3"))
  expect_equal(names(separate), c("x3 : x1", "site.B : x1", "site.B : x3"))
  expect_identical(unname(together), unname(separate))
})

test_that("a single categorical predictor has nothing to interact with", {
  skip_on_cran()
  expect_error(fit_site(y ~ site, site_data()), "at least 2 predictors", fixed = TRUE)
})
