# Comparing the rankings of two fits, on hand-made scores with a known answer

# a fit with one chain, from the scores of its pairs. The pairs of three predictors are b : a, c : a and c : b
by_hand <- function(..., names = c("a", "b", "c"), seed = 1) {
  scores <- as.data.frame(cbind(...))
  names(scores) <- pair_table(names)$pair
  X <- cbind(a = 1:4, b = 5:8, c = c(1, 0, 0, 1))[, names]
  predictors <- lapply(setNames(1:3, names), function(k) list(columns = k))
  structure(list(scores = scores, X = X, scale = 1, predictors = predictors, formula = "y ~ a + b + c",
                 settings = list(n_trees = 50, chains = 1, warmup = 10, draws = nrow(scores), seed = seed),
                 info = list(chains = 1, draws = nrow(scores), outcome_type = "numeric")), class = "bits_fit")
}
printed <- function(...) paste(capture.output(print(compare_rankings(...))), collapse = "\n")

test_that("places, averages and shares are compared pair by pair", {
  fit1 <- by_hand(c(4, 4, 4, 0), c(1, 1, 1, 1), c(0, 0, 0, 0))
  fit2 <- by_hand(c(2, 2, 0, 0), c(1, 3, 3, 3), c(0, 0, 0, 2), seed = 2)
  r <- compare_rankings(fit1, fit2)
  expect_equal(r$pair, c("b : a", "c : a", "c : b"))
  expect_equal(r$rank1, c(1, 2, NA))
  expect_equal(r$rank2, c(2, 1, 3))
  expect_equal(r$mean1, c(3, 1, 0))
  expect_equal(r$mean2, c(1, 2.5, 0.5))
  expect_equal(r$first1, c(0.75, 0.25, 0))
  expect_equal(r$first2, c(0.25, 0.75, 0))
  expect_equal(r$change, c(-0.5, 0.5, 0))
  shown <- printed(fit1, fit2)
  expect_match(shown, "Highest average score +b : a in fit 1, c : a in fit 2")
  expect_match(shown, "Largest change in `first`  0.500 (b : a, c : a)", fixed = TRUE)
  expect_match(shown, "In the top +3 of both +2 pairs \\(2 in fit 1, 3 in fit 2\\)")
  expect_no_match(shown, "The fits differ|same seed")
  expect_match(printed(fit1, fit2, top = 1), "of both +0 pairs \\(1 in fit 1, 1 in fit 2\\)")
})

test_that("the order of the fits only swaps the columns", {
  fit1 <- by_hand(c(4, 4, 4, 0), c(1, 1, 1, 1), c(0, 0, 0, 0))
  fit2 <- by_hand(c(2, 2, 0, 0), c(1, 3, 3, 3), c(0, 0, 0, 2), seed = 2)
  r <- compare_rankings(fit1, fit2)
  s <- compare_rankings(fit2, fit1)
  expect_equal(as.list(s[c("pair", "rank2", "rank1", "mean2", "mean1", "first2", "first1")]),
               as.list(r[c("pair", "rank1", "rank2", "mean1", "mean2", "first1", "first2")]), ignore_attr = TRUE)
  expect_equal(s$change, -r$change)
})

test_that("pairs are matched by their predictors, not by their columns", {
  fit1 <- by_hand(c(3, 4), c(1, 5), c(2, 0))
  # the same scores with the predictors in the order c, b, a: the pairs are then b : c, a : c and a : b
  fit2 <- by_hand(c(2, 0), c(1, 5), c(3, 4), names = c("c", "b", "a"), seed = 2)
  r <- compare_rankings(fit1, fit2)
  expect_equal(r$rank1, r$rank2)
  expect_equal(r$mean1, r$mean2)
  expect_true(all(r$change == 0))
  expect_match(printed(fit1, fit2), "Largest change in `first`  0.000\n", fixed = TRUE)
  expect_no_match(printed(fit1, fit2), "The fits differ")
})

test_that("ties share the better place, and all pairs at the last top place count", {
  fit1 <- by_hand(c(2, 2), c(2, 2), c(1, 1))
  fit2 <- by_hand(c(3, 3), c(1, 1), c(1, 1 + 1e-14), seed = 2)  # nearly equal is equal
  r <- compare_rankings(fit1, fit2, top = 2)
  expect_equal(r$rank1, c(1, 1, 3))
  expect_equal(r$rank2, c(1, 2, 2))
  shown <- printed(fit1, fit2, top = 2)
  expect_match(shown, "b : a, c : a (tied) in fit 1, b : a in fit 2", fixed = TRUE)
  expect_match(shown, "2 pairs (2 in fit 1, 3 in fit 2)", fixed = TRUE)
})

test_that("a fit without positive scores has no leader", {
  none <- by_hand(c(0, 0), c(0, 0), c(0, 0))
  some <- by_hand(c(0, 0), c(1, 0), c(0, 0), seed = 2)
  expect_match(printed(none, some), "no pair above 0 in fit 1, c : a in fit 2", fixed = TRUE)
  expect_true(all(is.na(compare_rankings(none, some)$rank1)))
  none2 <- none
  none2$settings$seed <- 2
  shown <- printed(none, none2)
  expect_match(shown, "no pair above 0 in both fits", fixed = TRUE)
  expect_match(shown, "0 pairs (0 in fit 1, 0 in fit 2)", fixed = TRUE)
})

test_that("a note says what differs between the fits", {
  fit <- by_hand(c(2, 2), c(1, 1), c(0, 1))
  expect_match(printed(fit, fit), "With the same seed, this does not show whether the ranking repeats", fixed = TRUE)
  expect_no_match(printed(fit, fit), "differ|could not")
  changed <- function(change) {
    other <- change(fit)
    expect_equal(as.data.frame(compare_rankings(fit, other))$change, c(0, 0, 0))
    expect_no_match(printed(fit, other), "used the same seed")
    regmatches(shown <- printed(fit, other), regexpr("The fits differ in .*? too", shown, perl = TRUE))
  }
  note <- function(what) paste0("The fits differ in ", what, ". This can change the ranking too")
  expect_equal(changed(function(f) { f$formula <- "y ~ a * b * c"; f }), note("the formula"))
  expect_equal(changed(function(f) { f$info$outcome_type <- "yes/no"; f }),
               note("the type of outcome (numeric and yes/no)"))
  expect_equal(changed(function(f) { f$settings[c("n_trees", "warmup")] <- c(20, 1000); f }),
               note("`n_trees` (50 and 20), `warmup` (10 and 1000)"))
  expect_equal(changed(function(f) { f$X <- f$X[1:3, ]; f }), note("the number of rows (4 and 3)"))
  expect_equal(changed(function(f) { f$X[2, "b"] <- 9L; f }), note("the values of the predictors"))
  # the same seed and settings, but not the same scores: for example another outcome, which a fit does not keep
  other <- by_hand(c(2, 2), c(1, 1), c(3, 1))
  expect_match(printed(fit, other), "Both fits used the same seed, but their average scores", fixed = TRUE)
  # what a fit from version 0.3 does not know is not a difference
  fit$info$outcome_type <- NA
  expect_length(fit_differences(fit, by_hand(c(2, 2), c(1, 1), c(0, 1))), 0)
})

test_that("with the same seed, equal averages do not hide other first-place shares", {
  fit1 <- by_hand(c(4, 0), c(1, 1), c(0, 0))
  fit2 <- by_hand(c(2, 2), c(1, 1), c(0, 0))
  r <- compare_rankings(fit1, fit2)
  expect_equal(r$mean1, c(2, 1, 0))
  expect_equal(r$mean2, r$mean1)
  expect_equal(r$first1, c(0.5, 0.5, 0))
  expect_equal(r$first2, c(1, 0, 0))
  shown <- printed(fit1, fit2)
  expect_match(shown, "b : a in both fits", fixed = TRUE)
  expect_match(shown, "0.500 (b : a, c : a)", fixed = TRUE)
  expect_match(shown, "same seed, but their average scores or first-place shares differ. Check the data", fixed = TRUE)
})

test_that("another number of cores is named only if it can explain a difference", {
  fit1 <- by_hand(c(4, 0), c(1, 1), c(0, 0))
  fit1$settings$cores <- 1
  other <- function(scores, seed) {
    fit <- by_hand(scores, c(1, 1), c(0, 0), seed = seed)
    fit$settings$cores <- 2
    fit
  }
  expect_match(printed(fit1, other(c(2, 2), seed = 1)), "The fits differ in `cores` (1 and 2).", fixed = TRUE)
  expect_no_match(printed(fit1, other(c(4, 0), seed = 1)), "cores")  # the same results
  expect_no_match(printed(fit1, other(c(2, 2), seed = 2)), "cores")  # the seed already changes the random numbers
})

test_that("other predictors and wrong arguments stop with a clear message", {
  fit <- by_hand(1, 2, 3)
  other <- fit
  names(other$predictors)[3] <- "d"
  expect_error(compare_rankings(fit, other), "Only one of them has: c, d.", fixed = TRUE)
  expect_no_match(tryCatch(compare_rankings(fit, other), error = conditionMessage), "categories")
  fit$settings$categories <- "together"
  other$settings$categories <- "separate"
  expect_error(compare_rankings(fit, other), "different settings for `categories`", fixed = TRUE)
  expect_error(compare_rankings(1, fit), "`fit1` must be a fit", fixed = TRUE)
  expect_error(compare_rankings(fit, fit$scores), "`fit2` must be a fit", fixed = TRUE)
  expect_error(compare_rankings(fit, fit, top = 0), "top")
})

test_that("part of the result prints as a plain table", {
  fit <- by_hand(c(2, 2), c(1, 1), c(0, 1))
  r <- compare_rankings(fit, fit)
  expect_output(print(r[c("pair", "change")]), "b : a")
  # a header about all pairs would mislead above some of the rows
  expect_no_match(capture.output(print(r[2:3, ])), "Highest")
  expect_no_warning(capture.output(print(r[0, ])))
  expect_match(paste(capture.output(print(r, n = 2)), collapse = "\n"), "(1 more pair)", fixed = TRUE)
})

test_that("it agrees with summary() on real fits, also from version 0.3.0", {
  skip_on_cran()
  d <- sim_data()
  d$site <- factor(rep(c("A", "B", "C"), 50))
  fit <- function(formula, seed) {
    capture.output(r <- fit_interaction(formula, d, n_trees = 10, chains = 2, warmup = 50, draws = 50, cores = 1,
                                        seed = seed))
    r
  }
  fit1 <- fit(y ~ x3 + x4 + site, 1)
  fit2 <- fit(y ~ site + x4 + x3, 2)
  r <- compare_rankings(fit1, fit2)
  s1 <- summary(fit1)
  expect_equal(r$mean1, s1$mean[match(r$pair, s1$pair)])
  expect_equal(r$first1, s1$first[match(r$pair, s1$pair)])
  s2 <- summary(fit2)
  expect_equal(sort(r$mean2), sort(s2$mean))
  expect_equal(r$mean2[r$pair == "x4 : x3"], s2$mean[s2$pair == "x3 : x4"])
  # the predictors are in another order, but their values are the same
  expect_equal(attr(r, "about")$differences, "the formula")
  old <- readRDS(test_path("fixtures", "fit_v0.3.0.rds"))$fit
  expect_output(print(compare_rankings(old, old)), "With the same seed", fixed = TRUE)
})

test_that("places are the same as when every average is compared with every other", {
  slow_place <- function(means) {
    place <- vapply(means, function(value) 1L + sum(means * (1 - 1e-12) > value), 0L)
    place[means == 0] <- NA
    place
  }
  set.seed(1)
  for (i in 1:200) {
    means <- 10^runif(1, -8, 3) * abs(rnorm(sample(50, 1)))
    # copies that are equal, nearly equal or just clearly different, and some zeros
    copied <- sample(length(means), sample(length(means), 1))
    factors <- 1 + sample(c(0, 1e-13, 9e-13, 1.1e-12, -1e-12), length(copied), replace = TRUE)
    means[copied] <- sample(means, length(copied), replace = TRUE) * factors
    if (i %% 2 == 0) means[sample(length(means), 1)] <- 0
    expect_identical(mean_place(means), slow_place(means))
  }
  expect_identical(mean_place(c(a = 2, b = 0, c = 3)), c(a = 2L, b = NA, c = 1L))
})
