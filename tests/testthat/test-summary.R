# The ranking table, on hand-made scores with a known answer

# four draws of three pairs. In the last draw no tree holds an interaction, so every score is 0
hand_made <- list(scores = data.frame(`b : a` = c(1, 2, 1, 0), `c : a` = c(4, 1, 5, 0), `c : b` = c(3, 0, 6, 0),
                                      check.names = FALSE))
class(hand_made) <- "bits_fit"

test_that("averages, order and ranking shares are right", {
  s <- summary(hand_made, top = 2)
  expect_equal(names(s), c("pair", "mean", "lower", "upper", "first", "top2", "first_se"))
  expect_equal(s$pair, c("c : a", "c : b", "b : a"))
  expect_equal(s$mean, c(2.5, 2.25, 1))
  # c : a wins draw 1, b : a draw 2 and c : b draw 3. Nothing wins draw 4
  expect_equal(s$first, c(0.25, 0.25, 0.25))
  # in draw 2, c : b scored 0, so it is not in the top 2
  expect_equal(s$top2, c(0.75, 0.5, 0.25))
})

test_that("the interval follows `level`", {
  s <- summary(hand_made, level = 0.5)
  expect_equal(s$lower[s$pair == "c : a"], quantile(c(4, 1, 5, 0), 0.25, names = FALSE))
  expect_equal(s$upper[s$pair == "c : a"], quantile(c(4, 1, 5, 0), 0.75, names = FALSE))
})

test_that("pairs that tie for first both count", {
  tied <- hand_made
  tied$scores <- data.frame(`b : a` = c(2, 1), `c : a` = c(2, 0), `c : b` = c(1, 0), check.names = FALSE)
  s <- summary(tied)
  expect_equal(s$first[match(c("b : a", "c : a", "c : b"), s$pair)], c(1, 0.5, 0))
})

test_that("`first_se` is the standard error of the ranking share between chains", {
  two <- hand_made
  two$scale <- c(1, 1)
  # c : a wins draw 1 and b : a draw 2, in chain 1. c : b wins draw 3, in chain 2. So each share is 0.5 in one chain
  # and 0 in the other: a standard deviation of 0.5 / sqrt(2), divided by sqrt(2)
  expect_equal(summary(two)$first_se, c(0.25, 0.25, 0.25))
  two$scores <- rbind(two$scores, two$scores[c(1, 1), ])  # three chains, and c : a wins all of the last one
  two$scale <- c(1, 1, 1)
  s <- summary(two)
  expect_equal(s$first_se[s$pair == "c : a"], sd(c(0.5, 0, 1)) / sqrt(3))
  # with one chain there is nothing to compare
  two$scale <- 1
  expect_true(all(is.na(summary(two)$first_se)))
})

test_that("a model with one pair works", {
  one <- hand_made
  one$scores <- data.frame(`b : a` = c(2, 0, 1, 3), check.names = FALSE)
  s <- summary(one)
  expect_equal(nrow(s), 1)
  expect_equal(c(s$mean, s$first, s$top3), c(1.5, 0.75, 0.75))
})

test_that("wrong settings are refused", {
  expect_error(summary(hand_made, level = 95), "`level` must be one number between 0 and 1", fixed = TRUE)
  expect_error(summary(hand_made, top = 0), "`top` must be one whole number", fixed = TRUE)
})

test_that("a strong interaction ranks first in most draws of a real fit", {
  skip_on_cran()
  capture.output(fit <- fit_interaction(y ~ x1 + x2 + x3 + x4, sim_data(), n_trees = 10))
  s <- summary(fit)
  expect_equal(s$pair[1], "x4 : x3")
  expect_gt(s$first[1], 0.9)
  expect_equal(s$mean[1], mean(fit$scores[["x4 : x3"]]))
})
