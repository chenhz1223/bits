# The ranking table, on hand-made scores with a known answer

# four draws of three pairs. In the last draw no tree holds an interaction, so every score is 0
hand_made <- list(scores = data.frame(`b : a` = c(1, 2, 1, 0), `c : a` = c(4, 1, 5, 0), `c : b` = c(3, 0, 6, 0),
                                      check.names = FALSE))
hand_made$info <- list(chains = 1)
hand_made$predictors <- list(a = list(columns = 1), b = list(columns = 2), c = list(columns = 3))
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
  two$info$chains <- 2
  # c : a wins draw 1 and b : a draw 2, in chain 1. c : b wins draw 3, in chain 2. So each share is 0.5 in one chain
  # and 0 in the other: a standard deviation of 0.5 / sqrt(2), divided by sqrt(2)
  expect_equal(summary(two)$first_se, c(0.25, 0.25, 0.25))
  two$scores <- rbind(two$scores, two$scores[c(1, 1), ])  # three chains, and c : a wins all of the last one
  two$info$chains <- 3
  s <- summary(two)
  expect_equal(s$first_se[s$pair == "c : a"], sd(c(0.5, 0, 1)) / sqrt(3))
  # with one chain there is nothing to compare
  two$info$chains <- 1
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

ranks <- function(...) unname(rank_pairs(rbind(...)))

test_that("ties share the better place, and a score of 0 never gets one", {
  place <- ranks(c(0, 0, 0), c(2, 2, 1), c(2, 1, 1), c(3, 0, 0))
  expect_equal((place == 1) + 0, rbind(c(0, 0, 0), c(1, 1, 0), c(1, 0, 0), c(1, 0, 0)))
  # in the third draw, both pairs that tie for place 2 are in the top 2
  expect_equal((place <= 2) + 0, rbind(c(0, 0, 0), c(1, 1, 0), c(1, 1, 1), c(1, 0, 0)))
  expect_equal(ranks(c(1, 3, 2)), rbind(c(3, 1, 2)))         # one draw
  expect_equal(ranks(2, 0), rbind(1, Inf))                    # one pair
})

test_that("the order of the columns does not change the ranking", {
  set.seed(1)
  scores <- matrix(sample(0:3, 200, TRUE), 40, dimnames = list(NULL, letters[1:5]))
  expect_equal(rank_pairs(scores[, 5:1]), rank_pairs(scores)[, 5:1])
  # the same as ranking one draw at a time
  slow <- t(apply(-scores, 1, rank, ties.method = "min"))
  slow[scores == 0] <- Inf
  expect_equal(rank_pairs(scores), slow, ignore_attr = TRUE)
})

test_that("the printed table says when a draw has no winner or several", {
  # nothing wins draw 4 of the hand-made scores
  expect_output(print(summary(hand_made)), "No pair scored above 0 in 25% of the draws.", fixed = TRUE)
  tied <- hand_made
  tied$scores[1, ] <- c(4, 4, 3)
  expect_output(print(summary(tied)), "Several pairs tied for first in 25% of the draws.", fixed = TRUE)
  zero <- hand_made
  zero$scores[] <- 0
  expect_output(print(summary(zero)), "No positive pair scores", fixed = TRUE)
  # nothing to say, or not the whole table
  clear <- hand_made
  clear$scores <- clear$scores[c(1, 1, 1), ]
  expect_length(ranking_notes(summary(clear)), 0)
  expect_length(ranking_notes(summary(hand_made)["pair"]), 0)
})

test_that("the highest average and the most first places are told apart", {
  mixed <- hand_made
  mixed$scores <- data.frame(A = c(10, 0, 0), B = c(1, 1, 1))
  s <- summary(mixed)
  expect_equal(s$pair[1], "A")
  expect_equal(s$first, c(1, 2) / 3)
  expect_output(print(s), "`A` has the highest average score, but `B` ranks first in more draws.", fixed = TRUE)
})

test_that("a highest pair with many categories gets a note", {
  fit <- hand_made
  predictor <- function(...) list(columns = 1, categories = if (...length()) c(...))
  fit$predictors <- list(a = predictor(), b = predictor("no", "yes"), c = predictor("x", "y", "z"))
  # one winner in every draw: without categories, with two and with three
  only <- function(pair) { fit$scores[] <- 0; fit$scores[[pair]] <- 1; ranking_notes(summary(fit)) }
  expect_length(only("b : a"), 0)
  expect_match(only("c : a"), "`c : a` ranks first, but `c` has 3 categories. Pairs involving", fixed = TRUE)
  # both predictors
  fit$predictors$a <- predictor("1", "2", "3", "4")
  expect_match(only("c : a"), "but `c` has 3 categories and `a` has 4 categories.", fixed = TRUE)
  # the highest average and the most first places are two pairs, and each gets its own line
  fit$scores <- data.frame(`b : a` = c(1, 1, 1), `c : a` = c(9, 0, 0), `c : b` = 0, check.names = FALSE)
  notes <- ranking_notes(summary(fit))
  expect_match(notes, "`c : a` has the highest average score, but `c` has 3", fixed = TRUE, all = FALSE)
  expect_match(notes, "`b : a` ranks first, but `a` has 4", fixed = TRUE, all = FALSE)
})

test_that("pairs that share the highest place are all named, in any order of the predictors", {
  # two pairs with the same average and the same share, and no tie within a draw. `site` has three categories
  tied <- hand_made
  tied$predictors <- list(a = list(), b = list(), site = list(categories = c("x", "y", "z")))
  tied$scores <- data.frame(`b : a` = c(1, 0), `site : a` = c(0, 1), `site : b` = 0, check.names = FALSE)
  notes <- ranking_notes(summary(tied))
  expect_equal(notes[1:2], c("`b : a` and `site : a` share the highest average score.",
                             "`b : a` and `site : a` rank first in the same number of draws."))
  expect_match(notes[3], "`site : a` ranks first, but `site` has 3 categories", fixed = TRUE)
  tied$predictors <- tied$predictors[c("site", "a", "b")]
  tied$scores <- data.frame(`a : site` = c(0, 1), `b : site` = 0, `b : a` = c(1, 0), check.names = FALSE)
  expect_match(ranking_notes(summary(tied))[3], "`a : site` ranks first, but `site` has 3 categories", fixed = TRUE)
  expect_error(highest_pair(tied), "share the highest average score: `a : site`, `b : a`", fixed = TRUE)
  # a tie only in the average, and only in the first places
  tied$scores <- data.frame(`a : site` = c(3, 0, 0), `b : site` = 0, `b : a` = c(1, 1, 1), check.names = FALSE)
  expect_match(ranking_notes(summary(tied)), "share the highest average", all = FALSE)
  expect_false(any(grepl("same number", ranking_notes(summary(tied)))))
  tied$scores <- data.frame(`a : site` = c(0, 2), `b : site` = 0, `b : a` = c(1, 0), check.names = FALSE)
  expect_match(ranking_notes(summary(tied)), "same number of draws", all = FALSE)
  expect_false(any(grepl("share the highest", ranking_notes(summary(tied)))))
  # rounding does not break a tie, and 0 never leads
  expect_equal(leaders(c(0.1 + 0.2, 0.3, 0)), 1:2)
  expect_length(leaders(c(0, 0)), 0)
})

test_that("without known chains, only the numbers that need them are missing", {
  fit <- readRDS(test_path("fixtures", "fit_v0.3.0.rds"))$fit
  known <- summary(fit)
  fit$settings$chains <- 3
  unknown <- summary(fit)
  expect_true(all(is.na(unknown$first_se)))
  expect_equal(as.data.frame(unknown)[1:6], as.data.frame(known)[1:6], ignore_attr = TRUE)
  shown <- capture.output(print(fit))
  expect_match(shown, "draws from an unknown number of chains", fixed = TRUE, all = FALSE)
  expect_match(shown, "so `first_se` is missing", fixed = TRUE, all = FALSE)
  expect_false(any(grepl("consider more chains", shown)))
})

test_that("a fit saved with version 0.3.0 gives the same table", {
  saved <- readRDS(test_path("fixtures", "fit_v0.3.0.rds"))
  s <- summary(saved$fit)
  attr(s, "ranking") <- NULL
  actual <- structure(s, class = "data.frame")
  expected <- saved$summary
  expect_identical(names(actual), names(expected))
  # sd() rounds the last digit differently on other computers. All other columns are exactly the same
  expect_equal(actual$first_se, expected$first_se, tolerance = 1e-12)
  actual$first_se <- NULL
  expected$first_se <- NULL
  expect_identical(actual, expected)
  expect_output(print(saved$fit), "site : x1", fixed = TRUE)
})

test_that("ranking the draws in blocks gives the same shares as ranking them at once", {
  set.seed(4)
  # many ties and zeros, and more draws than fit in one block
  scores <- as.data.frame(matrix(sample(0:3, 906 * 6, replace = TRUE), 906))
  scores[c(1, 250, 906), ] <- 0
  place <- rank_pairs(scores)
  chain <- rep(1:3, each = 302)
  counted <- count_places(scores, 3, top = 2)
  expect_identical(counted$first, unname(colMeans(place == 1)))
  expect_identical(unname(counted$in_top), unname(colMeans(place <= 2)))
  expect_equal(counted$first_by_chain, unname(rowsum((place == 1) + 0, chain)) / 302, ignore_attr = TRUE)
  expect_equal(counted$no_first, mean(rowSums(place == 1) == 0))
  expect_equal(counted$tied_first, mean(rowSums(place == 1) > 1))
  expect_null(count_places(scores, NA)$first_by_chain)
  # the last block has one draw
  expect_identical(count_places(scores[1:201, ], 1)$first, unname(colMeans(place[1:201, ] == 1)))
  expect_identical(mean_scores(scores), colMeans(scores))
})
