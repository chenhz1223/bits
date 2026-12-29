# Comparing two pairs, on hand-made scores with a known answer

# two chains with four draws each. In draw 4, both of the first two pairs score 0
hand_made <- function() {
  scores <- data.frame(`b : a` = c(3, 2, 1, 0, 4, 2, 2, 1), `c : a` = c(1, 1, 2, 0, 1, 2, 1, 1),
                       `c : b` = rep(0, 8), check.names = FALSE)
  structure(list(scores = scores, scale = c(1, 1), predictors = list(a = NULL, b = NULL, c = NULL),
                 info = list(chains = 2, draws = 4, units = "units of `y`")), class = "bits_fit")
}

test_that("the difference is taken within each draw", {
  r <- compare_pairs(hand_made(), pair1 = c("a", "b"), pair2 = c("c", "a"), level = 0.5)
  difference <- c(2, 1, -1, 0, 3, 0, 1, 0)
  expect_equal(c(r$pair1, r$pair2), c("b : a", "c : a"))
  expect_equal(r$difference, mean(difference))
  expect_equal(c(r$lower, r$upper), quantile(difference, c(0.25, 0.75), names = FALSE))
  expect_equal(c(r$p_higher, r$p_same, r$p_lower), c(4, 3, 1) / 8)
  expect_equal(c(r$chain_low, r$chain_high), c(0.5, 1))
})

test_that("differences up to the margin count as the same", {
  r <- compare_pairs(hand_made(), c("a", "b"), c("a", "c"), margin = 1)
  expect_equal(c(r$p_higher, r$p_same, r$p_lower), c(2, 6, 0) / 8)
  # a difference of exactly 1 or -1 is the same, in either order of the pairs, and a smaller margin tells them apart
  s <- compare_pairs(hand_made(), c("a", "c"), c("a", "b"), margin = 1)
  expect_equal(c(s$p_higher, s$p_same, s$p_lower), c(0, 6, 2) / 8)
  r9 <- compare_pairs(hand_made(), c("a", "b"), c("a", "c"), margin = 0.9)
  expect_equal(c(r9$p_higher, r9$p_same, r9$p_lower), c(4, 3, 1) / 8)
  shown <- capture.output(print(r))
  expect_match(shown[grepl("^P\\(pair1 >", shown)], "P(pair1 > pair2 + 1)", fixed = TRUE)
  expect_match(shown[grepl("^P\\(\\|diff", shown)], "P\\(\\|difference\\| <= 1\\) .* 0.750")
  expect_match(shown[grepl("^P\\(pair1 <", shown)], "P(pair1 < pair2 - 1)", fixed = TRUE)
})

test_that("it prints as a table", {
  r <- compare_pairs(hand_made(), c("a", "b"), c("a", "c"))
  r$mcse <- 0.0034
  shown <- capture.output(print(r))
  expect_equal(shown[1:5], c("Pair 1    b : a", "Pair 2    c : a", "", "Score difference = Pair 1 - Pair 2", ""))
  line <- function(start) sub(".* ", "", shown[startsWith(shown, start)])
  expect_equal(line("Mean score difference"), "0.750")
  expect_equal(line("Lowest chain mean difference"), "0.500")
  expect_equal(line("Highest chain mean difference"), "1.000")
  expect_equal(line("P(pair1 > pair2)"), "0.500")
  expect_equal(line("P(pair1 = pair2)"), "0.375")
  expect_equal(line("P(pair1 < pair2)"), "0.125")
  expect_equal(line("MCSE of mean difference"), "0.003")
  expect_length(line("Lower posterior quantile (2.5%)"), 1)
  expect_length(line("Upper posterior quantile (97.5%)"), 1)
  # an empty line between the groups of rows
  expect_equal(shown[which(startsWith(shown, "P(pair1 > pair2)")) - 1], "")
  expect_equal(shown[which(startsWith(shown, "MCSE")) - 1], "")
  r$mcse <- NA  # without the posterior package
  expect_false(any(grepl("MCSE of|NA", capture.output(print(r)))))
})

test_that("swapping the pairs reverses the result", {
  fit <- hand_made()
  set.seed(1)
  fit$scores[1:2] <- lapply(1:2, function(k) round(rexp(8), 1))
  r <- compare_pairs(fit, c("a", "b"), c("a", "c"), margin = 0.3)
  s <- compare_pairs(fit, c("a", "c"), c("a", "b"), margin = 0.3)
  expect_equal(c(s$difference, s$lower, s$upper), -c(r$difference, r$upper, r$lower))
  expect_equal(c(s$p_higher, s$p_same, s$p_lower), c(r$p_lower, r$p_same, r$p_higher))
  expect_equal(c(s$chain_low, s$chain_high), -c(r$chain_high, r$chain_low))
  # the names within a pair can come in any order
  expect_equal(compare_pairs(fit, c("b", "a"), c("c", "a"), margin = 0.3), r)
})

test_that("the chain numbers are those of the differences", {
  skip_if_not_installed("posterior")
  set.seed(1)
  fit <- hand_made()
  fit$scores <- data.frame(p = rexp(400), q = rexp(400), r = 0)
  r <- compare_pairs(fit, c("a", "b"), c("a", "c"))
  x <- matrix(fit$scores$p - fit$scores$q, ncol = 2)
  expect_equal(c(r$mcse, r$rhat, r$ess_bulk, r$ess_tail),
               c(posterior::mcse_mean(x), posterior::rhat(x), posterior::ess_bulk(x), posterior::ess_tail(x)))
})

test_that("it works without the posterior package", {
  local_mocked_bindings(requireNamespace = function(...) FALSE, .package = "base")
  r <- compare_pairs(hand_made(), c("a", "b"), c("a", "c"))
  expect_true(all(is.na(r[c("mcse", "rhat", "ess_bulk", "ess_tail")])))
  expect_equal(c(r$chain_low, r$chain_high), c(0.5, 1))
})

test_that("a saved version 0.3.0 fit can be compared, and unknown units are not made up", {
  fit <- readRDS(test_path("fixtures", "fit_v0.3.0.rds"))$fit
  r <- compare_pairs(fit, c("x1", "site"), c("x3", "x4"))
  expect_equal(r$difference, mean(fit$scores[["site : x1"]] - fit$scores[["x4 : x3"]]))
  shown <- capture.output(print(r))
  expect_match(shown[1], "Pair 1    site : x1", fixed = TRUE)
  expect_false(any(grepl("units|NA", shown)))
  fit$settings$chains <- 3  # the chains are then not known
  unknown <- compare_pairs(fit, c("x1", "site"), c("x3", "x4"))
  expect_true(all(is.na(unknown[c("mcse", "chain_low", "chain_high", "rhat", "ess_bulk", "ess_tail")])))
  expect_equal(as.data.frame(unknown)[1:8], as.data.frame(r)[1:8], ignore_attr = TRUE)
  expect_output(print(unknown), "does not say which draws belong to which chain", fixed = TRUE)
})

test_that("wrong input is refused", {
  fit <- hand_made()
  expect_error(compare_pairs(1, "a", "b"), "must be a fit from fit_interaction()", fixed = TRUE)
  for (pair in list("a", c("a", "a"), c("a", "z"), "b : a")) {
    expect_error(compare_pairs(fit, pair, c("a", "b")), "`pair1` must name two different predictors", fixed = TRUE)
    expect_error(compare_pairs(fit, c("a", "b"), pair), "`pair2` must name two different predictors", fixed = TRUE)
  }
  expect_error(compare_pairs(fit, c("a", "b"), c("b", "a")), "same pair", fixed = TRUE)
  expect_error(compare_pairs(fit, c("a", "b"), c("a", "c"), margin = -1), "`margin` must be", fixed = TRUE)
  expect_error(compare_pairs(fit, c("a", "b"), c("a", "c"), level = 95), "`level` must be", fixed = TRUE)
})
