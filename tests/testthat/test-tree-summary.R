# The summary of the trees

# Two draws of two trees, with the predictors a, b and site. `site` has three columns.
# Draw 1: a tree without splits, and a > (b on the left, site.B on the right), so a goes with b and with site,
# but b never goes with site. Draw 2: a tree that splits on a, and one that splits on site.A and then on site.C
hand_made <- local({
  node <- function(draw, tree, n, var) data.frame(posterior_sample = draw, tree = tree, n = n, var = var, value = 0.5)
  trees <- rbind(node(1, 1, 8, -1),
                 node(1, 2, 8, 1), node(1, 2, 4, 2), node(1, 2, 2, -1), node(1, 2, 2, -1),
                 node(1, 2, 4, 4), node(1, 2, 2, -1), node(1, 2, 2, -1),
                 node(2, 1, 8, 1), node(2, 1, 4, -1), node(2, 1, 4, -1),
                 node(2, 2, 8, 3), node(2, 2, 4, -1), node(2, 2, 4, 5), node(2, 2, 2, -1), node(2, 2, 2, -1))
  predictors <- list(a = list(columns = 1), b = list(columns = 2),
                     site = list(columns = 3:5, categories = c("A", "B", "C")))
  structure(list(trees = trees, X = matrix(0, 8, 5), predictors = predictors,
                 scores = data.frame(`b : a` = 1:2, `site : a` = 1:2, `site : b` = 1:2, check.names = FALSE)),
            class = "bits_fit")
})

test_that("the counts are right for trees counted by hand", {
  s <- tree_summary(hand_made)
  expect_equal(s$sizes, data.frame(splits = 0:3, trees = c(1, 1, 1, 1) / 4))
  # 6 splits: 2 on a, 1 on b, 3 on site
  expect_equal(s$predictors, data.frame(predictor = c("site", "a", "b"), splits = c(3, 2, 1) / 6,
                                        trees = c(2, 2, 1) / 4))
  expect_equal(s$pairs[order(s$pairs$pair), ], ignore_attr = TRUE,
               data.frame(pair = c("b : a", "site : a", "site : b"), trees = c(0.5, 0.5, 0), draws = c(0.5, 0.5, 0)))
})

test_that("a pair scores 0 exactly in the draws where no tree combines it", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  d$site <- factor(rep(c("A", "B", "C"), length.out = nrow(d)))
  for (formula in list(y ~ x1 + x3 + x4 + site, y ~ bart(x1 + x3 + x4 + site) + (1 | g))) {
    capture.output(fit <- fit_interaction(formula, d, n_trees = 10, warmup = 200, draws = 200))
    s <- tree_summary(fit)
    expect_equal(sum(s$sizes$trees), 1)
    expect_equal(sum(s$predictors$splits), 1)
    zero <- colMeans(fit$scores == 0)
    expect_gt(max(zero), 0)
    expect_equal(1 - s$pairs$draws, unname(zero[s$pairs$pair]))
  }
})

test_that("trees without any split work, and other objects are refused", {
  flat <- hand_made
  flat$trees <- data.frame(posterior_sample = 1:2, tree = 1, n = 8, var = -1, value = 0)
  s <- tree_summary(flat)
  expect_equal(s$sizes, data.frame(splits = 0L, trees = 1))
  expect_true(all(s$predictors$splits == 0) && all(s$pairs$draws == 0))
  expect_output(print(s), "100.0%", fixed = TRUE)
  expect_error(tree_summary(hand_made$scores), "`fit` must be a fit from fit_interaction()", fixed = TRUE)
})

test_that("the printed summary shows the shares and says what they are not", {
  shown <- capture.output(print(tree_summary(hand_made)))
  expect_match(shown, "does not measure importance", all = FALSE)
  expect_match(shown, "^ *site +50.0% +50.0%", all = FALSE)
  expect_lt(length(shown), 25)
})
