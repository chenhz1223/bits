# The C++ scores. None of these tests need Python

test_that("C++ gives the saved Python scores", {
  cases <- readRDS(test_path("fixtures", "python_scores.rds"))
  for (case in names(cases)) {
    expect_lt(largest_gap(score_array(cases[[case]]$trees, cases[[case]]$X), cases[[case]]$scores), 1e-10, label = case)
  }
})

# A random tree with splits down to `depth`, as rows of nodes in the order dbarts uses
random_tree <- function(depth, p, n = 2^12) {
  if (depth == 0) return(data.frame(n = n, var = -1, value = rnorm(1)))
  n_left <- sample(seq(depth^2, n - depth^2), 1)
  rbind(data.frame(n = n, var = sample(p, 1), value = rnorm(1)),
        random_tree(depth - 1, p, n_left), random_tree(depth - 1, p, n - n_left))
}

test_that("C++ agrees with the slow checker on trees much deeper than BART's", {
  set.seed(1)
  X <- matrix(rnorm(20 * 7), 20)
  trees <- do.call(rbind, lapply(1:6, function(i) {
    cbind(posterior_sample = (i + 1) %/% 2, tree = (i - 1) %% 2 + 1, random_tree(4, p = 7, n = 1e6))
  }))
  slow <- slow_scores(trees, X)
  expect_gt(largest_gap(slow, 0 * slow), 0.1)
  expect_lt(largest_gap(score_array(trees, X), slow), 1e-10)
  # with fewer rows than patterns of passed and failed splits, C++ computes each row by itself
  expect_lt(largest_gap(score_array(trees, X[1:3, ]), slow_scores(trees, X[1:3, ])), 1e-10)
})

test_that("the values of one pair give the same scores as all pairs together", {
  set.seed(2)
  X <- matrix(rnorm(30 * 5), 30)
  trees <- cbind(posterior_sample = 1, tree = 1, random_tree(4, p = 5, n = 1e6))
  all <- score_array(trees, X)
  for (a in 2:5) for (b in 1:(a - 1)) expect_equal(mean(abs(pair_values(trees, X, c(a, b)))), all[1, a, b])
})

test_that("the order of the trees does not matter", {
  case <- readRDS(test_path("fixtures", "python_scores.rds"))[["groups"]]
  shuffled <- do.call(rbind, rev(split(case$trees, list(case$trees$tree, case$trees$posterior_sample), drop = TRUE)))
  expect_equal(score_array(shuffled, case$X), score_array(case$trees, case$X), tolerance = 1e-12)
})

test_that("draws without any interaction score 0", {
  trees <- data.frame(posterior_sample = c(1, 2, 2, 2), tree = 1, n = c(4, 4, 2, 2), var = c(-1, 1, -1, -1),
                      value = c(1, 0, -1, 1))
  X <- cbind(x1 = c(-1, -1, 1, 1), x2 = c(-1, 1, -1, 1))
  expect_equal(score_array(trees, X), array(0, c(2, 2, 2)))
})

test_that("one pair keeps only its own values, also after a draw without the pair", {
  X <- cbind(x1 = c(0, 0, 1, 1), x2 = c(0, 1, 0, 1), x3 = c(0, 1, 1, 0))
  tree <- data.frame(posterior_sample = 1L, tree = 1L, n = c(4, 2, 1, 1, 2),
                     var = c(2, 3, -1, -1, -1), value = c(0.5, 0.5, 1, 0, 0))
  other <- tree
  other$posterior_sample <- 2L
  other$var[1] <- 1L
  last <- tree
  last$posterior_sample <- 3L
  last$value[3] <- -1
  trees <- rbind(tree, other, last)
  signed <- pair_values(trees, X, c(2L, 3L))
  expect_gt(sum(abs(signed[, 1])), 0)
  expect_true(all(signed[, 2] == 0))
  expect_equal(signed[, 3], -signed[, 1])
  expect_equal(colMeans(abs(signed)), score_array(trees, X)[, 2, 3])
})

test_that("opposite trees cancel exactly and leave the pair unranked", {
  X <- cbind(x1 = c(0, 0, 0, 1, 1), x2 = c(0, 1, 1, 0, 1))
  tree <- data.frame(posterior_sample = 1L, tree = 1L, n = c(5, 3, 1, 2, 2),
                     var = c(1, 2, -1, -1, -1), value = c(0.5, 0.5, 0.7, 0, 0))
  opposite <- tree
  opposite$tree <- 2L
  opposite$value[3] <- -tree$value[3]
  trees <- rbind(tree, opposite)
  expect_gt(score_array(tree, X)[1, 1, 2], 0)
  score <- score_array(trees, X)[1, 1, 2]
  expect_true(score == 0)
  expect_true(all(pair_values(trees, X, c(1L, 2L)) == 0))
  expect_true(rank_pairs(matrix(score, nrow = 1L))[1, 1] == Inf)
})

test_that("broken trees stop with a message", {
  X <- cbind(x1 = c(-1, 1), x2 = c(-1, 1))
  whole <- data.frame(posterior_sample = 1, tree = 1, n = c(2, 1, 1), var = c(1, -1, -1), value = c(0, 1, 2))
  expect_error(score_trees(whole[1, ], X), "incomplete")
  expect_error(score_trees(whole[1:2, ], X), "incomplete")
  whole$var[1] <- 3
  expect_error(score_trees(whole, X), "more predictors")
})

test_that("each draw is multiplied by the factor of its chain", {
  case <- readRDS(test_path("fixtures", "python_scores.rds"))[["groups"]]
  plain <- do.call(cbind, score_trees(case$trees, case$X))
  n <- nrow(plain)
  expect_equal(n %% 2, 0)
  scaled <- do.call(cbind, score_trees(case$trees, case$X, scale = c(2, 5)))
  expect_identical(scaled, plain * rep(c(2, 5), each = n / 2))
})
