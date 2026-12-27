# Hand-made trees that split on x1 and then x2, both at 0. var is the split variable, or -1 for a leaf
corners <- as.matrix(expand.grid(x1 = c(-1, 1), x2 = c(-1, 1)))
tree <- function(leaves, id = 1, draw = 1, n = c(400, 200, 100, 100, 200, 100, 100)) {
  data.frame(posterior_sample = draw, tree = id, n = n, var = c(1, 2, -1, -1, 2, -1, -1),
             value = c(0, 0, leaves[1:2], 0, leaves[3:4]))
}
pair <- function(trees) bits_shap()$run_shap_trees(trees, corners)[, 2, 1]

test_that("a tree without an interaction scores 0", {
  skip_if_no_shap()
  expect_equal(as.numeric(pair(tree(c(0, 2, 1, 3)))), 0)
})

test_that("a pure interaction gets its exact SHAP value", {
  skip_if_no_shap()
  # leaves are +1 or -1, and SHAP gives each variable of the pair half
  expect_equal(as.numeric(pair(tree(c(1, -1, -1, 1)))), 0.5)
})

test_that("trees that cancel within a draw score 0", {
  skip_if_no_shap()
  expect_equal(as.numeric(pair(rbind(tree(c(1, -1, -1, 1), id = 1), tree(c(-1, 1, 1, -1), id = 2)))), 0)
})

test_that("trees do not cancel across draws", {
  skip_if_no_shap()
  two <- rbind(tree(c(1, -1, -1, 1), draw = 1), tree(c(-1, 1, 1, -1), draw = 2))
  expect_equal(as.numeric(pair(two)), c(0.5, 0.5))
})

test_that("node counts are used as weights", {
  skip_if_no_shap()
  # x1 <= 0 holds 3/4 of the rows and x2 <= 0 holds half: values are 1/4, 1/4, 3/4 and 3/4
  uneven <- tree(c(1, -1, -1, 1), n = c(400, 300, 150, 150, 100, 50, 50))
  expect_equal(as.numeric(pair(uneven)), 0.5)
  # x1 <= 0 and x2 <= 0 each hold 3/4 of the rows: values are 1/8, 3/8, 3/8 and 9/8
  both <- tree(c(1, -1, -1, 1), n = c(1600, 1200, 900, 300, 400, 300, 100))
  expect_equal(as.numeric(pair(both)), 0.5)
  expect_equal(max(abs(bits_shap()$run_shap(both, corners)[, 2, 1])), 1.125)
})
