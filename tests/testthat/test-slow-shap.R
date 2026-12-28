# Checks the slow checker itself, before it is used to check anything else

test_that("the slow checker gets hand-made trees right", {
  corners <- as.matrix(expand.grid(x1 = c(-1, 1), x2 = c(-1, 1)))
  # splits on x1 and then x2, both at 0, with leaves +1, -1, -1 and +1
  tree <- data.frame(n = c(400, 200, 100, 100, 200, 100, 100), var = c(1, 2, -1, -1, 2, -1, -1),
                     value = c(0, 0, 1, -1, 0, -1, 1))
  expect_equal(slow_shap_tree(tree, corners)[, 1, 2], c(0.5, -0.5, -0.5, 0.5))
  # no interaction: x1 adds 1 and x2 adds 2, whatever the other is
  tree$value <- c(0, 0, 0, 2, 0, 1, 3)
  expect_equal(slow_shap_tree(tree, corners)[, 1, 2], c(0, 0, 0, 0))
  # x1 <= 0 and x2 <= 0 each hold 3/4 of the rows
  tree$n <- c(1600, 1200, 900, 300, 400, 300, 100)
  tree$value <- c(0, 0, 1, -1, 0, -1, 1)
  expect_equal(slow_shap_tree(tree, corners)[, 1, 2], c(1, -3, -3, 9) / 8)
})

test_that("the slow checker agrees with the saved Python scores", {
  cases <- readRDS(test_path("fixtures", "python_scores.rds"))
  for (case in names(cases)) {
    expect_lt(largest_gap(slow_scores(cases[[case]]$trees, cases[[case]]$X), cases[[case]]$scores), 1e-10, label = case)
  }
})
