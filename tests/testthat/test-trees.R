# What calc.interaction() hands to the SHAP step. No Python needed

test_that("node counts, draws and names are right with groups", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  p <- passed_to_shap(y ~ bart(x1 + x2 + x3 + x4) + (1 | g), d)
  roots <- p$trees[!duplicated(p$trees[c("chain", "sample", "tree")]), ]
  expect_true(all(roots$n == nrow(d)))
  expect_equal(nrow(p$result), 4000)
  expect_equal(colnames(p$X), c("x1", "x2", "x3", "x4"))
  expect_setequal(names(p$result), c("x2 : x1", "x3 : x1", "x4 : x1", "x3 : x2", "x4 : x2", "x4 : x3"))
})

test_that("a predictor outside bart() is not scored", {
  skip_on_cran()
  p <- passed_to_shap(y ~ x1 + bart(x2 + x3 + x4) + (1 | g), sim_data(group_sd = 1))
  expect_equal(colnames(p$X), c("x2", "x3", "x4"))
  expect_setequal(names(p$result), c("x3 : x2", "x4 : x2", "x4 : x3"))
})

test_that("draws that cannot hold an interaction are kept", {
  skip_on_cran()
  # with one tree, many draws have fewer than two splits
  p <- passed_to_shap(y ~ x3 + x4, sim_data(b = 0), n_trees = 1)
  sizes <- table(p$trees$posterior_sample)
  expect_true(any(sizes <= 3))
  expect_equal(nrow(p$result), 4000)
})
