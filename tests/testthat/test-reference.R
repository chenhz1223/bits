# Trees from 12 kinds of model and one made by hand, with the scores Python gave them. Made by dev/save_python_scores.R
cases <- readRDS(test_path("fixtures", "python_scores.rds"))

test_that("the saved cases contain interactions to check", {
  for (case in names(cases)) expect_gt(largest_gap(cases[[case]]$scores, 0 * cases[[case]]$scores), 0.001, label = case)
})

test_that("Python still gives the saved scores", {
  skip_if_no_shap()
  for (case in names(cases)) {
    now <- bits_shap()$run_shap_trees(cases[[case]]$trees, cases[[case]]$X)
    expect_lt(largest_gap(now, cases[[case]]$scores), 1e-10, label = case)
  }
})
