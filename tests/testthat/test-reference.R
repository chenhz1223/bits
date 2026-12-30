# Trees from 12 kinds of model and one made by hand, with the scores Python gave them. Made by data-raw/save_python_scores.R
cases <- readRDS(test_path("fixtures", "python_scores.rds"))

test_that("the saved cases contain interactions to check", {
  for (case in names(cases)) expect_gt(largest_gap(cases[[case]]$scores, 0 * cases[[case]]$scores), 0.001, label = case)
})
