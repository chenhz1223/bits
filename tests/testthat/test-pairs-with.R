# Scoring only the pairs with chosen predictors

fit_pairs <- function(formula, d, ...) {
  capture.output(fit <- fit_interaction(formula, d, n_trees = 10, chains = 2, warmup = 50, draws = 50, cores = 1, ...))
  fit
}

test_that("C++ gives a chosen pair the same score as when all pairs are scored", {
  case <- readRDS(test_path("fixtures", "python_scores.rds"))[["groups"]]
  all <- score_trees(case$trees, case$X)
  for (wanted in list(seq_along(all) == 2, seq_along(all) %% 2 == 0, rep(TRUE, length(all)), rep(FALSE, length(all)))) {
    expect_identical(score_trees(case$trees, case$X, wanted = wanted), all[wanted])
  }
})

test_that("pair_number() gives the row in pair_table()", {
  for (n in 2:6) expect_equal(pair_number(pair_table(letters[1:n]), n), seq_len(choose(n, 2)))
})

test_that("the chosen pairs have the same scores as in a fit with all pairs", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  d$site <- rep(c("A", "B", "C"), length.out = nrow(d))
  for (formula in list(y ~ x1 + x3 + x4 + site, y ~ bart(x1 + x3 + x4 + site) + (1 | g))) {
    for (categories in c("together", "separate")) {
      all <- fit_pairs(formula, d, categories = categories)
      for (chosen in list("x3", "site", c("site", "x1", "x1"))) {
        some <- fit_pairs(formula, d, categories = categories, pairs_with = chosen)
        # the names of the variables in each pair, without the category
        has <- vapply(strsplit(names(all$scores), " : "), function(x) any(sub("[.].*", "", x) %in% chosen), NA)
        expect_true(any(has) && !all(has))
        # two fits of stan4bart can differ in the last digit
        expect_equal(some$scores, all$scores[has])
        expect_equal(some$info$pairs$pair, names(some$scores))
        expect_equal(names(some$predictors), names(all$predictors))
      }
    }
  }
  expect_identical(calc.interaction(y ~ x1 + x3 + x4, d, n_trees = 5, chains = 1, warmup = 20, draws = 20, cores = 1,
                                    pairs_with = "x4"),
                   calc.interaction(y ~ x1 + x3 + x4, d, n_trees = 5, chains = 1, warmup = 20, draws = 20,
                                    cores = 1)[2:3])
})

test_that("the other functions use only the scored pairs, and say so", {
  skip_on_cran()
  d <- sim_data()
  fit <- fit_pairs(y ~ x1 + x2 + x3 + x4, d, pairs_with = "x4")
  line <- "Only pairs with `x4` were scored: 3 of 6. Rankings are among these pairs only."
  ranking <- summary(fit)
  expect_setequal(ranking$pair, c("x4 : x1", "x4 : x2", "x4 : x3"))
  expect_output(print(ranking), line, fixed = TRUE)
  expect_length(grep(line, capture.output(print(fit)), fixed = TRUE), 1)
  expect_equal(highest_pair(fit), c("x3", "x4"))

  expect_equal(plot(fit)$labels$subtitle, "Only pairs with x4")
  heatmap <- plot(fit, type = "heatmap")
  expect_equal(nrow(heatmap$data), 3)
  expect_equal(as.character(heatmap$data$row), rep("x4", 3))
  expect_equal(heatmap$data$mean, unname(colMeans(fit$scores)))
  # the trees still hold all pairs
  expect_s3_class(plot(fit, type = "shape", pair = c("x1", "x2")), "ggplot")
  expect_equal(nrow(tree_summary(fit)$pairs), 6)

  expect_equal(compare_pairs(fit, c("x3", "x4"), c("x4", "x1"))$difference,
               mean(fit$scores[["x4 : x3"]] - fit$scores[["x4 : x1"]]))
  expect_error(compare_pairs(fit, c("x3", "x4"), c("x1", "x2")), "`pair2` was not scored. Only pairs with", fixed = TRUE)

  other <- fit_pairs(y ~ x4 + x3 + x2 + x1, d, pairs_with = "x4", seed = 2)
  both <- compare_rankings(fit, other)
  expect_equal(both$mean2[both$pair == "x4 : x1"], mean(other$scores[["x1 : x4"]]))
  expect_output(print(both), line, fixed = TRUE)
  expect_error(compare_rankings(fit, fit_pairs(y ~ x1 + x2 + x3 + x4, d)), "Different pairs were scored")
  expect_error(compare_rankings(fit, fit_pairs(y ~ x1 + x2 + x3 + x4, d, pairs_with = "x3")), "Different pairs")

  skip_if_not_installed("posterior")
  expect_output(print(diagnose_interactions(fit)), line, fixed = TRUE)
})

test_that("a wrong `pairs_with` stops before the fit", {
  d <- sim_data()
  d$constant <- 1
  expect_error(fit_pairs(y ~ x1 + x2, d, pairs_with = "x3"), "Not found: x3.", fixed = TRUE)
  expect_error(fit_pairs(y ~ bart(x1 + x2) + (1 | g), d, pairs_with = "g"), "Not found: g.", fixed = TRUE)
  expect_error(fit_pairs(y ~ x1 + x2 + constant, d, pairs_with = "constant"), "only one value", fixed = TRUE)
  for (wrong in list(1, character(), NA_character_, TRUE)) {
    expect_error(fit_pairs(y ~ x1 + x2, d, pairs_with = wrong), "`pairs_with` must be names")
  }
})
