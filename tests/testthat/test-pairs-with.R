# Scoring only the pairs with chosen predictors

fit_pairs <- function(formula, d, ...) {
  capture.output(fit <- fit_interaction(formula, d, n_trees = 10, chains = 2, warmup = 50, draws = 50, cores = 1, ...))
  fit
}

test_that("C++ gives a chosen pair the same score as when all pairs are scored", {
  case <- readRDS(test_path("fixtures", "python_scores.rds"))[["groups"]]
  all <- score_trees(case$trees, case$X)
  for (chosen in list(2, length(all), seq(2, length(all), by = 2), seq_along(all))) {
    expect_identical(score_trees(case$trees, case$X, chosen = chosen), all[chosen])
  }
})

test_that("pair_number() gives the row in pair_table()", {
  for (n in 2:6) expect_equal(pair_number(pair_table(letters[1:n]), n), seq_len(choose(n, 2)))
})

test_that("choose_pairs() gives the same rows as a selection from all pairs", {
  set.seed(1)
  for (i in 1:50) {
    variable <- sort(sample(letters[1:6], 8, replace = TRUE))  # several predictors can come from one variable
    names <- paste0(variable, seq_along(variable))
    pairs_with <- sample(unique(variable), sample(2, 1))
    all <- pair_table(names)
    first <- variable[all$first]
    second <- variable[all$second]
    expected <- all[(first %in% pairs_with | second %in% pairs_with) & first != second, ]
    expect_equal(choose_pairs(names, variable, pairs_with), expected, ignore_attr = "row.names")
  }
  expect_identical(choose_pairs(names, variable, NULL), pair_table(names))
  # with 5,000 predictors, a table of all 12,497,500 pairs would take several seconds
  many <- paste0("x", 1:5000)
  expect_equal(choose_pairs(many, many, "x3")$first[1:4], c(3, 3, 4, 5))
  expect_equal(nrow(choose_pairs(many, many, "x3")), 4999)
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
        # the names of the variables in each pair, without the category. Two categories of one variable are left out
        variables <- lapply(strsplit(names(all$scores), " : "), function(x) sub("[.].*", "", x))
        has <- vapply(variables, function(x) any(x %in% chosen) && x[1] != x[2], NA)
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

test_that("two categories of the same variable are not a pair with `pairs_with`", {
  skip_on_cran()
  d <- sim_data()
  d$arm <- rep(c("A", "B", "C"), length.out = nrow(d))
  d$site <- rep(c("N", "S", "W"), each = nrow(d) / 3)
  pairs <- function(...) names(fit_pairs(y ~ arm + x1 + site, d, categories = "separate", ...)$scores)
  fit <- fit_pairs(y ~ arm + x1 + site, d, categories = "separate", pairs_with = "arm")
  expect_output(print(fit), "12 of 21, without pairs of two categories of the same variable.", fixed = TRUE)
  one <- names(fit$scores)
  expect_length(one, 12)  # 3 arms with x1 and 3 sites
  expect_false(any(c("arm.B : arm.A", "site.S : site.N") %in% one))
  expect_setequal(setdiff(pairs(pairs_with = c("arm", "site")), one), paste0("site.", c("N", "S", "W"), " : x1"))
  expect_true(all(c("arm.B : arm.A", "site.S : site.N") %in% pairs()))  # without `pairs_with`, they are scored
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
  expect_error(compare_pairs(fit, c("x3", "x4"), c("x1", "x2")), "`pair2` was not scored. Only pairs with",
               fixed = TRUE)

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
  d$arm <- rep(c("A", "B", "C"), length.out = nrow(d))
  expect_error(fit_pairs(y ~ arm, d, categories = "separate", pairs_with = "arm"), "no pair to score")
  for (wrong in list(1, character(), NA_character_, TRUE)) {
    expect_error(fit_pairs(y ~ x1 + x2, d, pairs_with = wrong), "`pairs_with` must be names")
  }
})
