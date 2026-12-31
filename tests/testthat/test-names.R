# Column names that need backticks in a formula, such as `x 3`

test_that("odd names give the same scores as simple ones", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  odd <- d
  names(odd) <- c("x1", "x2", "x 3", "4th (mg/L)", "clinic id", "the outcome")

  simple <- scores(y ~ x1 + x2 + x3 + x4, d)
  result <- scores(`the outcome` ~ x1 + x2 + `x 3` + `4th (mg/L)`, odd)
  expect_equal(unname(as.matrix(result)), unname(as.matrix(simple)))
  expect_equal(names(result), c("x2 : x1", "x 3 : x1", "4th (mg/L) : x1",
                                "x 3 : x2", "4th (mg/L) : x2", "4th (mg/L) : x 3"))

  grouped <- scores(`the outcome` ~ bart(x1 + x2 + `x 3` + `4th (mg/L)`) + (1 | `clinic id`), odd)
  expect_equal(names(grouped), names(result))
  expect_equal(names(which.max(colMeans(grouped))), "4th (mg/L) : x 3")
})

test_that("names with a backtick, a backslash, a bar or the separator of the pairs work everywhere", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  odd <- d
  names(odd) <- c("a`b", "x1 : x2", "c\\d", "e|f", "g", "the `outcome`")
  fit <- function(formula, data) {
    capture.output(r <- fit_interaction(formula, data, n_trees = 10, chains = 1, warmup = 50, draws = 50, cores = 1))
    r
  }
  for (formulas in list(list(y ~ x1 + x2 + x3 + x4, `the \`outcome\`` ~ `a\`b` + `x1 : x2` + `c\\d` + `e|f`),
                        list(y ~ bart(x1 + x2 + x3 + x4) + (1 | g),
                             `the \`outcome\`` ~ bart(`a\`b` + `x1 : x2` + `c\\d` + `e|f`) + (1 | g)))) {
    simple <- fit(formulas[[1]], d)
    result <- fit(formulas[[2]], odd)
    expect_equal(names(result$predictors), names(odd)[1:4])
    expect_equal(result$info$outcome, "the `outcome`")
    expect_equal(unname(as.matrix(result$scores)), unname(as.matrix(simple$scores)))
    expect_equal(summary(result)$mean, summary(simple)$mean)
    expect_equal(unname(as.matrix(restrict_pairs(result, "x1 : x2")$scores)),
                 unname(as.matrix(restrict_pairs(simple, "x2")$scores)))
    expect_equal(tree_summary(result)$predictors$splits, tree_summary(simple)$predictors$splits)
  }
})

test_that("categories keep the user's column name", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  d[["my site"]] <- factor(rep(c("A", "B", "C"), length.out = nrow(d)))
  simple <- d
  simple$site <- d[["my site"]]
  for (formulas in list(list(y ~ x3 + `my site`, y ~ x3 + site),
                        list(y ~ bart(x3 + `my site`) + (1 | g), y ~ bart(x3 + site) + (1 | g)))) {
    expect_equal(names(scores(formulas[[1]], d)), gsub("site", "my site", names(scores(formulas[[2]], simple))))
  }
})

test_that("more than nine odd names are not mixed up", {
  simple <- sprintf("bits_name_%d_", 1:11)
  original <- setNames(paste("name", 1:11), simple)
  expect_equal(restore_names(c("x1", rev(simple), "bits_name_1_.B"), original),
               c("x1", rev(paste("name", 1:11)), "name 1.B"))
})

test_that("a column that already has one of the simple names is kept apart", {
  skip_on_cran()
  d <- sim_data()
  names(d)[1:2] <- c("bits_name_1_", "x 2")
  result <- scores(y ~ bits_name_1_ + `x 2` + x3, d)
  expect_equal(names(result), c("x 2 : bits_name_1_", "x3 : bits_name_1_", "x3 : x 2"))
})

test_that("simple names are left alone, and error messages use the user's names", {
  d <- sim_data()
  same <- simplify_names(y ~ x1 + x2, d)
  expect_identical(same$formula, y ~ x1 + x2)
  expect_identical(same$data, d)

  names(d)[2] <- "x 2"
  d[3, "x 2"] <- NA
  expect_error(calc.interaction(y ~ bart(x1 + `x 2`) + (1 | g), d), "Missing values in: x 2.", fixed = TRUE)
  expect_error(calc.interaction(y ~ x1 + `x 9`, d), "Not found: x 9.", fixed = TRUE)
})

test_that("a category and a column with the same name are kept apart", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  d$site <- rep(c("A", "B", "C"), length.out = nrow(d))
  d$site.A <- d$x2
  separate <- function(formula, data) {
    capture.output(fit <- fit_interaction(formula, data, n_trees = 10, chains = 2, warmup = 50, draws = 50, cores = 1,
                                          categories = "separate"))
    fit
  }
  other <- d
  names(other)[names(other) == "site.A"] <- "other"
  for (formulas in list(list(y ~ x1 + site + site.A, y ~ x1 + site + other),
                        list(y ~ bart(x1 + site + site.A) + (1 | g), y ~ bart(x1 + site + other) + (1 | g)))) {
    fit <- separate(formulas[[1]], d)
    expect_equal(names(fit$predictors), c("x1", "site[A]", "site.B", "site.C", "site.A"))
    expect_equal(unname(as.matrix(fit$scores)), unname(as.matrix(separate(formulas[[2]], other)$scores)))
    same <- compare_rankings(fit, fit)
    expect_false(anyDuplicated(same$pair) > 0)
    expect_equal(same$rank1, same$rank2)
    expect_equal(compare_pairs(fit, c("site[A]", "x1"), c("site.A", "x1"))$difference,
                 mean(fit$scores[["site[A] : x1"]] - fit$scores[["site.A : x1"]]))
  }
  # names that need backticks
  odd <- d
  names(odd)[names(odd) %in% c("site", "site.A")] <- c("my site", "my site.A")
  expect_equal(names(separate(y ~ x1 + `my site` + `my site.A`, odd)$predictors),
               c("x1", "my site[A]", "my site.B", "my site.C", "my site.A"))
  # two categories
  d$sex <- rep(c("F", "M"), length.out = nrow(d))
  d$sex.M <- d$x2
  expect_equal(names(separate(y ~ x1 + sex + sex.M, d)$predictors), c("x1", "sex[M]", "sex.M"))
  # the other name can be taken too
  taken <- d
  taken[["site[A]"]] <- d$x3
  expect_error(separate(y ~ site + site.A + `site[A]`, taken), "same name: site[A]. Rename", fixed = TRUE)
  # no row with category A is used, so there is only one `site.A`
  d$x1[d$site == "A"] <- NA
  expect_equal(names(separate(y ~ x1 + site + site.A, d)$predictors), c("x1", "site.C", "site.A"))

  # as one variable, `site` and `site.A` are different names
  d <- sim_data()
  d$site <- rep(c("A", "B", "C"), length.out = nrow(d))
  d$site.A <- d$other <- d$x2
  expect_equal(unname(scores(y ~ x1 + site + site.A, d)), unname(scores(y ~ x1 + site + other, d)))
})

test_that("two pairs cannot get the same name", {
  d <- setNames(sim_data()[c("x1", "x2", "x3", "x4", "y")], c("b : a", "a", "c", "c : b", "y"))
  expect_error(scores(y ~ ., d), "pairs would have the same name: c : b : a. Rename", fixed = TRUE)
  expect_no_error(check_names(c("a", "b", "a : b")))
})

test_that("two columns of the data with the same name are not mixed up", {
  d <- sim_data()
  names(d)[names(d) == "x3"] <- "x1"
  expect_error(scores(y ~ x1 + x2, d), "more than one column named: x1. Rename", fixed = TRUE)
  expect_no_error(check_input(y ~ x2 + x4, d, uses_stan4bart = FALSE, categories = "together"))  # x1 is not used
})

test_that("two fits are not compared if a name means something else in each", {
  skip_on_cran()
  d <- sim_data()
  d$sex <- rep(c("F", "M"), length.out = nrow(d))
  d$sex.M <- d$x2
  fit <- function(formula, categories = "separate") {
    capture.output(r <- fit_interaction(formula, d, n_trees = 5, chains = 1, warmup = 20, draws = 20, cores = 1,
                                        categories = categories))
    r
  }
  category <- fit(y ~ x1 + sex)
  column <- fit(y ~ x1 + sex.M)
  expect_equal(names(category$predictors), names(column$predictors))
  expect_error(compare_rankings(category, column), "have the same name but are not the same: sex.M.", fixed = TRUE)
  expect_error(compare_rankings(category, fit(y ~ x1 + sex.M, "together")), "are not the same: sex.M.", fixed = TRUE)
  expect_equal(nrow(compare_rankings(column, fit(y ~ sex.M + x1, "together"))), 1)
})
