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

test_that("two predictors cannot get the same name", {
  skip_on_cran()
  d <- sim_data(group_sd = 1)
  d$site <- rep(c("A", "B", "C"), length.out = nrow(d))
  d$site.A <- d$x2
  separate <- function(formula, data) calc.interaction(formula, data, categories = "separate")
  expect_error(separate(y ~ x1 + site + site.A, d), "same name: site.A. Rename", fixed = TRUE)
  expect_error(separate(y ~ bart(x1 + site + site.A) + (1 | g), d), "same name: site.A. Rename", fixed = TRUE)
  # names that need backticks
  odd <- d
  names(odd)[names(odd) %in% c("site", "site.A")] <- c("my site", "my site.A")
  expect_error(separate(y ~ x1 + `my site` + `my site.A`, odd), "same name: my site.A. Rename", fixed = TRUE)
  # two categories
  d$sex <- rep(c("F", "M"), length.out = nrow(d))
  d$sex.M <- d$x2
  expect_error(separate(y ~ x1 + sex + sex.M, d), "same name: sex.M. Rename", fixed = TRUE)
  # no row with category A is used, so there is only one `site.A`
  d$x1[d$site == "A"] <- NA
  expect_no_error(check_input(y ~ x1 + site + site.A, d, uses_stan4bart = FALSE, categories = "separate"))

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
