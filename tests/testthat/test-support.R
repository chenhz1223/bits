# A fit with what treatment_support() reads, without fitting a model
fake_fit <- function(d, formula = "y ~ bart(trt + age + arm3) + (1 | clinic)", keep = TRUE) {
  used <- d[stats::complete.cases(d), ]
  X <- dbarts::makeModelMatrixFromDataFrame(used[c("trt", "age", "arm3")])
  structure(list(formula = formula, X = if (keep) X,
                 info = list(variables = find_predictors(X, used), rows = nrow(used))), class = "bits_fit")
}
visits <- function() {
  data.frame(y = 1:8, trt = c(0, 1, 0, 1, 1, 1, 0, 0), age = c(1, 1, 2, 2, 3, 3, 9, 9),
             arm3 = factor(c("a", "b", "c", "a", "b", "c", "a", "b")),
             id = c("p1", "p2", "p3", "p4", "p5", "p5", "p6", "p7"), clinic = c("A", "A", "A", "B", "B", "B", "B", "C"))
}

test_that("rows, patients and groups are counted per arm, with ties in the lower region", {
  d <- visits()
  s <- treatment_support(fake_fit(d), "trt", "age", d, breaks = c(5, 2), patient = "id", group = "clinic")
  expect_identical(s$region, c("up to 2", "2 to 5", "above 5"))
  expect_identical(s$rows_0, c(2L, 0L, 2L))
  expect_identical(s$rows_1, c(2L, 2L, 0L))
  expect_identical(s$patients, c(4L, 1L, 2L))
  expect_identical(s$patients_1, c(2L, 1L, 0L))  # both visits of p5 are in one region
  expect_identical(s$groups, c(2L, 1L, 2L))
  expect_identical(s$groups_0, c(1L, 0L, 2L))
  expect_identical(s$groups_1, c(2L, 1L, 0L))
  expect_identical(s$groups_both, c(1L, 0L, 0L))
  expect_output(print(s), "No rows in at least one arm: 2 to 5; above 5")
  expect_false(any(c("p1", "p5") %in% unlist(c(s, attributes(s)))))
})

test_that("the default regions keep the two tails apart, and categories are their own regions", {
  set.seed(1)
  d <- data.frame(y = 1:500, trt = rep(0:1, 250), age = rnorm(500, 50, 10), arm3 = factor(rep(1:3, length.out = 500)),
                  clinic = 1)
  s <- treatment_support(fake_fit(d), "trt", "age", d)
  # the labels show the cut points as they are used
  cuts <- as.numeric(sub("up to ", "", sub(".* to (.*[0-9])$", "\\1", s$region[1:4])))
  expect_equal(cuts, mean(d$age) + c(-2, -1, 1, 2) * sd(d$age), tolerance = 0.002)
  expect_identical(s$rows_0 + s$rows_1, diff(c(0L, vapply(cuts, function(b) sum(d$age <= b), 1L), 500L)))
  expect_identical(levels(modifier_regions(c(1200, 1240, 2000), c(1234, 1750.25))),
                   c("up to 1234", "1234 to 1750.25", "above 1750.25"))
  expect_error(modifier_regions(as.Date("2026-01-01") + 0:9), "date")
  expect_identical(treatment_support(fake_fit(d), "trt", "arm3", d)$region, c("1", "2", "3"))
  expect_error(treatment_support(fake_fit(d), "trt", "arm3", d, breaks = 2), "numeric modifier")
})

test_that("rows left out by the fit are not counted, and other data are refused", {
  d <- visits()
  d$age[1] <- NA
  d$y[8] <- NA
  fit <- fake_fit(d)
  s <- treatment_support(fit, "trt", "age", d, breaks = 2, group = "clinic")
  expect_identical(c(sum(s$rows_0), sum(s$rows_1)), c(2L, 4L))
  expect_error(treatment_support(fit, "trt", "age", d[-3, ]), "used 6 rows")
  expect_error(treatment_support(fit, "trt", "age", d[8:1, ]), "same order")
  other <- d
  other$arm3[2:3] <- other$arm3[3:2]  # rows that differ only in a predictor that is not asked for
  expect_error(treatment_support(fit, "trt", "age", other), "`arm3` has other values")
  # a variable taken out of the model with a minus sign does not drop rows
  expect_identical(sum(treatment_support(fake_fit(visits(), "y ~ . - z - id - clinic"), "trt", "age",
                                         cbind(visits(), z = NA))$rows_0), 4L)
  compact <- fake_fit(d, keep = FALSE)
  expect_output(print(treatment_support(compact, "trt", "age", d, breaks = 2)), "only the number of rows was checked")
})

test_that("a treatment given to whole groups is recognized", {
  d <- visits()
  d$trt <- as.numeric(d$clinic == "B")
  s <- treatment_support(fake_fit(d), "trt", "age", d, breaks = 2, group = "clinic")
  expect_identical(s$groups_both, c(0L, 0L))
  expect_output(print(s), "only one arm")
  expect_output(print(s[1:2]), "region")
  d$id <- c(1, 2, 1, 2, 1, 2, 3, 1)  # the numbers start again in each clinic
  expect_error(treatment_support(fake_fit(d), "trt", "age", d, patient = "id", group = "clinic"), "several groups")
  expect_error(treatment_support(fake_fit(d), "age", "trt", d), "0/1")
  expect_error(treatment_support(fake_fit(d), "trt", "trt", d), "two different")
  expect_error(treatment_support(fake_fit(d), "trt", "age", d, group = "ward"), "`group`")
})

test_that("treatment_support() matches the rows of real fits", {
  skip_on_cran()
  d <- sim_data()
  d$trt <- as.numeric(d$x3 > 0)
  d$site <- factor(rep(c("n", "s", "w"), 50))
  d$y[c(4, 9)] <- NA
  fits <- list(
    fit_interaction(y ~ trt + x1 + site, d, n_trees = 5, chains = 1, cores = 1, warmup = 20, draws = 10),
    { capture.output(suppressWarnings(
        f <- fit_interaction(y ~ bart(trt + x1 + site) + (1 | g), d, n_trees = 5, chains = 1, cores = 1, warmup = 20,
                             draws = 10, categories = "separate")))
      f })
  for (fit in fits) {
    s <- treatment_support(fit, "trt", "site", d, group = "g")
    expect_identical(s$rows_1, unname(as.vector(table(d$site[-c(4, 9)], d$trt[-c(4, 9)])[, "1"])))
    expect_identical(sum(treatment_support(fit, "trt", "x1", d)$rows_0), sum(d$trt[-c(4, 9)] == 0))
  }
})

test_that("a TRUE/FALSE treatment works in both functions", {
  skip_on_cran()
  d <- sim_data()
  d$trt <- d$x3 > 0
  fit <- fit_interaction(y ~ trt + x1, d, n_trees = 5, chains = 1, cores = 1, warmup = 20, draws = 10)
  expect_identical(sum(treatment_support(fit, "trt", "x1", d)$rows_1), sum(d$trt))
  expect_equal(dim(contrast_treatment(fit, "trt")), c(150, 10))
})
