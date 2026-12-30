# What a fit says about itself in `info`

small <- function(...) {
  capture.output(fit <- fit_interaction(..., n_trees = 5, chains = 2, warmup = 50, draws = 30, cores = 1))
  fit
}
with_gaps <- function() {
  d <- sim_data(group_sd = 1)
  d$site <- factor(rep(c("A", "B", "C"), length.out = nrow(d)), levels = c("A", "B", "C", "unused"))
  d$yes <- as.integer(d$y > 0)
  d$`my dose` <- d$x3
  d[c("y", "yes")][1:4, ] <- NA
  d$secret <- "private value"
  rownames(d) <- paste0("patient", seq_len(nrow(d)))
  d
}

test_that("each kind of model describes itself, also after saving", {
  skip_on_cran()
  d <- with_gaps()
  file <- tempfile(fileext = ".rds")
  on.exit(unlink(file))
  models <- list(list(y ~ x1 + `my dose` + site, "dbarts", "numeric", "identity", "units of `y`"),
                 list(yes ~ x1 + x2, "dbarts", "yes/no", "probit", "probit scale"),
                 list(y ~ bart(x1 + x2 + site) + x4, "stan4bart", "numeric", "identity", "units of `y`"),
                 list(yes ~ bart(x1 + `my dose`) + (1 | g), "stan4bart", "yes/no", "probit", "probit scale"))
  for (m in models) {
    fit <- small(m[[1]], d)
    saveRDS(fit, file)
    info <- readRDS(file)$info
    expect_identical(info, fit$info)
    expect_equal(info[c("package", "outcome_type", "link", "units")],
                 setNames(m[2:5], c("package", "outcome_type", "link", "units")))
    expect_equal(info$outcome, as.character(m[[1]][[2]]))
    expect_equal(info[c("rows_left_out", "chains", "draws")], list(rows_left_out = 4, chains = 2, draws = 30))
    expect_equal(info$versions[["bits"]], as.character(packageVersion("bits")))
    expect_equal("stan4bart" %in% names(info$versions), m[[2]] == "stan4bart")
    expect_equal(is.na(info$divergent), m[[2]] == "dbarts")
    expect_equal(info$pairs$pair, names(fit$scores))
    # the numbers of a pair lead to its two predictors
    names <- names(fit$predictors)
    expect_equal(paste(names[info$pairs$first], names[info$pairs$second], sep = " : "), names(fit$scores))
    # nothing from the columns that the model does not use, and no row names
    bytes <- rawToChar(serialize(fit, NULL, ascii = TRUE))
    expect_false(grepl("private|patient", bytes))
    expect_output(print(fit), "Rows left out because of missing values: 4.", fixed = TRUE)
  }
})

test_that("the categories of a predictor are kept when each is scored on its own", {
  skip_on_cran()
  fit <- small(y ~ x1 + site, with_gaps(), categories = "separate")
  expect_equal(names(fit$predictors), c("x1", "site.A", "site.B", "site.C"))
  expect_equal(names(fit$info$variables), c("x1", "site"))
  expect_equal(fit$info$variables$site, list(columns = 2:4, categories = c("A", "B", "C")))
  expect_equal(nrow(fit$info$pairs), 6)
})

test_that("warnings are kept and still shown", {
  local_mocked_bindings(fit_bart = function(...) {
    warning("something odd")
    list(trees = data.frame(posterior_sample = 1:2, tree = 1L, n = 3L, var = -1L, value = 0),
         X = matrix(0, 3, 2, dimnames = list(NULL, c("a", "b"))), scale = 1,
         predictors = list(a = list(columns = 1), b = list(columns = 2)),
         info = list(units = "units of `y`", rows_left_out = 0, divergent = 3))
  })
  expect_warning(fit <- fit_interaction(y ~ a + b, data.frame()), "something odd")
  expect_equal(fit$info$warnings, "something odd")
  expect_output(print(fit), "Warnings during the fit: 1.", fixed = TRUE)
  expect_output(print(fit), "(divergent transitions) in 3 of 2 draws", fixed = TRUE)
  expect_output(print(fit), "The default is 0.8, so try 0.95 or 0.99.", fixed = TRUE)
})

test_that("divergent transitions are counted over all chains", {
  draws <- array(0, c(2, 5, 3), dimnames = list(c("lp__", "divergent__"), NULL, NULL))
  draws["lp__", , ] <- 7
  draws["divergent__", 1:2, 1] <- 1
  draws["divergent__", 5, 3] <- 1
  expect_identical(count_divergent(draws), 3L)
  expect_identical(count_divergent(draws[1, , , drop = FALSE]), NA_integer_)
})

test_that("a fit from version 0.3.0 still works, and what it does not know is NA", {
  fit <- readRDS(test_path("fixtures", "fit_v0.3.0.rds"))$fit
  info <- fit_info(fit)
  expect_true(is.na(info$units) && is.na(info$rows_left_out) && is.na(info$divergent) && is.na(info$versions))
  expect_equal(c(info$chains, info$draws), c(2, 25))
  expect_equal(info$pairs$pair, names(fit$scores))
  expect_output(print(fit), "Saved with bits 0.3", fixed = TRUE)
  expect_s3_class(tree_summary(fit), "bits_trees")
  for (type in c("strength", "heatmap", "shape")) expect_s3_class(plot(fit, type = type), "ggplot")
  expect_equal(info$rows, nrow(fit$X))
  # a fit from before `rows` was added. In R, `info$rows` would also find `rows_left_out`
  earlier <- fit
  earlier$info <- list(rows_left_out = 0)
  expect_equal(fit_info(earlier)$rows, nrow(fit$X))
  # if the settings do not match the scores, the chains are not known
  fit$settings$draws <- 10
  expect_true(is.na(fit_info(fit)$chains))
})
