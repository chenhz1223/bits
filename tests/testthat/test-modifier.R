# refit_modifier() and discover_modifier()

# 12 clinics, one row per patient, and a treatment effect that is U-shaped in `age`
trial <- function(n = 360, seed = 3) {
  set.seed(seed)
  d <- data.frame(id = sample(n), trt = rep(0:1, length.out = n), age = rnorm(n, 60, 10), bmi = rnorm(n, 27, 4),
                  site = sample(c("a", "b", "c"), n, TRUE), clinic = factor(rep(1:12, each = n / 12)))
  z <- (d$age - 60) / 10
  d$y <- d$trt * (z^2 - 1) + 0.1 * d$bmi + (d$site == "b") + rnorm(12)[d$clinic] + rnorm(n)
  d
}
trial_formula <- y ~ bart(trt + age + bmi + site) + (1 + trt | clinic)
quiet <- function(code) {
  capture.output(result <- suppressWarnings(code))
  result
}
small_fit <- function(formula = trial_formula, data = trial(), ...) {
  quiet(fit_interaction(formula, data, n_trees = 10, chains = 2, warmup = 50, draws = 50, cores = 1, ...))
}
small_discovery <- function(data = trial(), split = "clinic", formula = trial_formula,
                            candidates = c("age", "bmi"), ...) {
  quiet(discover_modifier(formula, data, "trt", candidates, "clinic", split = split, n_trees = 10, chains = 2,
                          warmup = 50, draws = 50, cores = 1, ...))
}
direct_model <- function(d, formula = y ~ trt * splines::ns(age, 4) + bmi + site + (1 + trt | clinic)) {
  suppressMessages(lme4::lmer(formula, d))
}
effect <- function(model, d) {
  predict(model, transform(d, trt = 1), re.form = NA) - predict(model, transform(d, trt = 0), re.form = NA)
}

test_that("the curve is the difference between the predictions of lme4, minus its average", {
  skip_on_cran()
  d <- trial()
  r <- refit_modifier(small_fit(data = d), d, "trt", "age", "clinic", "id")
  model <- direct_model(d)
  each <- effect(model, d)
  grid <- d[rep(1, 101), ]
  grid$age <- r$curve$value
  expect_equal(r$status, "ok")
  expect_equal(r$curve$change, unname(effect(model, grid) - mean(each)), tolerance = 1e-5)
  expect_equal(r$average_effect, mean(each), tolerance = 1e-5)
  expect_equal(range(r$curve$value), range(d$age))
  region <- modifier_regions(d$age)
  expect_equal(r$regions$change, as.vector(tapply(each - mean(each), region, mean)), tolerance = 1e-5)
  expect_equal(r$regions$mean_value, as.vector(tapply(d$age, region, mean)))
  # weighted by the number of rows, the regions average to 0
  expect_equal(sum(r$regions$change * (r$regions$rows_0 + r$regions$rows_1)), 0, tolerance = 1e-8)
  expect_equal(sum(r$histogram$rows_0), sum(d$trt == 0))
  expect_equal(sum(r$histogram$rows_1), sum(d$trt == 1))

  # other predictors to hold constant, and another number of degrees of freedom
  r <- refit_modifier(small_fit(data = d), d, "trt", "age", "clinic", adjust = ~ bmi + age, df = 3)
  model <- direct_model(d, y ~ trt * splines::ns(age, 3) + bmi + (1 + trt | clinic))
  expect_equal(r$average_effect, mean(effect(model, d)), tolerance = 1e-5)
  expect_equal(r$provenance$second_model, "y ~ trt * ns(age, 3) + bmi + (1 + trt | clinic)")

  # a result of the same data never gives intervals, and holds no patient
  expect_equal(r$mode, "same")
  expect_equal(r$interval$type, "none")
  expect_false(any(c("lower", "upper", "se") %in% c(names(r$curve), names(r$regions))))
  sizes <- unlist(rapply(unclass(r), length, how = "unlist"))
  expect_false(any(sizes >= nrow(d) / 2))
})

test_that("standard errors are those of averaged contrasts", {
  # two estimates with variances 0.04 and 0.09 and covariance 0.01
  V <- matrix(c(0.04, 0.01, 0.01, 0.09), 2)
  expect_equal(curve_contrast(rbind(c(0.5, 0.5)), c(0, 0), c(1, 2), V)$se, sqrt(0.0375))
  expect_equal(round(curve_contrast(rbind(c(0.5, 0.5)), c(0, 0), c(1, 2), V)$se, 5), 0.19365)
  # the average over all rows is 0 without any uncertainty
  expect_equal(curve_contrast(rbind(c(0.3, 0.2)), c(0.3, 0.2), c(1, 2), V), data.frame(estimate = 0, se = 0))
  # as from the full matrix of the model
  d <- trial()
  model <- direct_model(d)
  X <- function(arm) model.matrix(delete.response(terms(model, fixed.only = TRUE)), transform(d, trt = arm))
  difference <- X(1) - X(0)
  a <- sweep(difference, 2, colMeans(difference))
  basis <- splines::ns(d$age, 4)
  part <- grep("^trt:", names(lme4::fixef(model)))
  ours <- curve_contrast(basis, colMeans(basis), lme4::fixef(model)[part], as.matrix(vcov(model))[part, part])
  expect_equal(ours$estimate, unname(drop(a %*% lme4::fixef(model))))
  expect_equal(ours$se, unname(sqrt(rowSums((a %*% as.matrix(vcov(model))) * a))))
})

test_that("the order of the rows, unusual names and missing values do not change the curve", {
  skip_on_cran()
  d <- trial()
  design <- study_design(trial_formula, d, "trt", "clinic")
  adjust <- adjust_terms(NULL, design, "trt", "age", "clinic")
  curve <- function(d) modifier_model(d, design, "trt", "age", "clinic", NULL, adjust, 4, NULL)
  expect_equal(curve(d[sample(nrow(d)), ])$curve, curve(d)$curve, tolerance = 1e-5)

  odd <- d
  names(odd) <- c("id", "the `arm`", "age : years", "b\\mi", "my site", "the clinic", "y (kg)")
  formula <- `y (kg)` ~ bart(`the \`arm\`` + `age : years` + `b\\mi` + `my site`) + (1 + `the \`arm\`` | `the clinic`)
  fit <- small_fit(formula, odd)
  r <- refit_modifier(fit, odd, "the `arm`", "age : years", "the clinic", "id")
  expect_equal(r$curve, curve(d)$curve)
  expect_equal(r$ranking$modifier[1], "age : years")
  expect_output(print(r), "How the effect of `the `arm`` on `y (kg)` changes with `age : years`", fixed = TRUE)

  missing <- d
  missing$y[c(2, 50)] <- NA
  r <- refit_modifier(small_fit(data = missing), missing, "trt", "age", "clinic")
  expect_equal(r$curve, curve(d[-c(2, 50), ])$curve)
  expect_equal(r$diagnostics$rows_left_out, 2)
})

test_that("a region with one arm has an estimate that is marked, and an empty region has none", {
  d <- trial()
  design <- study_design(trial_formula, d, "trt", "clinic")
  high <- d$age > 75
  d$trt[high] <- 1
  r <- modifier_model(d, design, "trt", "age", "clinic", NULL, ~ bmi, 4, c(10, 45, 75))
  expect_equal(r$regions$rows_0[c(1, 4)], c(0, 0))
  expect_true(is.na(r$regions$change[1]))
  expect_true(is.finite(r$regions$change[4]))
  expect_equal(r$curve$supported, r$curve$value >= max(min(d$age[d$trt == 0]), min(d$age[d$trt == 1])) &
                 r$curve$value <= max(d$age[d$trt == 0]))
})

test_that("regions in which the arms do not overlap are marked and get no interval", {
  skip_on_cran()
  # the two arms share no value of age at all
  set.seed(37)
  d <- data.frame(clinic = factor(rep(1:40, each = 20)), trt = rep(0:1, 400))
  d$age <- (2 * d$trt - 1) * runif(800, 0.2, 1)
  d$y <- d$trt * d$age + rnorm(800) + rnorm(40)[d$clinic] + d$trt * rnorm(40)[d$clinic]
  f <- y ~ bart(trt + age) + (1 + trt | clinic)
  r <- small_discovery(d, formula = f, candidates = "age", df = 2, interval = "regional")
  expect_equal(r$status, "ok")
  expect_equal(r$regions$support[3], "none")
  expect_false(any(r$regions$support %in% c("full", "partial")))
  expect_true(all(r$regions$rows_0[3] > 50, r$regions$rows_1[3] > 50, is.finite(r$regions$change[3])))
  expect_true(all(is.na(r$regions$lower), is.na(r$regions$upper)))
  expect_output(print(r), "WARNING: the two arms of `trt` do not overlap in `age` in any region")
  expect_no_warning(p <- plot(r))
  expect_match(ggplot2::get_labs(p)$subtitle, "overlap in no region")
  # a result of an older version
  r$regions$support <- NULL
  expect_output(print(r), "WARNING: the two arms")

  # only one region without overlap, although the arms share nearly the whole range
  d <- trial(720)
  design <- study_design(trial_formula, d, "trt", "clinic")
  model <- function(d, intervals = TRUE) {
    modifier_model(d, design, "trt", "age", "clinic", NULL, ~ bmi, 4, c(45, 55, 65, 75), intervals = intervals)
  }
  middle <- d$age > 55 & d$age <= 65
  gap <- transform(d, trt = ifelse(middle, as.numeric(age > 60), trt))
  r <- model(gap)$regions
  expect_equal(r$support[3], "none")
  expect_equal(c(r$overlap_0[3], r$overlap_1[3]), c(0, 0))
  expect_equal(is.na(r$lower), c(FALSE, FALSE, TRUE, FALSE, FALSE))
  expect_true(is.finite(r$change[3]))

  # an ordinary trial: the numbers are as before, and only the outer regions reach beyond the shared range
  r <- model(d)$regions
  expect_true(all(is.finite(r$lower)))
  expect_equal(r$support[2:4], rep("full", 3))
  here <- d[middle, ]
  low <- max(tapply(here$age, here$trt, min))
  high <- min(tapply(here$age, here$trt, max))
  expect_equal(r$overlap_1[3], sum(here$trt == 1 & here$age >= low & here$age <= high))

  # one shared value is enough, such as a score that many patients have
  one <- function(z, arm) count_overlap(z, arm, factor(rep("a", length(z))), c(0, 9))$support
  expect_equal(one(c(5, 5, 5), c(0, 1, 1)), "full")
  expect_equal(one(c(4, 5, 5, 6), c(0, 0, 1, 1)), "full")
  expect_equal(one(c(4, 5, 6, 7), c(0, 0, 1, 1)), "none")
  expect_equal(one(c(4, 6, 5, 12), c(0, 0, 1, 1)), "partial")
  expect_equal(one(c(4, 5), c(1, 1)), "one arm")
  expect_equal(count_overlap(4, 1, factor("a", c("a", "b")), c(0, 9))$support, c("one arm", "no patients"))
})

test_that("predictors that determine each other give a status and no curve", {
  d <- trial()
  d$double <- 2 * d$bmi
  design <- study_design(trial_formula, d, "trt", "clinic")
  r <- modifier_model(d, design, "trt", "age", "clinic", NULL, ~ bmi + double, 4, NULL)
  expect_match(r$status, "no curve: the predictors of the second model determine each other")
  expect_null(r$curve)
  d$copy <- 3 * d$y + 1
  expect_error(modifier_model(d, design, "trt", "age", "clinic", NULL, ~ copy, 4, NULL), "copy of the outcome: copy")
})

test_that("a predictor with one value in the rows is left out, with a note", {
  d <- trial()
  design <- study_design(trial_formula, d, "trt", "clinic")
  curve <- function(d, adjust) modifier_model(d, design, "trt", "age", "clinic", NULL, adjust, 4, NULL)
  d$same <- "a"
  d$level <- factor("a", levels = c("a", "b"))
  d$one <- 1
  with <- curve(d, ~ bmi + same + level + one + one:bmi)
  expect_match(with$fit$messages, "only one value in these rows: same, level, one", all = FALSE)
  expect_equal(curve(d, ~ bmi + same + level + one)$curve, curve(d, ~ bmi)$curve)
  for (adjust in list(~ same:bmi, ~ bmi * same, ~ same + bmi + same:bmi)) {
    expect_equal(curve(d, adjust)$curve, curve(d, ~ bmi)$curve)
  }
  expect_length(grep("only one value", curve(d, ~ bmi)$fit$messages), 0)

  # one clinic has another value
  skip_on_cran()
  d$special <- ifelse(d$clinic == "1", "yes", "no")
  formula <- y ~ bart(trt + age + bmi + special) + (1 + trt | clinic)
  inside <- vapply(1:4, function(s) any(d$clinic[!split_rows(d, "trt", "clinic", "clinic", 0.5, s)] == "1"), NA)
  r <- small_discovery(d, formula = formula, split_seed = which(!inside)[1])
  expect_equal(r$status, "ok")
  expect_output(print(summary(r)), "only one value in these rows: special")
})

test_that("problems of the second model stop discover_modifier() before the first model", {
  d <- trial()
  local_mocked_bindings(fit_interaction = function(...) stop("must not be called"))
  run <- function(d, ...) discover_modifier(trial_formula, d, "trt", c("age", "bmi"), "clinic", split = "clinic", ...)
  expect_error(run(d, breaks = "60"), "`breaks` must be different numbers", fixed = TRUE)
  expect_error(run(transform(d, bmi = round(bmi / 10))), "`bmi` has too few different values")
  expect_error(run(transform(d, bmi = ifelse(seq_along(bmi) %% 6 > 0, 0, bmi))), "`bmi` has too few different values")
  d$weight <- rnorm(nrow(d))
  expect_error(run(d, adjust = ~ log(weight)), "logarithm of a negative number")
  expect_error(run(d, adjust = ~ nonsense(weight)), "cannot be computed")
  for (name in c("age", "y")) {
    infinite <- d
    infinite[[name]][3] <- Inf
    expect_error(run(infinite), paste0("Infinite values in: ", name))
  }
})

test_that("formulas and data that the second model is not made for stop", {
  d <- trial()
  design <- function(formula) study_design(formula, d, "trt", "clinic")
  for (formula in list(y ~ bart(trt + age) + (1 | clinic), y ~ bart(trt + age) + (1 + trt || clinic),
                       y ~ bart(trt + age) + (0 + trt | clinic), y ~ bart(trt + age) + (1 + trt | site),
                       y ~ bart(trt + age) + (1 + trt | clinic) + (1 | site), y ~ bart(trt + age),
                       y ~ bart(trt + age) + (1 + trt + age | clinic))) {
    expect_error(design(formula), "must be (1 + trt | clinic), and the only one", fixed = TRUE)
  }
  expect_error(design(y ~ trt + age), "one bart() term", fixed = TRUE)
  expect_error(design(y ~ bart(trt + age) + offset(bmi) + (1 + trt | clinic)), "offset()", fixed = TRUE)
  expect_equal(design(y ~ bart(trt + age) + bmi + (trt | clinic)),
               list(outcome = "y", predictors = c("trt", "age"), outside = "bmi", visits = FALSE, yes_no = FALSE))
  expect_equal(design(y ~ bart(. - id - clinic) + (1 + trt | clinic))$predictors, c("trt", "age", "bmi", "site"))

  adjust <- function(formula) adjust_terms(formula, design(y ~ bart(trt + age + bmi) + site + (1 + trt | clinic)),
                                           "trt", "age", "clinic")
  terms_of <- function(formula) attr(terms(adjust(formula)), "term.labels")
  expect_equal(terms_of(NULL), c("bmi", "site"))
  expect_equal(terms_of(~ age + bmi), "bmi")
  expect_equal(terms_of(~ 1), character())
  expect_equal(terms_of(~ log(bmi) * site), c("log(bmi)", "site", "log(bmi):site"))
  expect_error(adjust(~ bmi + log(age)), "Remove these terms from `adjust`: log(age)", fixed = TRUE)
  expect_error(adjust(~ age * bmi), "age:bmi", fixed = TRUE)
  expect_error(adjust(~ trt:bmi), "cannot use `trt`")
  expect_error(adjust(~ y), "cannot use `y`")
  expect_error(adjust(~ clinic), "cannot use `clinic`")
  expect_error(adjust(y ~ bmi), "without an outcome")
  expect_error(adjust(~ .), "instead of using a dot")

  numeric <- list(outcome = "y", visits = FALSE, yes_no = FALSE)
  check <- function(d, modifier = "age", patient = "id") check_study(d, numeric, "trt", modifier, "clinic", patient)
  expect_no_error(check(d))
  expect_error(check(transform(d, trt = trt + 1)), "0/1 column")
  expect_error(check(transform(d, y = as.character(y))), "numeric outcome")
  expect_error(check(transform(d, y = 2)), "`y` has only one value")
  expect_error(check(transform(d, y = 1 + (y > 3))), "Code a yes/no outcome as 0 and 1")
  expect_error(check(transform(d, trt = as.numeric(clinic) %% 2)), "must vary within groups")
  expect_error(check(transform(d, id = 1)), "add (1 | id) to the formula", fixed = TRUE)
  expect_error(check(d, "site"), "must be a number")
  expect_error(check(transform(d, age = as.numeric(clinic))), "characteristic of the patients")
})

test_that("refit_modifier() stops if the type of the outcome has changed", {
  skip_on_cran()
  d <- trial()
  binary <- transform(d, y = as.numeric(y > median(y)))
  for (keep in c(TRUE, FALSE)) {
    numeric_fit <- small_fit(data = d, keep_trees = keep)
    yes_no_fit <- small_fit(data = binary, keep_trees = keep)
    expect_error(refit_modifier(numeric_fit, binary, "trt", "age", "clinic"),
                 "fitted to a numeric outcome, but `y` is yes/no")
    expect_error(refit_modifier(yes_no_fit, d, "trt", "age", "clinic"),
                 "fitted to a yes/no outcome, but `y` is numeric")
    expect_equal(refit_modifier(yes_no_fit, binary, "trt", "age", "clinic")$status, "ok")
  }
  # a fit without a type cannot be checked
  numeric_fit$info$outcome_type <- NULL
  expect_equal(refit_modifier(numeric_fit, binary, "trt", "age", "clinic")$status, "ok")
})

test_that("a split never shares its units, uses both arms and leaves the random numbers alone", {
  d <- trial()
  first <- split_rows(d, "trt", "clinic", "clinic", 0.5, 1)
  expect_length(intersect(d$clinic[first], d$clinic[!first]), 0)
  expect_equal(length(unique(d$clinic[first])), 6)
  first <- split_rows(d, "trt", "clinic", "patient", 0.5, 1)
  counts <- table(d$clinic[first], d$trt[first])
  expect_true(all(abs(counts - table(d$clinic, d$trt) / 2) <= 0.5))
  expect_true(all(split_rows(d, "trt", "clinic", "none", 0.5, 1)))
  expect_error(split_rows(d[d$clinic %in% 1:5, ], "trt", "clinic", "clinic", 0.5, 1), "fewer than 3 groups")

  # an odd number of clinics is rounded up about as often as down
  odd <- d[d$clinic != 1, ]
  sizes <- vapply(1:200, function(s) length(unique(odd$clinic[split_rows(odd, "trt", "clinic", "clinic", 0.5, s)])), 1L)
  expect_setequal(sizes, 5:6)
  expect_true(abs(mean(sizes) - 5.5) < 0.15)

  set.seed(9)
  before <- random_state()
  same <- list(split_rows(d, "trt", "clinic", "clinic", 0.5, 7), split_rows(d, "trt", "clinic", "clinic", 0.5, 7))
  expect_identical(same[[1]], same[[2]])
  expect_identical(random_state(), before)
})

test_that("the outcomes that estimate have no influence on the choice", {
  skip_on_cran()
  d <- trial()
  for (split in c("clinic", "patient")) {
    set.seed(5)
    before <- random_state()
    r <- small_discovery(d, split)
    expect_identical(random_state(), before)
    first <- split_rows(d, "trt", "clinic", split, 0.5, 1)
    changed <- d
    changed$y[!first] <- rnorm(sum(!first))
    other <- small_discovery(changed, split)
    expect_equal(other$ranking, r$ranking)
    expect_false(isTRUE(all.equal(other$curve, r$curve)))
    # the curve is that of the other rows alone
    alone <- modifier_model(droplevels(d[!first, ]), study_design(trial_formula, d, "trt", "clinic"), "trt", r$modifier,
                            "clinic", NULL, reformulate(c(setdiff(c("age", "bmi"), r$modifier), "site")), 4, NULL)
    expect_equal(r$curve, alone$curve)
    expect_equal(r$provenance$discovery[["rows"]], sum(first))
    expect_equal(r$provenance$estimation[["rows"]], sum(!first))
    expect_equal(r$mode, split)
  }
})

test_that("intervals of the regions come from the estimating clinics, and need both arms", {
  skip_on_cran()
  d <- trial(720)
  d$clinic <- factor(rep(1:24, each = 30))
  run <- function(...) small_discovery(d, breaks = c(20, 50, 60, 70), ...)
  r <- run(interval = "regional")
  # the same from the design matrix of all fixed effects
  rows <- d[!split_rows(d, "trt", "clinic", "clinic", 0.5, 1), ]
  model <- direct_model(droplevels(rows))
  X <- function(arm) model.matrix(delete.response(terms(model, fixed.only = TRUE)), transform(rows, trt = arm))
  a <- X(1) - X(0)
  a <- sweep(a, 2, colMeans(a))
  region <- modifier_regions(rows$age, c(20, 50, 60, 70))
  a <- do.call(rbind, lapply(levels(region)[-1], function(l) colMeans(a[region == l, ])))
  estimate <- drop(a %*% lme4::fixef(model))
  se <- sqrt(rowSums((a %*% as.matrix(vcov(model))) * a))
  expect_equal(r$modifier, "age")
  expect_equal(r$regions$lower, c(NA, estimate - 1.96 * se), tolerance = 1e-4)
  expect_equal(r$regions$upper, c(NA, estimate + 1.96 * se), tolerance = 1e-4)
  expect_equal(r$interval$type, "regional")
  expect_output(print(r), "95% confidence intervals, each for the average of one region")
  expect_match(plot(r)$labels$subtitle, "Vertical lines: 95%")
  expect_no_warning(ggplot2::ggplot_build(plot(r)))

  # nothing else changes, and there are none by default
  without <- run()
  expect_equal(r$regions$change, without$regions$change)
  expect_equal(r$curve, without$curve)
  expect_false(any(c("lower", "upper") %in% names(without$regions)))
  expect_output(print(without), "No intervals: use `interval = \"regional\"`", fixed = TRUE)

  # none for a region with one arm, although it has an estimate
  design <- study_design(trial_formula, d, "trt", "clinic")
  one_arm <- modifier_model(transform(d, trt = ifelse(age > 75, 1, trt)), design, "trt", "age",
                            "clinic", NULL, ~ bmi, 4, c(45, 75), intervals = TRUE)$regions
  expect_equal(is.na(one_arm$lower), c(FALSE, FALSE, TRUE))
  expect_true(is.finite(one_arm$change[3]))
})

test_that("only the candidates are ranked, and the shares are among them", {
  skip_on_cran()
  d <- trial()
  r <- small_discovery(d, "none", candidates = c("bmi", "age"))
  fit <- small_fit(data = d, pairs_with = "trt", seed = 42)
  scores <- fit$scores[c("age : trt", "bmi : trt")]
  expect_setequal(r$ranking$modifier, c("age", "bmi"))
  expect_equal(r$ranking$mean, sort(unname(colMeans(scores)), decreasing = TRUE))
  shares <- c(age = mean(scores[[1]] > scores[[2]]), bmi = mean(scores[[2]] > scores[[1]]))
  expect_equal(r$ranking$first, unname(shares[r$ranking$modifier]))
  expect_equal(r$mode, "same")
  dot <- small_discovery(d, "none", candidates = c("bmi", "age"),
                         formula = y ~ bart(. - id - clinic) + (1 + trt | clinic))
  expect_equal(dot$ranking, r$ranking)
  expect_equal(dot$curve, r$curve)
  expect_equal(r$curve, refit_modifier(fit, d, "trt", r$modifier, "clinic")$curve)
})

test_that("without one leading candidate there is no curve, and no second choice", {
  skip_on_cran()
  d <- trial()
  original <- fit_interaction
  with_scores <- function(age, bmi) {
    local_mocked_bindings(fit_interaction = function(...) {
      fit <- original(...)
      fit$scores[["age : trt"]][] <- age
      fit$scores[["bmi : trt"]][] <- bmi
      fit
    }, modifier_model = function(...) stop("must not be called"))
    small_discovery(d)
  }
  r <- with_scores(0, 0)
  expect_equal(r$status, "no curve: no candidate has a score above 0")
  expect_null(r$modifier)
  expect_null(r$curve)
  expect_output(print(r), "No curve: no candidate")
  expect_output(print(summary(r)), "No curve: no candidate")
  expect_error(plot(r), "no curve to plot")
  expect_match(with_scores(0.2, 0.2)$status, "share the highest score: age, bmi")

  local_mocked_bindings(fit_interaction = function(...) stop("sampler broke"))
  r <- small_discovery(d)
  expect_equal(r$status, "no curve: the first model failed with the message: sampler broke")
  expect_output(print(r), "sampler broke")
})

test_that("a choice is clear only if the candidate ranks first in more than the limit of the draws", {
  skip_on_cran()
  ranking <- function(share) data.frame(modifier = c("age", "bmi"), first = c(share, 1 - share))
  expect_equal(judge_choice(ranking(clear_limit + 0.001), "age"), "clear")
  expect_equal(judge_choice(ranking(clear_limit), "age"), "unclear")
  expect_null(judge_choice(ranking(0.9)[1, ], "age"))
  expect_null(judge_choice(ranking(0.9), NULL))

  # the share belongs to the candidate with the highest average score, also if another one ranks first more often
  d <- trial()
  original <- fit_interaction
  with_share <- function(share, high = 1) {
    local_mocked_bindings(fit_interaction = function(...) {
      fit <- original(...)
      n <- nrow(fit$scores)
      wins <- seq_len(n) <= round(share * n)
      fit$scores[["age : trt"]][] <- ifelse(wins, high, 0)
      fit$scores[["bmi : trt"]][] <- ifelse(wins, 0, 0.1)
      fit
    })
    small_discovery(d)
  }
  r <- with_share(0.95)
  expect_equal(r$choice, "clear")
  expect_output(print(r), "choice is clear: `age` ranks first in 95 of 100 draws (95%), more than 80%", fixed = TRUE)
  expect_no_match(ggplot2::get_labs(plot(r))$subtitle, "Unclear")
  r <- with_share(0.3)
  expect_equal(r$modifier, "age")
  expect_equal(r$choice, "unclear")
  expect_output(print(r), "choice is UNCLEAR: `age` ranks first in 30 of 100 draws (30%), not more than 80%",
                fixed = TRUE)
  expect_match(ggplot2::get_labs(plot(r))$subtitle, "Unclear choice")
  # a result of an older version
  r$choice <- NULL
  expect_output(print(r), "UNCLEAR")

  # a share next to the limit is not shown as the limit
  shown <- function(share) choice_line(list(modifier = "age", ranking = ranking(share),
                                             provenance = list(split = "none"),
                                             diagnostics = list(first_model = list(chains = 4, draws = 1000))))
  expect_match(shown(clear_limit + 0.00025),
               "is clear: `age` ranks first in 3,201 of 4,000 draws (80.025%), more than 80%",
               fixed = TRUE)
  expect_match(shown(clear_limit - 0.00025), "UNCLEAR: `age` ranks first in 3,199 of 4,000 draws (79.975%)",
               fixed = TRUE)
  expect_match(shown(clear_limit), "UNCLEAR: `age` ranks first in 3,200 of 4,000 draws (80%), not more than 80%",
               fixed = TRUE)

  # ties: each candidate counts as first, and the printed line says how often the chosen one is alone
  scores <- data.frame(a = c(rep(1, 9), 2), b = 1)
  places <- count_places(scores, 1, 3)
  expect_equal(places$first, c(1, 0.9))
  expect_equal(unname(places$sole), c(0.1, 0))
  tied <- list(modifier = "a", ranking = data.frame(modifier = c("a", "b"), first = places$first, sole = places$sole),
               provenance = list(split = "none"), diagnostics = list(first_model = list(chains = 1, draws = 10)))
  expect_match(choice_line(tied), "first in 10 of 10 draws (100%)", fixed = TRUE)
  expect_match(choice_line(tied), "ranks first alone in 1 of 10 draws (10%)", fixed = TRUE)

  expect_output(print(small_discovery(d, candidates = "age")), "no choice")
  expect_null(small_discovery(d, candidates = "age")$choice)
  # the user chose
  r <- refit_modifier(small_fit(data = d), d, "trt", "age", "clinic")
  expect_null(r$choice)
  expect_output(print(r), "Some candidate ranks first")
})

test_that("the printed choice says how often another seed changed the label", {
  result <- function(share, type = "numeric", rows = 200) {
    about <- list(split = "none", yes_no = type == "yes_no", visits = type == "visits",
                  discovery = c(rows = rows, groups = 10))
    first <- list(settings = tested_settings, chains = 4, draws = 1000)
    if (type == "yes_no") first$settings$k <- NULL
    list(modifier = "a", ranking = data.frame(modifier = c("a", "b"), first = c(share, 1 - share)), provenance = about,
         diagnostics = list(first_model = first))
  }
  # steady up to 50%. Each class includes its upper end
  expect_null(seed_line(result(0.5)))
  expect_match(seed_line(result(0.50025)), "in 6% of the new fits .*a numeric outcome, and 50% to 70% first places")
  expect_match(seed_line(result(0.8)),
               "in 50% of .*true modifier among the candidates, a numeric outcome, and 78% to 80% first places")
  expect_match(seed_line(result(0.80025)), "in 41% of .* and 80% to 82% first places")
  expect_match(seed_line(result(0.82, "yes_no", 500)), "in 47% of .* a yes/no outcome, and 80% to 82%")
  expect_match(seed_line(result(1)), "in less than 1% of .* a numeric outcome, and more than 95%")
  expect_match(seed_line(result(1, "visits")), "in 13% of .* several visits, and more than 95%")
  # no rate without a test, and no line without a choice
  expect_match(seed_line(result(0.9, rows = 100)), "did not test how often")
  old <- result(0.9)
  old$diagnostics <- NULL
  expect_match(seed_line(old), "did not test how often")
  chosen_by_user <- result(0.9)
  chosen_by_user$provenance$split <- NULL
  expect_null(seed_line(chosen_by_user))
  one <- result(1)
  one$ranking <- one$ranking[1, ]
  expect_null(seed_line(one))
  expect_equal(nrow(label_changes), 9)
})

test_that("the printed choice says what it rests on", {
  skip_on_cran()
  d <- trial()
  # a single draw is never a clear choice without a warning
  one <- quiet(discover_modifier(trial_formula, d, "trt", c("age", "bmi"), "clinic", split = "none", n_trees = 10,
                                 chains = 1, warmup = 50, draws = 1, cores = 1))
  expect_output(print(one), "1 chain with 1 draw each")
  expect_output(print(one), "nothing shows if the choice is stable")
  expect_output(print(one), "NOT TESTED: .*`n_trees = 10`, `chains = 1`, `warmup = 50`, `draws = 1`")

  # divergent transitions are kept, also if the fit gave no warning
  original <- fit_interaction
  local_mocked_bindings(fit_interaction = function(...) {
    fit <- original(...)
    fit$info$divergent <- 7L
    fit$info$warnings <- character()
    fit
  })
  r <- small_discovery(d)
  first <- r$diagnostics$first_model
  expect_equal(first$divergent, 7)
  expect_equal(first$settings$n_trees, 10)
  expect_equal(c(first$chains, first$draws), c(2, 50))
  expect_equal(mean(first$by_chain), r$ranking$first[match(r$modifier, r$ranking$modifier)])
  expect_output(print(r), "Divergent transitions: 7 of 100 draws")
  expect_output(print(r), "fewer than 200 patients who choose, fewer than 10 groups that choose")

  # the settings and sizes of the simulation give no such line
  tested <- r
  tested$diagnostics$first_model$settings <- as.list(formals(original))[names(first$settings)]  # the defaults
  tested$provenance$discovery <- c(rows = 200, patients = 200, groups = 10)
  expect_length(untested(tested), 0)
  expect_no_match(evidence_lines(tested), "NOT TESTED")
  tested$diagnostics$first_model$settings$k <- 2
  expect_length(untested(tested), 0)
  # yes/no outcomes were tested with at least 500 patients
  tested$provenance$yes_no <- TRUE
  expect_equal(untested(tested), c("`k = 2`", "fewer than 500 patients who choose"))

  # without the package posterior, there is no R-hat
  r$ranking$rhat <- NULL
  expect_output(print(r), "R-hat is not available")

  # a result of version 0.8 has no `choice` and no record of the first model. print() and plot() still agree
  r$ranking$first <- c(0.6, 0.4)
  r$choice <- r$diagnostics$first_model <- NULL
  expect_output(print(r), "UNCLEAR")
  expect_output(print(r), "older version")
  expect_match(ggplot2::get_labs(plot(r))$subtitle, "Unclear choice")
})

test_that("discover_modifier() stops on arguments that do not fit", {
  d <- trial()
  run <- function(..., split = "clinic", candidates = "age", data = d) {
    discover_modifier(trial_formula, data, "trt", candidates, "clinic", split = split, ...)
  }
  expect_error(discover_modifier(trial_formula, d, "trt", "age", "clinic"), "Choose `split`")
  expect_error(run(split = "half"), "Choose `split`")
  expect_error(run(interval = "pointwise"), "wrong near jumps")
  expect_error(run(interval = "regional", split = "patient"), "needs `split = \"clinic\"`", fixed = TRUE)
  expect_error(run(interval = "regional", split = "none"), "needs `split = \"clinic\"`", fixed = TRUE)
  expect_error(run(interval = "regional"), "at least 10 groups with both arms .* there are 6")
  # 12 clinics estimate, but 3 of them have only one arm
  one_arm <- trial(720)
  one_arm$clinic <- factor(rep(1:24, each = 30))
  estimate <- !split_rows(one_arm, "trt", "clinic", "clinic", 0.5, 1)
  one_arm$trt[one_arm$clinic %in% unique(one_arm$clinic[estimate])[1:3]] <- 1
  expect_error(small_discovery(one_arm, interval = "regional"), "there are 9")
  expect_error(run(candidates = c("age", "trt")), "without the treatment")
  expect_error(run(candidates = c("age", "id")), "predictors in bart()", fixed = TRUE)
  expect_error(run(candidates = "site"), "must be a number")
  expect_error(run(proportion = 1), "proportion")
  expect_error(run(seed = 3), "Unknown argument: seed")
  expect_error(run(adjust = ~ weight), "no column: weight")
  expect_error(run(adjust = ~ trt), "cannot use `trt`")
  expect_error(refit_modifier(list(), d, "trt", "age", "clinic"), "result of fit_interaction()", fixed = TRUE)
})

test_that("the plot shows the numbers of the result", {
  skip_on_cran()
  r <- small_discovery()
  p <- plot(r)
  expect_equal(ggplot2::layer_data(p, 2)$y, r$curve$change[r$curve$supported])
  labels <- ggplot2::get_labs(p)
  expect_match(labels$subtitle, "Split by group: other groups chose the modifier")
  expect_match(labels$subtitle, "No intervals")
  expect_output(print(r), "Chosen in 180 patients in 6 groups")
  expect_output(print(summary(r)), "Second model converged: yes")
})

# 1 to 4 visits for each patient of trial(), with `week` as a predictor that changes between visits
visits_trial <- function(n = 240) {
  d <- trial(n)
  set.seed(8)
  rows <- d[rep(seq_len(nrow(d)), sample(4, nrow(d), TRUE)), ]
  rows$week <- rnorm(nrow(rows))
  rows$y <- rows$y + rows$week + rnorm(nrow(rows))
  rows[sample(nrow(rows)), ]
}
visits_formula <- y ~ bart(trt + age + bmi + site + week) + (1 + trt | clinic) + (1 | id)

test_that("with several visits, the model has a patient term and each patient counts once", {
  skip_on_cran()
  d <- visits_trial()
  r <- refit_modifier(small_fit(visits_formula, d), d, "trt", "age", "clinic", "id")
  model <- direct_model(d, y ~ trt * splines::ns(age, 4) + bmi + site + week + (1 + trt | clinic) + (1 | id))
  once <- d[!duplicated(d$id), ]
  each <- effect(model, once)
  region <- modifier_regions(once$age)
  expect_equal(r$average_effect, mean(each), tolerance = 1e-5)
  expect_equal(r$regions$change, as.vector(tapply(each - mean(each), region, mean)), tolerance = 1e-5)
  expect_equal(r$regions$mean_value, as.vector(tapply(once$age, region, mean)))
  expect_equal(r$regions$region, levels(region))
  expect_equal(r$regions$patients, as.vector(table(region)))
  expect_equal(sum(r$histogram$rows_0 + r$histogram$rows_1), nrow(once))
  expect_equal(r$provenance$estimation, c(rows = nrow(d), patients = 240, groups = 12))
  expect_match(r$provenance$second_model, "+ (1 + trt | clinic) + (1 | id)", fixed = TRUE)
  expect_output(print(r), "patients_0")
  # an empty text is an identifier like any other
  empty <- d
  empty$id <- ifelse(d$id == 1, "", d$id)
  design <- study_design(visits_formula, d, "trt", "clinic", "id")
  expect_equal(modifier_model(empty, design, "trt", "age", "clinic", "id", ~ bmi + site + week, 4, NULL)$regions$change,
               r$regions$change, tolerance = 1e-5)
  # a result that was saved with 0.7.0
  old <- r
  old$provenance$visits <- NULL
  old$provenance$estimation <- c(rows = 240, groups = 12)
  expect_output(print(old), "Estimated in 240 patients in 12 groups")
  expect_output(print(r), paste("240 patients with", nrow(d), "rows in 12 groups"))
})

test_that("a split keeps the visits of a patient together, and intervals use the patient term", {
  skip_on_cran()
  d <- visits_trial()
  for (split in c("clinic", "patient")) {
    first <- split_rows(d, "trt", "clinic", split, 0.5, 1, "id")
    expect_true(all(tapply(first, d$id, function(x) length(unique(x))) == 1))
    # the same patients as if each had one row
    once <- !duplicated(d$id)
    expect_equal(first[once], split_rows(d[once, ], "trt", "clinic", split, 0.5, 1))
  }
  # 24 clinics with about 20 patients
  d <- visits_trial(480)
  d$clinic <- factor(paste(d$clinic, d$id %% 2))
  run <- function(...) {
    discover_modifier(visits_formula, d, "trt", "age", "clinic", "id", split = "clinic", n_trees = 10,
                      chains = 2, warmup = 50, draws = 50, cores = 1, breaks = c(50, 60, 70), ...)
  }
  r <- quiet(run(interval = "regional"))
  rows <- droplevels(d[!split_rows(d, "trt", "clinic", "clinic", 0.5, 1, "id"), ])
  model <- direct_model(rows, y ~ trt * splines::ns(age, 4) + bmi + site + week + (1 + trt | clinic) + (1 | id))
  once <- rows[!duplicated(rows$id), ]
  basis <- predict(splines::ns(rows$age, 4), once$age)
  g <- grep("^trt:", names(lme4::fixef(model)))
  means <- do.call(rbind, lapply(split(seq_len(nrow(once)), modifier_regions(once$age, c(50, 60, 70))),
                                 function(i) colMeans(basis[i, , drop = FALSE])))
  a <- sweep(means, 2, colMeans(basis))
  se <- unname(sqrt(rowSums((a %*% as.matrix(vcov(model))[g, g]) * a)))
  expect_equal(r$modifier, "age")
  expect_equal((r$regions$upper - r$regions$lower) / 2, 1.96 * se, tolerance = 1e-3)
})

test_that("intervals need enough patients per group", {
  skip_on_cran()
  # 24 clinics with 10 patients on average, and several visits
  d <- visits_trial()
  d$clinic <- factor(paste(d$clinic, d$id %% 2))
  expect_error(small_discovery(d, formula = visits_formula, patient = "id", interval = "regional"),
               "at least 15 patients per group on average in the part that estimates the curve. Here, there are")
  # one row per patient, 24 clinics with 8 or 9 patients
  d <- trial(204)
  d$clinic <- factor(rep(1:24, each = 9)[seq_len(nrow(d))])
  capture.output(warned <- capture_warnings(
    discover_modifier(trial_formula, d, "trt", "age", "clinic", split = "clinic", interval = "regional", n_trees = 10,
                      chains = 2, warmup = 50, draws = 50, cores = 1)))
  expect_true(any(grepl("The intervals rest on only [89].* patients per group on average", warned)))
})

test_that("visits stop if something changes within patients that must not, or the formula does not fit", {
  d <- visits_trial()
  design <- study_design(visits_formula, d, "trt", "clinic", "id")
  expect_true(design$visits)
  expect_error(study_design(visits_formula, d, "trt", "clinic"), "the only one apart from (1 | patient)", fixed = TRUE)
  expect_error(study_design(y ~ bart(trt + age) + (1 + trt | clinic) + (1 + trt | id), d, "trt", "clinic", "id"),
               "the only one apart from")
  check <- function(d, modifier = "age") check_study(d, design, "trt", modifier, "clinic", "id")
  expect_no_error(check(d))
  expect_error(check(d, "week"), "`week` changes between the rows of a patient")
  expect_error(check(transform(d, trt = rep(0:1, length.out = nrow(d)))), "`trt` changes")
  expect_error(check(transform(d, clinic = factor(rep(1:12, length.out = nrow(d))))), "`clinic` changes")
  expect_error(check(d[!duplicated(d$id), ]), "Remove (1 | id)", fixed = TRUE)
  expect_error(check_study(d[!duplicated(d$id), ], design, "trt", "age", "clinic", "id", "one part"),
               "No patient has several rows in one part")
  expect_error(study_design(y ~ bart(. - clinic) + (1 + trt | clinic) + (1 | id), d, "trt", "clinic", "id"),
               "`id` identifies the patients")
})

test_that("a yes/no outcome gives risk differences without intervals", {
  skip_on_cran()
  d <- trial(720)
  d$clinic <- factor(rep(1:24, each = 30))
  d$y <- as.numeric(d$y > 3.5)
  r <- refit_modifier(small_fit(data = d), d, "trt", "age", "clinic", "id")
  model <- direct_model(d)
  each <- effect(model, d)
  expect_equal(r$average_effect, mean(each), tolerance = 1e-5)
  expect_equal(r$regions$change, as.vector(tapply(each - mean(each), modifier_regions(d$age), mean)), tolerance = 1e-5)
  expect_equal(r$provenance$estimation, c(rows = 720, patients = 720, groups = 24, events = sum(d$y)))
  expect_output(print(r), "compared with the average risk difference of")
  expect_output(print(r), paste("720 patients in 24 groups,", sum(d$y), "with the event"))
  # TRUE and FALSE are the same as 1 and 0
  yes <- transform(d, y = y == 1)
  expect_equal(modifier_model(yes, study_design(trial_formula, yes, "trt", "clinic"), "trt", "age", "clinic", NULL,
                              ~ bmi + site, 4, NULL)$curve, r$curve)

  expect_output(print(small_discovery(d)), "No intervals: they were not reliable for yes/no outcomes")
  expect_error(small_discovery(d, interval = "regional"), "no intervals for yes/no outcomes")
  expect_error(small_discovery(d, "patient", interval = "regional"), "no intervals for yes/no outcomes")
})

test_that("yes/no outcomes with several visits, or without events in one part, stop", {
  d <- visits_trial()
  d$y <- as.numeric(d$y > 3)
  design <- study_design(visits_formula, d, "trt", "clinic", "id")
  expect_true(design$yes_no)
  expect_error(check_study(d, design, "trt", "age", "clinic", "id"), "several visits per patient are not tested")
  design <- study_design(trial_formula, d, "trt", "clinic", "id")
  expect_error(check_study(d, design, "trt", "age", "clinic", "id"), "several visits per patient are not tested")
  d <- trial()
  first <- split_rows(d, "trt", "clinic", "clinic", 0.5, 1)
  d$y <- as.numeric(d$y > 3 & first)
  expect_error(small_discovery(d), "only one value in the part that estimates the curve")
})
