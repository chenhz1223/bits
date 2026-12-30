# Study C of the v0.6 plan: does bits still find a modifier, and draw it equally well, when a second one is present?
#
# Usage: Rscript two_modifiers.R <first dataset> <last dataset> <processes>
# The design and the four rules were fixed on December 30, 2026, before any fit. summarize_two_modifiers.R applies them.
# Each fit is saved in results_two_modifiers/, so a run that was stopped continues where it was.
#
# The data are those of reliability.R with 1,000 patients in 20 clinics and a U-shape in z (strength 0.35). With two
# modifiers, a threshold in x2 (strength 0.35) is added to the treatment effect. Everything else, also the noise, is the
# same, so the versions with one and two modifiers can be compared within each dataset. Predictor correlation 0 or 0.6.
# All fits use bits 0.5.0 with its defaults, (1 + trt | clinic) and seed 1.
source("reliability.R")
stopifnot(packageVersion("bits") == "0.5.0")

groups <- c(1, 2)  # correlation 0 and 0.6
group_rho <- c(0, 0.6)
pair_z <- "z : trt"
pair_x2 <- "x2 : trt"

simulate_two <- function(group, dataset, modifiers, seed_base = 5000000) {
  s <- settings[settings$part == "B" & settings$shape == "ushape" & settings$strength == 0.35 & settings$per_clinic == 50 &
                  settings$rho == group_rho[group], ]
  stopifnot(nrow(s) == 1)
  sim <- simulate(s, seed_base + 1000 * group + dataset)
  d <- sim$data
  second <- if (modifiers == 2) 0.35 * shapes$threshold(d$x2) / shape_sd[["threshold"]] else rep(0, nrow(d))
  d$y <- d$y + second * d$trt
  list(data = d, z = sim$change, x2 = second)
}

# Size, correlation and coverage of a centered curve, rows x draws
judge <- function(v, truth) {
  v <- sweep(v, 2, colMeans(v))
  truth <- truth - mean(truth)
  ends <- apply(v, 1, stats::quantile, c(0.025, 0.975), names = FALSE)
  estimate <- rowMeans(v)
  outside <- pmax(ends[1, ] - truth, truth - ends[2, ], 0)
  list(row = c(size = if (stats::sd(truth) == 0) NA else stats::cov(estimate, truth) / stats::var(truth),
               correlation = if (stats::sd(truth) == 0) NA else if (stats::sd(estimate) == 0) 0 else stats::cor(estimate, truth),
               rmse = sqrt(mean((estimate - truth)^2)), covered = mean(outside == 0),
               width = mean(ends[2, ] - ends[1, ]), interval_score = mean(ends[2, ] - ends[1, ] + 40 * outside)),
       points = cbind(truth, estimate, lower = ends[1, ], upper = ends[2, ]))
}

# The average of the centered direct difference in each region of a modifier, within each draw, against the true average.
# Limits at -2, -1, 1 and 2 standard deviations of the rows, as in version 0.6
region_averages <- function(v, truth, by, name) {
  v <- sweep(v, 2, colMeans(v))
  truth <- truth - mean(truth)
  region <- cut((by - mean(by)) / stats::sd(by), c(-Inf, -2, -1, 1, 2, Inf), c("below -2", "-2 to -1", "-1 to 1", "1 to 2", "above 2"))
  do.call(rbind, lapply(levels(region), function(r) {
    i <- which(region == r)
    if (!length(i)) return(NULL)
    m <- colMeans(v[i, , drop = FALSE])
    ends <- stats::quantile(m, c(0.025, 0.975), names = FALSE)
    data.frame(modifier = name, region = r, rows = length(i), truth = mean(truth[i]), estimate = mean(m), lower = ends[1], upper = ends[2])
  }))
}

one_fit <- function(group, dataset, modifiers, seed_base = 5000000) {
  file <- sprintf("results_two_modifiers/%d_%03d_m%d.rds", group, dataset, modifiers)
  if (file.exists(file)) return("done before")
  sim <- simulate_two(group, dataset, modifiers, seed_base)
  d <- sim$data
  started <- Sys.time()
  out <- tryCatch({
    formula <- stats::as.formula(paste("y ~ bart(", paste(predictors, collapse = " + "), ") + (1 + trt | clinic)"))
    time <- system.time(utils::capture.output(fitted <- with_warnings(fit_interaction(formula, d, cores = 1, seed = 1))))[["elapsed"]]
    fit <- fitted$value
    scores <- as.matrix(fit$scores)
    stopifnot(ncol(scores) == 45, nrow(scores) == 4000, c(pair_z, pair_x2) %in% colnames(scores))
    real <- if (modifiers == 2) c(pair_z, pair_x2) else pair_z
    average <- colMeans(scores)
    best <- apply(scores, 1, max)
    first <- colMeans(scores == best & best > 0)
    place <- rank(-average, ties.method = "max")
    wrong <- !names(average) %in% real
    row <- data.frame(group, rho = group_rho[group], dataset, modifiers, seconds = time,
                      place_z = place[[pair_z]], place_x2 = place[[pair_x2]], first_z = first[[pair_z]], first_x2 = first[[pair_x2]],
                      top = names(average)[which.max(average)], top_first = first[[which.max(average)]],
                      wrong_most = max(first[wrong]), wrong_pair = names(first)[wrong][which.max(first[wrong])],
                      change_sd = stats::sd(sim$z + sim$x2))
    scale <- rep(fit$scale, each = nrow(scores) / length(fit$scale))
    numbers <- bits:::predictor_numbers(fit$predictors)
    shap <- function(name) {
      v <- bits:::pair_values(fit$trees, fit$X, match(c(name, "trt"), names(fit$predictors)), numbers)
      judge(2 * sweep(v, 2, scale, "*") / (d$trt - mean(d$trt)), sim[[name]])
    }
    curves <- list(z = shap("z"), x2 = shap("x2"))
    g <- direct(fit$trees$posterior_sample, fit$trees$var, fit$trees$value, matrix(as.double(fit$X), nrow(fit$X)), nrow(scores),
                which(colnames(fit$X) == "trt"), c(0, 1), 1L, scale)
    total <- sim$z + sim$x2
    curves$direct <- judge(g, total)
    integer_scores <- round(scores * 1e5)
    storage.mode(integer_scores) <- "integer"  # divide by 100000
    list(row = row, curves = lapply(curves, function(x) x$row), points = lapply(curves, function(x) signif(x$points, 5)),
         rows = d[c("z", "x2", "trt", "clinic")],
         averages = rbind(region_averages(g, total, d$z, "z"), region_averages(g, total, d$x2, "x2")),
         details = pair_details(scores, length(fit$scale)), scores = integer_scores, trees = unclass(tree_summary(fit)),
         info = fit$info, settings = fit$settings, warnings = fitted$warnings)
  }, error = function(e) paste("FAILED:", conditionMessage(e)))
  result <- list(group = group, dataset = dataset, modifiers = modifiers, seed = seed_base + 1000 * group + dataset,
                 checksum = sum(d$y), noise_checksum = sum(d$y - sim$x2 * d$trt), out = out, versions = versions(),
                 started = started, finished = Sys.time())
  saveRDS(result, paste0(file, ".part"))
  file.rename(paste0(file, ".part"), file)
  if (is.character(out)) out else "finished"
}

if (sys.nframe() == 0) {
  use <- as.integer(commandArgs(TRUE))
  seed_base <- as.numeric(Sys.getenv("TEST_SEED_BASE", 5000000))  # only tests change this
  dir.create("results_two_modifiers", showWarnings = FALSE)
  dir.create("compiled", showWarnings = FALSE)
  Rcpp::sourceCpp("direct.cpp", cacheDir = "compiled")
  jobs <- expand.grid(modifiers = 1:2, group = groups, dataset = use[1]:use[2])
  out <- parallel::mclapply(seq_len(nrow(jobs)), function(i) one_fit(jobs$group[i], jobs$dataset[i], jobs$modifiers[i], seed_base),
                            mc.cores = use[3], mc.preschedule = FALSE)
  print(table(vapply(out, function(x) if (is.character(x) && !inherits(x, "try-error")) x else paste("CRASHED:", x[1]), "")))
}
