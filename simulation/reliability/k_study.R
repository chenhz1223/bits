# Study A of the v0.6 plan: does weaker shrinkage of the leaves (k = 1) make the curves less flat, and at what cost?
#
# Usage: Rscript k_study.R <first dataset> <last dataset> <datasets without a modifier> <processes>
# The design and rules were fixed on December 30, 2026. summarize_k_study.R applies the rules, fixed before the run.
# Each fit is saved in results_k/, so a run that was stopped continues where it was.
#
# Data, generator and first seed are those of reliability.R. All fits use bits 0.5.0, (1 + trt | clinic), 50 trees,
# base 0.95, power 2, 4 chains with 1,000 warmup and 1,000 draws, all 45 pairs, and differ only in k. k = 2 is the default.
source("reliability.R")
stopifnot(packageVersion("bits") == "0.5.0")

signal_settings <- c(32, 36, 40, 39)  # strong U (400 patients), weak and strong U (1,000), strong threshold (1,000)
null_settings <- c(57, 58)            # no modifier, 400 and 1,000 patients
k_values <- c(2, 1, 3)

# Size, correlation and coverage of a centered curve, rows x draws
judge <- function(v, truth) {
  v <- sweep(v, 2, colMeans(v))
  ends <- apply(v, 1, stats::quantile, c(0.025, 0.975), names = FALSE)
  estimate <- rowMeans(v)
  outside <- pmax(ends[1, ] - truth, truth - ends[2, ], 0)
  list(row = c(size = stats::cov(estimate, truth) / stats::var(truth),
               correlation = if (stats::sd(estimate) == 0) 0 else stats::cor(estimate, truth),
               rmse = sqrt(mean((estimate - truth)^2)), covered = mean(ends[1, ] <= truth & truth <= ends[2, ]),
               width = mean(ends[2, ] - ends[1, ]), interval_score = mean(ends[2, ] - ends[1, ] + 40 * outside)),
       points = cbind(estimate, lower = ends[1, ], upper = ends[2, ]))
}

one_fit <- function(setting, dataset, k, seed_base = 3000000) {
  file <- sprintf("results_k/%02d_%03d_k%d.rds", setting, dataset, k)
  if (file.exists(file)) return("done before")
  s <- settings[setting, ]
  sim <- simulate(s, seed = seed_base + 1000 * setting + dataset)
  d <- sim$data
  real <- "z : trt"
  started <- Sys.time()
  out <- tryCatch({
    formula <- stats::as.formula(paste("y ~ bart(", paste(predictors, collapse = " + "), ") + (1 + trt | clinic)"))
    time <- system.time(utils::capture.output(fitted <- with_warnings(
      fit_interaction(formula, d, power = 2, base = 0.95, n_trees = 50, chains = 4, warmup = 1000, draws = 1000, cores = 1,
                      seed = 1, k = k))))[["elapsed"]]
    fit <- fitted$value
    scores <- as.matrix(fit$scores)
    stopifnot(ncol(scores) == 45, nrow(scores) == 4000, real %in% colnames(scores))
    details <- pair_details(scores, 4)
    treatment <- grepl("\\btrt\\b", colnames(scores))
    shap <- contrast <- points <- NULL
    if (s$strength > 0) {
      truth <- sim$change - mean(sim$change)
      factor <- rep(fit$scale, each = 1000)
      v <- bits:::pair_values(fit$trees, fit$X, match(c("z", "trt"), names(fit$predictors)), bits:::predictor_numbers(fit$predictors))
      v <- 2 * sweep(v, 2, factor, "*") / (d$trt - mean(d$trt))
      shap <- judge(v, truth)
      g <- direct(fit$trees$posterior_sample, fit$trees$var, fit$trees$value, matrix(as.double(fit$X), nrow(fit$X)), 4000L,
                  which(colnames(fit$X) == "trt"), c(0, 1), 1L, factor)
      contrast <- judge(g, truth)
      points <- as.matrix(data.frame(z = d$z, trt = d$trt, clinic = as.integer(d$clinic), truth, shap = shap$points,
                                     direct = contrast$points))
    }
    list(rank = data.frame(setting, dataset, k, seconds = time, ranking(scores, real)),
         treatment_rank = ranking(scores[, treatment], real), shap = shap$row, direct = contrast$row, points = points,
         details = details, trees = unclass(tree_summary(fit)), info = fit$info, warnings = fitted$warnings)
  }, error = function(e) paste("FAILED:", conditionMessage(e)))
  result <- list(setting = s, dataset = dataset, k = k, checksum = sum(d$y), out = out, versions = versions(),
                 started = started, finished = Sys.time())
  saveRDS(result, paste0(file, ".part"))
  file.rename(paste0(file, ".part"), file)
  if (is.character(out)) out else "finished"
}

k_jobs <- function(first, last, last_null) {
  jobs <- expand.grid(k = k_values, setting = c(signal_settings, null_settings), dataset = first:max(last, last_null))
  jobs[jobs$dataset <= ifelse(jobs$setting %in% null_settings, last_null, last), ]
}

if (sys.nframe() == 0) {
  use <- as.integer(commandArgs(TRUE))
  seed_base <- as.numeric(Sys.getenv("TEST_SEED_BASE", 3000000))  # only tests change this
  dir.create("results_k", showWarnings = FALSE)
  dir.create("compiled", showWarnings = FALSE)
  Rcpp::sourceCpp("direct.cpp", cacheDir = "compiled")
  jobs <- k_jobs(use[1], use[2], use[3])
  out <- parallel::mclapply(seq_len(nrow(jobs)), function(i) one_fit(jobs$setting[i], jobs$dataset[i], jobs$k[i], seed_base),
                            mc.cores = use[4], mc.preschedule = FALSE)
  print(table(vapply(out, function(x) if (is.character(x) && !inherits(x, "try-error")) x else paste("CRASHED:", x[1]), "")))
}
