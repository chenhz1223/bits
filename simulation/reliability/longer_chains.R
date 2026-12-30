# Do longer chains fix the flat curves and the intervals? Follow-up of reliability.R.
#
# Usage: Rscript longer_chains.R <first dataset> <last dataset> <processes>. We run datasets 1 to 40 of 5 settings.
# Copy this file, reliability.R and direct.cpp to a folder of their own and run it there.
# Each fit is saved in results_longer_chains/, so a run that was stopped continues where it was.
# summarize_longer_chains.R applies the rules, which were fixed before the run.
#
# The datasets, the model and the first seed are those of the study. Each dataset is fitted in three ways, all with 50 trees:
#   default: 4 chains, 1,000 warmup and 1,000 draws      (must repeat the study's fit exactly)
#   long:    4 chains, 10,000 warmup and 10,000 draws
#   many:    40 chains, 1,000 warmup and 1,000 draws
# Curves and their intervals use 4,000 draws in all three: every draw of "default" and every 10th of the others.
source("reliability.R")

use_settings <- c(32, 36, 40, 27, 39)  # strong U (400 patients), weak and strong U (1,000), weak threshold (400), strong (1,000)
arms <- list(default = c(4, 1000, 1000), long = c(4, 10000, 10000), many = c(40, 1000, 1000))

# Size, correlation and coverage of a centered curve, rows x draws, and the average curve of each chain
judge <- function(v, truth, chains) {
  v <- sweep(v, 2, colMeans(v))
  ends <- apply(v, 1, stats::quantile, c(0.025, 0.975), names = FALSE)
  estimate <- rowMeans(v)
  chain <- rep(seq_len(chains), each = ncol(v) / chains)
  by_chain <- vapply(seq_len(chains), function(k) rowMeans(v[, chain == k, drop = FALSE]), estimate)
  size <- function(e) stats::cov(e, truth) / stats::var(truth)
  list(row = c(size = size(estimate), correlation = if (stats::sd(estimate) == 0) 0 else stats::cor(estimate, truth),
               covered = mean(ends[1, ] <= truth & truth <= ends[2, ]), width = mean(ends[2, ] - ends[1, ]),
               size_between_chains = stats::sd(apply(by_chain, 2, size))),
       points = signif(cbind(truth, estimate, lower = ends[1, ], upper = ends[2, ]), 5), by_chain = signif(by_chain, 5))
}

one_fit <- function(setting, dataset, arm, seed_base = 3000000) {
  file <- sprintf("results_longer_chains/%02d_%03d_%s.rds", setting, dataset, arm)
  if (file.exists(file)) return("done before")
  s <- settings[setting, ]
  sim <- simulate(s, seed = seed_base + 1000 * setting + dataset)
  d <- sim$data
  o <- arms[[arm]]
  started <- Sys.time()
  out <- tryCatch({
    formula <- stats::as.formula(paste("y ~ bart(", paste(predictors, collapse = " + "), ") + (1 + trt | clinic)"))
    time <- system.time(utils::capture.output(fitted <- with_warnings(
      fit_interaction(formula, d, chains = o[1], warmup = o[2], draws = o[3], cores = 1, seed = 1))))[["elapsed"]]
    fit <- fitted$value
    scores <- as.matrix(fit$scores)
    thin <- o[1] * o[3] / 4000
    kept <- fit$trees[fit$trees$posterior_sample %% thin == 0, ]
    kept$posterior_sample <- as.integer(kept$posterior_sample %/% thin)
    factor <- rep(fit$scale, each = 4000 / o[1])
    X <- matrix(as.double(fit$X), nrow(fit$X))
    truth <- sim$change - mean(sim$change)
    v <- bits:::pair_values(kept, fit$X, match(c("z", "trt"), names(fit$predictors)), bits:::predictor_numbers(fit$predictors))
    v <- 2 * sweep(v, 2, factor, "*") / (d$trt - mean(d$trt))
    shap <- judge(v, truth, o[1])
    g <- direct(kept$posterior_sample, kept$var, kept$value, X, 4000L, which(colnames(fit$X) == "trt"), c(0, 1), 1L, factor)
    contrast <- judge(g, truth, o[1])
    details <- pair_details(scores, o[1])
    real <- details$pairs[details$pairs$pair == "z : trt", ]
    list(row = data.frame(setting, dataset, arm, seconds = time, t(shap$row), direct = t(contrast$row), found = real$place == 1,
                          first = real$first, rhat = real$rhat, ess = real$ess_bulk),
         shap = shap[-1], direct = contrast[-1], details = details, warnings = fitted$warnings,
         scores = round(scores[seq_len(nrow(scores)) %% thin == 0, ] * 1e5))
  }, error = function(e) paste("FAILED:", conditionMessage(e)))
  result <- list(setting = s, dataset = dataset, arm = arm, checksum = sum(d$y), out = out, versions = versions(),
                 started = started, finished = Sys.time())
  saveRDS(result, paste0(file, ".part"))
  file.rename(paste0(file, ".part"), file)
  if (is.character(out)) out else "finished"
}

if (sys.nframe() == 0) {
  use <- as.integer(commandArgs(TRUE))
  seed_base <- as.numeric(Sys.getenv("TEST_SEED_BASE", 3000000))  # only tests change this
  dir.create("results_longer_chains", showWarnings = FALSE)
  dir.create("compiled", showWarnings = FALSE)
  Rcpp::sourceCpp("direct.cpp", cacheDir = "compiled")
  jobs <- expand.grid(arm = c("many", "long", "default"), setting = c(40, 39, 36, 32, 27), dataset = use[1]:use[2],
                      stringsAsFactors = FALSE)
  out <- parallel::mclapply(seq_len(nrow(jobs)), function(i) one_fit(jobs$setting[i], jobs$dataset[i], jobs$arm[i], seed_base),
                            mc.cores = use[3], mc.preschedule = FALSE)
  print(table(vapply(out, function(x) if (is.character(x) && !inherits(x, "try-error")) x else paste("CRASHED:", x[1]), "")))
}
