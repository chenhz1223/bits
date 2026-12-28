# Simulation study for calc.interaction(): when does it rank a real interaction first, and when does it fail?
# First run (December 27, 2026): commit 9fbf18f, with the defaults of that time, power = 2.5 and base = 0.5, scored in
# Python. Results in simulation/results/ and summary.csv.
# Second run (December 28, 2026): commit eabf95a, with the new defaults power = 2 and base = 0.95, scored in C++. Same
# datasets, same rule, planned before any of its results: each setting is also compared with the first run, dataset by
# dataset. The new defaults were chosen on other datasets (tree_depth.R). Results in simulation/results_new_defaults/ and
# summary_new_defaults.csv. BITS_LIB and BITS_RESULTS choose the installed version and the folder; see run.sh.
# Usage: Rscript simulation/study.R <first job> <last job>. Each job is one dataset; finished jobs are skipped.
# Design fixed on December 27, 2026, before any results. A setting "works" if the real pair ranks first in at least 80 of
# 100 datasets. We first set 90 of 100. After a trial of 5 datasets per setting, and before the full results, we changed
# it to 80. We report both. Since the first run, only this comment and the two BITS_ settings have changed.
.libPaths(c(file.path(getwd(), Sys.getenv("BITS_LIB", ".simlib")), .libPaths()))
if (file.exists(".venv/bin/python")) Sys.setenv(RETICULATE_PYTHON = file.path(getwd(), ".venv/bin/python"))
library(bits)
results <- Sys.getenv("BITS_RESULTS", "simulation/results")

settings <- rbind(
  expand.grid(b = c(0, 0.25, 0.5, 1), n = c(200, 500), case = "main", stringsAsFactors = FALSE),
  expand.grid(b = c(0, 0.5), n = 200, case = c("correlated", "curved", "step", "small groups", "x3 by group", "no groups"),
              stringsAsFactors = FALSE))
settings$setting <- seq_len(nrow(settings))
# ordered by dataset, so that jobs 1 to 100 are the trial: 5 datasets for each of the 20 settings
jobs <- merge(data.frame(rep = 1:100), settings, by = NULL)
jobs <- jobs[order(jobs$rep, jobs$setting), ]

make_data <- function(case, n, b, rep) {
  # the same seed for every b, so settings that differ only in b share their predictors and noise
  set.seed(rep + 1000 * match(case, unique(settings$case)) + 100000 * (n == 500))
  p <- 10
  n_groups <- if (case == "small groups") 40 else 10
  x <- matrix(rnorm(n * p), n, dimnames = list(NULL, paste0("x", 1:p)))
  g <- rep(seq_len(n_groups), length.out = n)
  a <- rnorm(n_groups)
  noise <- rnorm(n)
  if (case == "correlated") x <- sqrt(0.6) * rnorm(n) + sqrt(0.4) * x      # every pair correlated at 0.6
  if (case == "x3 by group") x[, "x3"] <- (a[g] + x[, "x3"]) / sqrt(2)     # x3 carries the group effect
  x1 <- x[, "x1"]; x2 <- x[, "x2"]; x3 <- x[, "x3"]; x4 <- x[, "x4"]
  own <- if (case == "curved") 1.5 * x1^2 + 2 * sin(2 * x2) else x1 + x2
  if (case == "step") {
    # effect of size 4 * b when x3 and x4 are both above 0. Its interaction part has the same sd as b * x3 * x4.
    # With b = 0, the separate effects of x3 and x4 that a step of b = 0.5 brings are kept, without the interaction
    h3 <- x3 > 0; h4 <- x4 > 0
    joint <- if (b > 0) 4 * b * h3 * h4 else h3 + h4
    centered <- 4 * b * (h3 - mean(h3)) * (h4 - mean(h4))
  } else {
    joint <- b * x3 * x4
    centered <- b * (x3 - mean(x3)) * (x4 - mean(x4))
  }
  d <- data.frame(x, g = factor(g))
  d$y <- own + joint + (if (case == "no groups") 0 else a[g]) + noise
  # SHAP gives each variable half of the interaction. With correlated predictors the true value depends on the definition
  list(data = d, truth = if (case == "correlated") NA else mean(abs(centered)) / 2)
}

# the comparison: a linear (mixed) model with all 45 products, ranked by absolute t value
linear_rank <- function(d, groups) {
  terms <- paste0("(", paste0("x", 1:10, collapse = "+"), ")^2")
  fit <- if (groups) suppressMessages(suppressWarnings(lme4::lmer(as.formula(paste("y ~", terms, "+ (1 | g)")), d)))
         else lm(as.formula(paste("y ~", terms)), d)
  t <- abs(coef(summary(fit))[, "t value"])
  t <- t[grepl(":", names(t))]
  c(rank = unname(rank(-t)["x3:x4"]), t = unname(t["x3:x4"]))
}

run <- function(j) {
  s <- jobs[j, ]
  out <- sprintf("%s/job_%04d.rds", results, j)
  if (file.exists(out)) return(invisible())
  sim <- make_data(s$case, s$n, s$b, s$rep)
  x <- paste0("x", 1:10, collapse = " + ")
  f <- as.formula(if (s$case == "no groups") paste("y ~", x) else paste("y ~ bart(", x, ") + (1 | g)"))
  start <- Sys.time()
  res <- tryCatch({
    capture.output(scores <- suppressWarnings(calc.interaction(f, sim$data)))
    m <- colMeans(scores)
    q <- quantile(scores[["x4 : x3"]], c(0.025, 0.975))
    false <- m[names(m) != "x4 : x3"]
    lin <- linear_rank(sim$data, s$case != "no groups")
    list(row = data.frame(s, job = j, truth = sim$truth, score = m[["x4 : x3"]], low = q[[1]], high = q[[2]],
                          rank = rank(-m)[["x4 : x3"]], top_false = max(false), top_false_pair = names(which.max(false)),
                          linear_rank = lin[["rank"]], linear_t = lin[["t"]], error = NA_character_),
         means = m)
  }, error = function(e) list(row = data.frame(s, job = j, error = conditionMessage(e)), means = NULL))
  res$row$seconds <- as.numeric(Sys.time() - start, units = "secs")
  saveRDS(res, paste0(out, ".tmp")); file.rename(paste0(out, ".tmp"), out)
}

if (!interactive() && length(commandArgs(TRUE)) == 2) {
  a <- as.integer(commandArgs(TRUE))
  for (j in a[1]:min(a[2], nrow(jobs))) run(j)
}
