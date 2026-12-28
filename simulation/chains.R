# Do longer chains or more chains make the ranking of pairs more stable? And which check on one fit warns of an unstable
# ranking?
# Design and rules fixed on December 28, 2026, before any results. Every dataset is fitted twice with each setting, with
# different seeds. The main measure is the change in the ranking share: the share of draws in which a pair ranks first,
# compared between the two fits, and the largest change over all pairs. A setting is stable if this change is at most
# 0.10 in at least 90% of the datasets, with groups and without. The rules are applied in summarize_chains.R.
# Usage: Rscript simulation/chains.R <job> [<job> ...]. Each job is one dataset with one setting; finished jobs are
# skipped. run_chains.sh runs all of them. BITS_LIB is the folder with the installed version to test.
.libPaths(c(file.path(getwd(), Sys.getenv("BITS_LIB", ".simlib")), .libPaths()))
library(bits)
results <- Sys.getenv("BITS_RESULTS", "simulation/results_chains")

settings <- data.frame(setting = c("current", "longer", "more chains", "much longer", "many more chains"),
                       chains = c(4, 4, 10, 4, 40), warmup = c(1000, 2500, 1000, 10000, 1000),
                       draws = c(1000, 2500, 1000, 10000, 1000), datasets = c(20, 20, 20, 10, 10))
kinds <- data.frame(kind = c("none", "weak", "moderate", "correlated", "curved"), b = c(0, 0.25, 0.5, 0.5, 0.5))
data_sets <- merge(merge(data.frame(rep = 1:20), kinds, by = NULL), data.frame(groups = c(TRUE, FALSE)), by = NULL)
data_sets$dataset <- seq_len(nrow(data_sets))
jobs <- merge(data_sets, settings, by = NULL)
jobs <- jobs[jobs$rep <= jobs$datasets, ]
jobs <- jobs[order(jobs$rep, jobs$dataset, jobs$chains * jobs$draws), ]  # an unfinished run is still balanced

# 200 rows, 10 predictors and 10 groups. Only x3 and x4 interact. The effects are those of make_data() in study.R
make_data <- function(kind, b, groups, dataset) {
  set.seed(7000000 + dataset)  # not used by the earlier simulations
  x <- matrix(rnorm(2000), 200, dimnames = list(NULL, paste0("x", 1:10)))
  if (kind == "correlated") x <- sqrt(0.6) * rnorm(200) + sqrt(0.4) * x  # every pair correlated at 0.6
  d <- data.frame(x, g = factor(rep(1:10, 20)))
  own <- if (kind == "curved") 1.5 * d$x1^2 + 2 * sin(2 * d$x2) else d$x1 + d$x2
  d$y <- own + b * d$x3 * d$x4 + (if (groups) rnorm(10)[d$g] else 0) + rnorm(200)
  d
}

# split R-hat: each chain is cut into halves, and the spread between the halves is compared with the spread inside them
rhat <- function(x, chains) {
  x <- matrix(x, ncol = 2 * chains)
  between <- nrow(x) * var(colMeans(x))
  within <- mean(apply(x, 2, var))
  if (within == 0) return(if (between == 0) 1 else Inf)
  sqrt(((nrow(x) - 1) / nrow(x) * within + between / nrow(x)) / within)
}

# what is kept of one fit: the ranking table and the three checks for its top pair
one_fit <- function(formula, data, s, seed) {
  time <- system.time(capture.output(
    fit <- suppressWarnings(fit_interaction(formula, data, chains = s$chains, warmup = s$warmup, draws = s$draws,
                                            cores = 2, seed = seed))))
  ranking <- summary(fit)
  top <- ranking$pair[1]
  scores <- as.matrix(fit$scores)
  chain <- rep(seq_len(s$chains), each = s$draws)
  best <- apply(scores, 1, max)
  first <- tapply(scores[, top] == best & best > 0, chain, mean)  # ranking share of the top pair in each chain
  tops <- vapply(split(seq_along(chain), chain), function(rows) names(which.max(colMeans(scores[rows, ]))), "")
  list(ranking = ranking, rhat = rhat(scores[, top], s$chains), agree = mean(tops == top),
       share_range = max(first) - min(first), seconds = time[["elapsed"]])
}

run <- function(j) {
  s <- jobs[j, ]
  out <- sprintf("%s/job_%03d.rds", results, j)
  if (file.exists(out)) return(invisible())
  d <- make_data(s$kind, s$b, s$groups, s$dataset)
  x <- paste0("x", 1:10, collapse = " + ")
  formula <- as.formula(if (s$groups) paste("y ~ bart(", x, ") + (1 | g)") else paste("y ~", x))
  # seeds far apart, so that no two fits share a chain
  fits <- tryCatch(lapply(c(1, 501), function(k) one_fit(formula, d, s, 1000 * s$dataset + k)),
                   error = function(e) conditionMessage(e))
  saveRDS(list(job = data.frame(job = j, s), fits = fits), paste0(out, ".tmp"))
  file.rename(paste0(out, ".tmp"), out)
}

if (!interactive()) {
  dir.create(results, showWarnings = FALSE, recursive = TRUE)
  for (j in as.integer(commandArgs(TRUE))) run(j)
}
