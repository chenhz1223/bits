# Abandoned after 6 fits on December 27, 2026, and replaced by tree_depth.R, which uses new datasets. Its results are not used.
# Small follow-up: do BART's usual deeper trees (base = 0.95, power = 2) find the pair better than the defaults of bits
# (base = 0.5, power = 2.5)? It reuses 20 datasets from each of 4 settings of the main study, so the default results
# already exist and only the deeper trees need fitting. Exploratory: planned after the main results were seen.
# Usage, from the project folder, 2 at a time to limit heat:
#   caffeinate -i Rscript simulation/deeper_trees.R 1 & caffeinate -i Rscript simulation/deeper_trees.R 2
worker <- as.integer(commandArgs(TRUE)[1])
source("simulation/study.R")   # with one argument, this only loads the settings and functions
dir.create("simulation/results_deeper", showWarnings = FALSE)
todo <- which(jobs$setting %in% c(1, 3, 10, 12) & jobs$rep %in% 6:25)   # datasets 1 to 5 were the trial
for (j in todo[seq_along(todo) %% 2 == worker %% 2]) {
  out <- sprintf("simulation/results_deeper/job_%04d.rds", j)
  if (file.exists(out)) next
  s <- jobs[j, ]
  old <- readRDS(sprintf("simulation/results/job_%04d.rds", j))$row
  sim <- make_data(s$case, s$n, s$b, s$rep)
  stopifnot(old$setting == s$setting, old$rep == s$rep, identical(old$truth, sim$truth))   # same dataset as before
  start <- Sys.time()
  f <- as.formula(paste("y ~ bart(", paste0("x", 1:10, collapse = " + "), ") + (1 | g)"))
  capture.output(scores <- suppressWarnings(calc.interaction(f, sim$data, power = 2, base = 0.95)))
  m <- colMeans(scores); q <- quantile(scores[["x4 : x3"]], c(0.025, 0.975))
  saveRDS(list(row = data.frame(s, job = j, truth = sim$truth, score = m[["x4 : x3"]], low = q[[1]], high = q[[2]],
    rank = rank(-m)[["x4 : x3"]], highest = max(m), top = names(which.max(m)),
    seconds = as.numeric(Sys.time() - start, units = "secs")), means = m), out)
}
