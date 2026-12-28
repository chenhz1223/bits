# Follow-up: the default trees of bits (base = 0.5, power = 2.5) against BART's usual deeper trees (base = 0.95, power = 2)
# Planned on December 27, 2026, after the main results and before any of these results. Both versions are fitted to the
# same 100 new datasets in each of 5 settings, numbered 101 to 200, so none were used in the main study.
# Compared: how often the real pair ranks first (paired), score / true score, how often the 95% interval contains the
# true score, and, with no interaction, the highest score and how often x1 and x2 come first.
# Usage: Rscript simulation/tree_depth.R <first dataset> <last dataset>. Finished fits are skipped.
range <- as.integer(commandArgs(TRUE))
local({ commandArgs <- function(...) character(0); source("simulation/study.R", local = TRUE)
        for (n in c("settings", "make_data")) assign(n, get(n), envir = globalenv()) })
f <- as.formula(paste("y ~ bart(", paste0("x", 1:10, collapse = " + "), ") + (1 | g)"))
trees <- list(default = c(power = 2.5, base = 0.5), deeper = c(power = 2, base = 0.95))
for (rep in range[1]:range[2]) for (k in c(1, 3, 10, 11, 12)) for (v in names(trees)) {
  out <- sprintf("simulation/results_depth/s%02d_r%03d_%s.rds", k, rep, v)
  if (file.exists(out)) next
  s <- settings[k, ]
  start <- Sys.time()
  res <- tryCatch({
    sim <- make_data(s$case, s$n, s$b, rep)
    capture.output(scores <- suppressWarnings(
      calc.interaction(f, sim$data, power = trees[[v]][["power"]], base = trees[[v]][["base"]])))
    m <- colMeans(scores); q <- quantile(scores[["x4 : x3"]], c(0.025, 0.975))
    list(row = data.frame(s, rep = rep, trees = v, truth = sim$truth, score = m[["x4 : x3"]], low = q[[1]], high = q[[2]],
      rank = rank(-m)[["x4 : x3"]], highest = max(m), top = names(which.max(m)), error = NA_character_), means = m)
  }, error = function(e) list(row = data.frame(s, rep = rep, trees = v, error = conditionMessage(e)), means = NULL))
  res$row$seconds <- as.numeric(Sys.time() - start, units = "secs")
  saveRDS(res, paste0(out, ".tmp")); file.rename(paste0(out, ".tmp"), out)
}
