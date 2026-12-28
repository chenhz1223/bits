# Summarizes a results folder into one row per setting. First run: Rscript simulation/summarize.R
# Second run: Rscript simulation/summarize.R simulation/results_new_defaults simulation/summary_new_defaults.csv
# Rule: a setting works if the real pair ranks first in at least 80 of 100 datasets. We first set 90 of 100. After a
# trial of 5 datasets per setting, and before the full results, we changed it to 80. Both are shown.
args <- commandArgs(TRUE)
if (length(args) == 0) args <- c("simulation/results", "simulation/summary.csv")
files <- list.files(args[1], "^job_.*rds$", full.names = TRUE)
all <- lapply(files, readRDS)
failed <- vapply(all, function(z) !is.na(z$row$error), logical(1))
cat("datasets:", length(all), " failed fits:", sum(failed), "\n")
stopifnot(length(all) == 2000, !any(failed), !anyNA(unlist(lapply(all, `[[`, "means"))),
          all(vapply(all, function(z) length(z$means), 1L) == 45))
r <- do.call(rbind, lapply(all, `[[`, "row"))
stopifnot(all(table(r$setting) == 100), !anyDuplicated(r$job))
r$highest <- vapply(all, function(z) max(z$means), 1)     # highest of all 45 pairs

range95 <- function(k) round(100 * binom.test(k, 100)$conf.int)
one <- function(z) {
  real <- z$b[1] > 0
  first <- sum(z$rank == 1); lin <- sum(z$linear_rank == 1); ci <- range95(first); li <- range95(lin)
  # highest score with b = 0 in the same case and size: how large a score can get with no interaction
  null <- r$highest[r$case == z$case[1] & r$n == z$n[1] & r$b == 0]
  data.frame(setting = z$setting[1], case = z$case[1], rows = z$n[1], b = z$b[1],
    first = if (real) first else NA, first_low = if (real) ci[1] else NA, first_high = if (real) ci[2] else NA,
    pass80 = if (real) first >= 80 else NA, pass90 = if (real) first >= 90 else NA,
    linear_first = if (real) lin else NA, linear_low = if (real) li[1] else NA, linear_high = if (real) li[2] else NA,
    only_bits = if (real) sum(z$rank == 1 & z$linear_rank != 1) else NA,
    only_linear = if (real) sum(z$rank != 1 & z$linear_rank == 1) else NA,
    mean_score = mean(z$score), true_score = mean(z$truth), size_ratio = if (real) mean(z$score) / mean(z$truth) else NA,
    interval_covers = if (anyNA(z$truth)) NA else sum(z$low <= z$truth & z$truth <= z$high),
    null_highest_median = median(null), null_highest_95 = unname(quantile(null, 0.95)),
    above_null_95 = if (real) sum(z$score > quantile(null, 0.95)) else NA)
}
s <- do.call(rbind, lapply(split(r, r$setting), one))
write.csv(s, args[2], row.names = FALSE)
options(width = 200); print(format(s, digits = 2), row.names = FALSE)
