# Applies the rules of Study A to results_k/. Usage: Rscript summarize_k_study.R
#
# Rules, fixed on December 30, 2026, before the run. They compare k = 1 with k = 2 on the same
# datasets, 100 in each signal setting. k = 3 is only described. k = 1 passes if all five hold. Values are not rounded first.
# 1. Curves: the mean gain in size is at least 0.10 in at least 2 of the 3 U settings (32, 36, 40), and in each of them the
#    mean of |size - 1| rises by at most 0.05.
# 2. False findings: in each setting without a modifier (57, 58), at most 10% of 200 datasets have some pair first in more
#    than half of the draws. We chose 200 instead of 100 on December 30, before the run.
# 3. Ranking: in each signal setting, the share of datasets with the real pair alone in first place falls by at most 5 points.
# 4. Coverage: in each signal setting, the mean coverage of the SHAP intervals falls by at most 5 points.
# 5. Control: in setting 39, the median SHAP size stays within 0.80 to 1.25.
# If k = 2 itself breaks a limit, that is reported and the limit stays. If failed fits could change a verdict, it is
# inconclusive. "Uncertain" means that the 95% interval contains the limit.
source("reliability.R")
files <- list.files("results_k", "[.]rds$", full.names = TRUE)
fits <- lapply(files, readRDS)
failed <- vapply(fits, function(f) is.character(f$out), NA)
cat(length(fits), "of 2400 fits,", sum(failed), "failed\n")
if (any(failed)) print(table(vapply(fits[failed], function(f) paste(f$setting$setting, "k", f$k, f$out), "")))
fits <- fits[!failed]
region_names <- c("low tail", "low shoulder", "center", "high shoulder", "high tail")
region <- function(z) cut(z, c(-Inf, -2, -1, 1, 2, Inf), region_names)
rows <- do.call(rbind, lapply(fits, function(f) {
  o <- f$out
  curve <- function(x, name) { if (is.null(x)) x <- setNames(rep(NA_real_, 6), c("size", "correlation", "rmse", "covered", "width", "interval_score"))
    setNames(as.data.frame(t(x)), paste0(name, names(x))) }
  real <- o$details$pairs[o$details$pairs$pair == "z : trt", ]
  data.frame(o$rank, curve(o$shap, ""), curve(o$direct, "direct_"), rhat = real$rhat, ess = real$ess_bulk,
             divergent = o$info$divergent, treatment_first = o$treatment_rank$real_place == 1,
             treatment_majority = o$treatment_rank$most_first > 0.5, checksum = f$checksum)
}))
rows$found <- rows$real_place == 1
rows$majority <- rows$most_first > 0.5
write.csv(rows, "k_study_fits.csv", row.names = FALSE)

# the data must be those of the plan, and k = 2 must repeat the study
if (file.exists("analysis/v0.6/bits_v0.6_k_design.csv")) {
  plan <- read.csv("analysis/v0.6/bits_v0.6_k_design.csv")
  m <- merge(rows, plan[c("setting", "dataset", "k", "sum_y")], by = c("setting", "dataset", "k"))
  cat("same data as in the plan:", sum(abs(m$checksum - m$sum_y) < 1e-7), "of", nrow(plan), "\n")
}
if (dir.exists("results")) {
  two <- rows[rows$k == 2, ]
  same <- vapply(seq_len(nrow(two)), function(i) {
    b <- readRDS(sprintf("results/%02d_%03d.rds", two$setting[i], two$dataset[i]))$bits$slope[1, ]
    isTRUE(all.equal(c(b$most_first, b$real_score), c(two$most_first[i], two$real_score[i]))) &&
      (is.na(two$size[i]) || isTRUE(all.equal(c(b$size, b$covered), c(two$size[i], two$covered[i]))))
  }, NA)
  cat("k = 2 fits equal to the study's:", sum(same), "of", length(same), "\n")
}

wilson <- function(x, n) { z <- qnorm(0.975); p <- x / n; (p + z^2 / (2 * n) + c(-1, 1) * z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / (1 + z^2 / n) }
paired <- function(x) c(mean(x), mean(x) + c(-1, 1) * qt(0.975, length(x) - 1) * sd(x) / sqrt(length(x)))
# change of a share on the same datasets, with the Bonett-Price interval
share_change <- function(a, b) { n <- length(a); up <- (sum(!a & b) + 1) / (n + 2); down <- (sum(a & !b) + 1) / (n + 2)
  c(mean(b) - mean(a), up - down + c(-1, 1) * qnorm(0.975) * sqrt((up + down - (up - down)^2) / (n + 2))) }

options(width = 220)
describe <- function(g) data.frame(setting = g$setting[1], k = g$k[1], fits = nrow(g), size = mean(g$size), median_size = median(g$size),
  size_error = mean(abs(g$size - 1)), correlation = median(g$correlation), rmse = mean(g$rmse), covered = mean(g$covered),
  width = mean(g$width), interval_score = mean(g$interval_score), direct_size = mean(g$direct_size), direct_covered = mean(g$direct_covered),
  direct_width = mean(g$direct_width), found = mean(g$found), majority = mean(g$majority), real_majority = mean(g$real_first > 0.5),
  treatment_first = mean(g$treatment_first), treatment_majority = mean(g$treatment_majority), rhat = median(g$rhat, na.rm = TRUE),
  rhat_over_1.1 = mean(g$rhat > 1.1, na.rm = TRUE), ess = median(g$ess, na.rm = TRUE),
  divergent_fits = mean(g$divergent > 0), seconds = mean(g$seconds))
all_settings <- do.call(rbind, lapply(split(rows, list(rows$k, rows$setting), drop = TRUE), describe))
write.csv(all_settings, "k_study_settings.csv", row.names = FALSE)
print(all_settings, digits = 3, row.names = FALSE)

# by region of the modifier: average over datasets, for the known real pair
regions <- do.call(rbind, lapply(fits, function(f) if (!is.null(f$out$points)) {
  p <- as.data.frame(f$out$points)
  do.call(rbind, lapply(split(p, region(p$z)), function(q) if (nrow(q)) data.frame(setting = f$setting$setting, k = f$k,
    region = as.character(region(q$z[1])), rows = nrow(q), truth = mean(q$truth), shap = mean(q$shap.estimate), direct = mean(q$direct.estimate),
    rmse = sqrt(mean((q$shap.estimate - q$truth)^2)),
    covered = mean(q$shap.lower <= q$truth & q$truth <= q$shap.upper), direct_covered = mean(q$direct.lower <= q$truth & q$truth <= q$direct.upper))))
}))
regions$region <- factor(regions$region, region_names)
by_region <- aggregate(cbind(rows, truth, shap, direct, rmse, covered, direct_covered) ~ region + k + setting, regions, mean)
write.csv(by_region, "k_study_regions.csv", row.names = FALSE)
cat("\nBy region of the modifier (limits -2, -1, 1, 2):\n")
print(by_region, digits = 3, row.names = FALSE)

changes <- do.call(rbind, lapply(c(1, 3), function(k) do.call(rbind, lapply(c(32, 36, 40, 39), function(s) {
  m <- merge(rows[rows$setting == s & rows$k == 2, ], rows[rows$setting == s & rows$k == k, ], by = "dataset", suffixes = c("_a", "_b"))
  one <- function(name, x) setNames(data.frame(t(x)), paste0(name, c("", "_low", "_high")))
  data.frame(k, setting = s, pairs = nrow(m), one("size", paired(m$size_b - m$size_a)), one("error", paired(abs(m$size_b - 1) - abs(m$size_a - 1))),
             one("found", share_change(m$found_a, m$found_b)), one("covered", paired(m$covered_b - m$covered_a)))
}))))
write.csv(changes, "k_study_changes.csv", row.names = FALSE)
cat("\nChange against k = 2, same datasets:\n")
print(changes, digits = 3, row.names = FALSE)

false <- do.call(rbind, lapply(split(rows, list(rows$k, rows$setting), drop = TRUE), function(g) if (g$setting[1] %in% c(57, 58)) {
  w <- wilson(sum(g$majority), nrow(g)); data.frame(setting = g$setting[1], k = g$k[1], flags = sum(g$majority), datasets = nrow(g), low = w[1], high = w[2]) }))
write.csv(false, "k_study_false_findings.csv", row.names = FALSE)
cat("\nFalse findings:\n"); print(false, digits = 3, row.names = FALSE)

verdict <- function(name, holds, uncertain) cat(name, ": ", if (isTRUE(holds)) "holds" else "does not hold", if (uncertain) " (uncertain)", "\n", sep = "")
crosses <- function(low, high, limit) any(low < limit & limit < high)
one <- changes[changes$k == 1, ]
u <- one[one$setting %in% c(32, 36, 40), ]
null <- false[false$k == 1, ]
set.seed(1)
control <- rows$size[rows$setting == 39 & rows$k == 1]
boot <- quantile(replicate(10000, median(sample(control, replace = TRUE))), c(0.025, 0.975), names = FALSE)
rules <- c(sum(u$size >= 0.10) >= 2 && all(u$error <= 0.05), nrow(null) == 2 && all(null$flags / null$datasets <= 0.10),
           all(one$found >= -0.05 - 1e-9), all(one$covered >= -0.05), median(control) >= 0.80 && median(control) <= 1.25)
cat("\nRules for k = 1 against k = 2\n")
verdict("1. Curves", rules[1], crosses(u$size_low, u$size_high, 0.10) || crosses(u$error_low, u$error_high, 0.05))
verdict("2. False findings", rules[2], crosses(null$low, null$high, 0.10))
verdict("3. Ranking", rules[3], crosses(one$found_low, one$found_high, -0.05))
verdict("4. Coverage", rules[4], crosses(one$covered_low, one$covered_high, -0.05))
verdict("5. Control", rules[5], crosses(boot[1], boot[2], 0.80) || crosses(boot[1], boot[2], 1.25))
cat("   median size in setting 39:", median(control), " 95% bootstrap interval:", boot, "\n")
cat("k = 2 in the settings without a modifier meets rule 2:", all(false$flags[false$k == 2] / false$datasets[false$k == 2] <= 0.10), "\n")
cat("k = 1 passes all five rules:", all(rules), "\n")
if (any(failed)) cat("Some fits failed: check whether they could change a verdict.\n")
