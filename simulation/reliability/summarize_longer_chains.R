# Applies the rules to results_longer_chains/. Usage: Rscript summarize_longer_chains.R
#
# Rules fixed on December 29, 2026, before the run. "Change" is the average over datasets of long minus default, for the
# same dataset, in one setting. Its 95% interval is a paired t interval.
# 1. Short chains are a main cause of flat curves: the size changes by at least +0.10 in at least 2 of the 3 U settings.
# 2. Short chains are not the cause: the upper end of the 95% interval for the change in size is below 0.10 in all 5 settings.
#    If neither 1 nor 2 holds, the answer is "unclear".
# 3. Longer chains repair the intervals (per setting): coverage changes by at least +5 points and reaches 90% on average.
# 4. The score shows what the model learned: the median absolute difference in size between the SHAP curve and the direct
#    difference between the treatments is at most 0.05, in every setting and way of fitting.
# Failed fits are reported, and their datasets are left out of the comparison.
files <- list.files("results_longer_chains", "[.]rds$", full.names = TRUE)
fits <- lapply(files, readRDS)
failed <- vapply(fits, function(f) is.character(f$out), NA)
cat(length(fits), "of 600 fits,", sum(failed), "failed\n")
rows <- do.call(rbind, lapply(fits[!failed], function(f) f$out$row))
write.csv(rows, "longer_chains_fits.csv", row.names = FALSE)

# the default fits must be those of the study
if (dir.exists("results")) {
  same <- vapply(which(rows$arm == "default"), function(i) {
    old <- sprintf("results/%02d_%03d.rds", rows$setting[i], rows$dataset[i])
    if (!file.exists(old)) return(NA)
    b <- readRDS(old)$bits$slope
    isTRUE(all.equal(b$size[1], rows$size[i])) && isTRUE(all.equal(b$covered[1], rows$covered[i]))
  }, NA)
  cat("default fits equal to the study's:", sum(same, na.rm = TRUE), "of", length(same), "\n")
}

options(width = 200)
groups <- split(rows, list(factor(rows$arm, c("default", "long", "many")), rows$setting), drop = TRUE)
table_of <- do.call(rbind, lapply(groups, function(g) data.frame(
  setting = g$setting[1], arm = g$arm[1], fits = nrow(g), size = median(g$size), mean_size = mean(g$size),
  correlation = median(g$correlation), covered = mean(g$covered), width = median(g$width), between_chains = median(g$size_between_chains),
  direct_size = median(g$direct.size), direct_correlation = median(g$direct.correlation), direct_covered = mean(g$direct.covered),
  direct_width = median(g$direct.width), score_minus_direct = median(abs(g$size - g$direct.size)), found = mean(g$found),
  majority = mean(g$first > 0.5), rhat = median(g$rhat, na.rm = TRUE), rhat_over_1.1 = mean(g$rhat > 1.1, na.rm = TRUE),
  ess = median(g$ess, na.rm = TRUE), seconds = mean(g$seconds))))
write.csv(table_of, "longer_chains_settings.csv", row.names = FALSE)
print(table_of, digits = 3, row.names = FALSE)

changes <- do.call(rbind, lapply(c("long", "many"), function(arm) do.call(rbind, lapply(unique(rows$setting), function(k) {
  m <- merge(rows[rows$setting == k & rows$arm == "default", ], rows[rows$setting == k & rows$arm == arm, ], by = "dataset", suffixes = c("_a", "_b"))
  one <- function(what) { x <- m[[paste0(what, "_b")]] - m[[paste0(what, "_a")]]; h <- qt(0.975, length(x) - 1) * sd(x) / sqrt(length(x)); c(mean(x), mean(x) - h, mean(x) + h) }
  size <- one("size"); covered <- one("covered"); direct <- one("direct.covered")
  data.frame(arm, setting = k, pairs = nrow(m), size = size[1], size_low = size[2], size_high = size[3], covered = covered[1],
             covered_low = covered[2], covered_high = covered[3], direct_covered = direct[1], covered_after = mean(m$covered_b))
}))))
write.csv(changes, "longer_chains_changes.csv", row.names = FALSE)
cat("\nChange against the default, same datasets:\n")
print(changes, digits = 3, row.names = FALSE)
l <- changes[changes$arm == "long", ]
one <- sum(round(l$size[l$setting %in% c(32, 36, 40)], 8) >= 0.10) >= 2
two <- nrow(l) == 5 && all(l$size_high < 0.10)
cat("\nRule 1, short chains are a main cause:", one, "\nRule 2, short chains are not the cause:", two, "\n")
if (!one && !two) cat("Answer: unclear\n")
cat("Rule 3, longer chains repair the intervals:", paste0(l$setting, " ", round(l$covered, 8) >= 0.05 & l$covered_after >= 0.90, collapse = ", "), "\n")
cat("Rule 4, the score shows what the model learned:", all(table_of$score_minus_direct <= 0.05), "\n")
