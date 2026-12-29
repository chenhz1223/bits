# Applies the rules to the datasets in results/. Usage: Rscript summarize_reliability.R
#
# Rules fixed on December 28, 2026, before any results. Each is checked in each setting where it applies. A
# failed fit counts as "not found" and "no false finding", and is reported.
# 1. Few false findings: without a real modifier, some pair ranks first in more than half of the draws in at most 10% of
#    the datasets.
# 2. Finds the modifier: the real pair ranks first by average score in at least 80% of the datasets.
# 3. Right shape: the median correlation between the estimated and the true curve is at least 0.9.
# 4. Right size: the median size of the curve is 0.8 to 1.25 times the truth.
# 5. Intervals: on average, the 95% intervals contain at least 90% of the points of the true curve.
# 6. Clinic differences need the longer group term: in Part A without a real modifier, (1 + trt | clinic) meets rule 1 and
#    (1 | clinic) does not.
# 7. The interventional score is worth adding: averaged over the correlated settings of Part B, it ranks the real pair
#    first at least 5 percentage points more often than the current score on the same draws, and false findings (rule 1,
#    in the correlated settings without a modifier) rise by at most 2 points.
files <- list.files("results", "[.]rds$", full.names = TRUE)
jobs <- lapply(files, readRDS)
rows <- do.call(rbind, lapply(jobs, function(j) do.call(rbind, lapply(names(j$bits), function(m) {
  b <- j$bits[[m]]
  if (is.character(b)) {
    b <- data.frame(model = m, score = c("current", "current", "interventional"), draws = c("all", "tenth", "tenth"),
                    top = NA, top_first = NA, most_first = 0, real_place = Inf, real_first = 0, real_score = NA,
                    top_score = NA, real_low = NA, real_high = NA, correlation = NA, size = NA, covered = NA, seconds = NA,
                    failed = TRUE)
  } else b$failed <- FALSE
  data.frame(j$setting, dataset = j$dataset, b, row.names = NULL)
}))))
rows$confident <- rows$most_first > 0.5
rows$found <- rows$real_place == 1
rows$top3 <- rows$real_place <= 3
linear <- do.call(rbind, lapply(jobs, function(j) if (is.data.frame(j$linear)) data.frame(setting = j$setting$setting, j$linear)))
cat(length(jobs), "of 12400 datasets,", sum(rows$failed[rows$draws == "all"]), "failed fits,",
    sum(!vapply(jobs, function(j) is.data.frame(j$linear), NA)), "failed linear models\n")

key <- c("part", "setting", "shape", "strength", "clinics", "per_clinic", "slope_sd", "rho", "model")
table_for <- function(d) {
  groups <- split(d, d[c("model", "setting")], drop = TRUE)
  out <- do.call(rbind, lapply(groups, function(g) {
    real <- g$strength[1] > 0
    data.frame(g[1, key], datasets = nrow(g), failed = sum(g$failed), confident = mean(g$confident),
               confident_real = mean(g$confident & g$found), found = if (real) mean(g$found) else NA,
               top3 = if (real) mean(g$top3) else NA, correlation = stats::median(g$correlation, na.rm = TRUE),
               size = stats::median(g$size, na.rm = TRUE), covered = mean(g$covered, na.rm = TRUE),
               seconds = mean(g$seconds, na.rm = TRUE))
  }))
  out[order(out$setting, out$model), ]
}
main <- table_for(rows[rows$draws == "all", ])
for (kind in c("product", "curved")) {
  l <- linear[linear$kind == kind, ]
  main[[paste0("linear_", kind)]] <- ifelse(main$strength > 0, tapply(l$real_place == 1, l$setting, mean)[as.character(main$setting)], NA)
}
real <- main$strength > 0
main$rule1 <- ifelse(real, NA, main$confident <= 0.10)
main$rule2 <- ifelse(real, main$found >= 0.80, NA)
has_curve <- real & main$part != "C"
main$rule3 <- ifelse(has_curve, main$correlation >= 0.9, NA)
main$rule4 <- ifelse(has_curve, main$size >= 0.8 & main$size <= 1.25, NA)
main$rule5 <- ifelse(has_curve, main$covered >= 0.90, NA)
main[sapply(main, is.nan)] <- NA
write.csv(main, "summary_reliability.csv", row.names = FALSE)
options(width = 250)
print(main, digits = 2, row.names = FALSE)

cat("\nRule 6, Part A without a real modifier:\n")
a <- main[main$part == "A" & !real, ]
six <- merge(a[a$model == "level", c("setting", "clinics", "per_clinic", "slope_sd", "confident")],
             a[a$model == "slope", c("setting", "confident")], by = "setting", suffixes = c("_level", "_slope"))
six$rule6 <- six$confident_slope <= 0.10 & six$confident_level > 0.10
print(six, digits = 2, row.names = FALSE)

cat("\nRule 7, the two scores on the same draws:\n")
both <- do.call(rbind, lapply(c("current", "interventional"), function(s) {
  cbind(score = s, table_for(rows[rows$draws == "tenth" & rows$score == s, ]))
}))
write.csv(both[c("score", key, "datasets", "confident", "confident_real", "found", "top3")], "summary_two_scores.csv", row.names = FALSE)
b <- both[both$part == "B" & both$rho > 0, ]
found <- tapply(b$found[b$strength > 0], b$score[b$strength > 0], mean)
false <- tapply(b$confident[b$strength == 0], b$score[b$strength == 0], mean)
gain <- found[["interventional"]] - found[["current"]]
rise <- false[["interventional"]] - false[["current"]]
cat("real pair first:", round(found, 3), " false findings:", round(false, 3), " (current, interventional)\n")
# rounded, because shares such as 0.80 - 0.75 are not exactly 0.05 on a computer
cat("rule 7 holds:", round(gain, 8) >= 0.05 && round(rise, 8) <= 0.02, "\n")
