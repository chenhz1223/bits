# Applies the rules to results/, and writes summary_outcomes.csv. Usage: Rscript summarize_outcomes.R
#
# The rules, fixed on December 29, 2026, before the run. Every share is a share of the 100 datasets of a setting. A rule
# holds in a setting if its limit is on the right side of the whole 95% interval of the share, fails if it is on the wrong
# side, and is unclear if the limit is inside the interval.
# 1. Few false findings: without an interaction, some pair ranks first in more than half of the draws in at most 10%.
#    Judged for Part D, and for Part E with (1 | patient).
# 2. Found: with an interaction, the real pair has the highest average score in at least 80%.
# 3. Leaving out (1 | patient) is worth a warning: averaged over the 4 settings of Part E without an interaction, the share
#    of rule 1 is at least 10 points higher without the term than with it, and the 95% interval of the difference is above 0.
files <- list.files("results", "^[0-9]+_[0-9]+[.]rds$", full.names = TRUE)
rows <- do.call(rbind, lapply(files, function(f) {
  r <- readRDS(f)
  part <- do.call(rbind, lapply(r$rows, function(x) {
    if ("failed" %in% names(x)) return(data.frame(model = x$model, ok = FALSE, confident = NA, highest = NA, first = NA,
                                                  rhat = NA, divergent = NA))
    data.frame(model = x$model, ok = TRUE, confident = x$most_first > 0.5, highest = x$real_place == 1, first = x$real_first,
               rhat = x$top_rhat, divergent = x$divergent)
  }))
  data.frame(r$setting, dataset = r$dataset, share = r$share, part, row.names = NULL)
}))

interval <- function(yes, n) stats::prop.test(yes, n, correct = FALSE)$conf.int  # Wilson interval
verdict <- function(ends, limit, below) {
  if (below) ends <- limit - rev(ends) else ends <- ends - limit
  if (ends[1] >= 0) "holds" else if (ends[2] < 0) "fails" else "unclear"
}
groups <- split(rows, list(rows$model, rows$setting), drop = TRUE)
table <- do.call(rbind, lapply(groups, function(g) {
  s <- g[1, c("part", "setting", "modifier", "events", "n", "patient_sd", "model")]
  none <- s$modifier == "none"
  used <- g[g$ok, ]
  # with an interaction, a wrong pair can also rank first in more than half of the draws
  yes <- if (none) used$confident else used$highest
  ends <- interval(sum(yes), nrow(used))
  data.frame(s, datasets = nrow(g), failed = sum(!g$ok), confident = mean(used$confident),
             real_highest = if (none) NA else mean(used$highest), low = ends[1], high = ends[2],
             real_first = if (none) NA else mean(used$first), rhat = stats::median(used$rhat, na.rm = TRUE),
             divergent = mean(used$divergent > 0),
             rule = if (s$model == "none") "-" else verdict(ends, if (none) 0.1 else 0.8, below = none))
}))
table <- table[order(table$setting, table$model), ]
rownames(table) <- NULL
utils::write.csv(table, "summary_outcomes.csv", row.names = FALSE)
print(table, digits = 2, width = 250)
cat("\nRules 1 and 2, number of settings:\n")
print(table(rule = ifelse(table$modifier == "none", "1 few false findings", "2 found")[table$rule != "-"],
            result = table$rule[table$rule != "-"], part = table$part[table$rule != "-"]))

# rule 3: the same datasets with both models, so the difference is taken within each dataset
both <- merge(rows[rows$part == "E" & rows$modifier == "none" & rows$model == "none" & rows$ok, ],
              rows[rows$part == "E" & rows$modifier == "none" & rows$model == "patient" & rows$ok, ], by = c("setting", "dataset"))
if (nrow(both) > 1) {
  difference <- both$confident.x - both$confident.y
  by_setting <- split(difference, both$setting)
  average <- mean(vapply(by_setting, mean, 0))
  se <- sqrt(sum(vapply(by_setting, function(x) stats::var(x) / length(x), 0))) / length(by_setting)
  cat("\nRule 3: without (1 | patient), the share is higher by", round(100 * average, 1), "points (",
      round(100 * (average - 1.96 * se), 1), "to", round(100 * (average + 1.96 * se), 1), ").",
      if (isTRUE(average >= 0.1 && average > 1.96 * se)) "Holds\n" else "Does not hold\n")
}
