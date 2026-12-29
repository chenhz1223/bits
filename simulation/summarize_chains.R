# Applies the rules of chains.R, fixed before any results. Writes one row per job to simulation/summary_chains.csv.
# Usage: Rscript simulation/summarize_chains.R
results <- Sys.getenv("BITS_RESULTS", "simulation/results_chains")
files <- list.files(results, "^job_\\d+\\.rds$", full.names = TRUE)
jobs <- lapply(files, readRDS)
failed <- vapply(jobs, function(job) is.character(job$fits), NA)
cat(length(jobs), "of 800 jobs finished,", sum(failed), "failed\n")
for (job in jobs[failed]) cat("job", job$job$job, ":", job$fits, "\n")

# The pair with the highest average score, or NA if several share it or all scores are 0. The largest change of a
# share is compared with 0.10 as a number of draws, so that rounding cannot decide. Both were changed after the run, on
# December 29, 2026
leader <- function(ranking) {
  highest <- ranking$pair[ranking$mean > 0 & ranking$mean == max(ranking$mean)]
  if (length(highest) == 1) highest else NA
}
rows <- do.call(rbind, lapply(jobs[!failed], function(job) {
  a <- job$fits[[1]]; b <- job$fits[[2]]
  ra <- a$ranking; rb <- b$ranking[match(a$ranking$pair, b$ranking$pair), ]
  draws <- job$job$chains * job$job$draws
  count_change <- max(abs(round(draws * ra$first) - round(draws * rb$first)))
  data.frame(job$job, share_change = count_change / draws, same_top = leader(ra) %in% na.omit(leader(b$ranking)),
             score_change = abs(ra$mean[1] - rb$mean[1]) / mean(c(ra$mean[1], rb$mean[1])),
             correct = leader(ra) %in% "x4 : x3", seconds = (a$seconds + b$seconds) / 2,
             rhat = a$rhat, agree = a$agree, share_range = a$share_range,
             stable = 10 * count_change <= draws)
}))
rows$setting <- factor(rows$setting, c("current", "longer", "more chains", "much longer", "many more chains"))
out <- rows
out[c("share_change", "score_change", "rhat", "share_range", "seconds")] <-
  lapply(out[c("share_change", "score_change", "rhat", "share_range", "seconds")], round, 4)
write.csv(out[order(out$job), ], Sys.getenv("BITS_SUMMARY", "simulation/summary_chains.csv"), row.names = FALSE)

table_by <- function(rows, by) {
  do.call(rbind, lapply(split(rows, rows[by], drop = TRUE), function(r) {
    data.frame(r[1, by, drop = FALSE], n = nrow(r), stable = mean(r$stable), median_change = median(r$share_change),
               worst_change = max(r$share_change), same_top = mean(r$same_top),
               median_score_change = median(r$score_change), correct = mean(r$correct[r$b > 0]),
               seconds = median(r$seconds))
  }))
}
cat("\nQuestion 1. A setting is stable if `stable` is at least 0.90 with groups and without\n")
main <- table_by(rows, c("setting", "groups"))
print(main, row.names = FALSE, digits = 2)
passes <- tapply(main$stable >= 0.90, main$setting, function(ok) length(ok) == 2 && all(ok))
print(passes)
cat("\nThe same settings on the first 10 datasets of each kind only, which all settings share\n")
print(table_by(rows[rows$rep <= 10, ], c("setting", "groups")), row.names = FALSE, digits = 2)
cat("\nBy kind of data\n")
print(table_by(rows, c("setting", "kind")), row.names = FALSE, digits = 2)

# how often an unstable dataset has a worse value than a stable one; a tie counts one half
separates <- function(worse, stable) {
  mean(outer(worse[!stable], worse[stable], function(u, s) (u > s) + (u == s) / 2))
}
checks <- function(r) c(agree = separates(-r$agree, r$stable), share_range = separates(r$share_range, r$stable),
                        rhat = separates(r$rhat, r$stable))
current <- rows[rows$setting == "current", ]
cat("\nQuestion 2. Checks on the first fit with the current setting. 0.5 is a coin flip, 1 is perfect\n")
cat("stable:", sum(current$stable), " unstable:", sum(!current$stable), "\n")
found <- checks(current)
print(round(found, 3))
cat("Chosen by the rule:", names(found)[found >= max(found) - 0.05][1], "\n")
for (g in c(TRUE, FALSE)) {
  cat(if (g) "with groups:" else "without groups:", round(checks(current[current$groups == g, ]), 3), "\n")
}
