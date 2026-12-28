# Compares the two runs of the main study dataset by dataset (see study.R) and writes simulation/comparison.csv
rows <- function(dir) { r <- do.call(rbind, lapply(list.files(dir, "^job_.*rds$", full.names = TRUE), function(f) readRDS(f)$row))
                        r[order(r$job), ] }
old <- rows("simulation/results"); new <- rows("simulation/results_new_defaults")
# same datasets in both runs: same jobs, same true scores and same linear model
stopifnot(nrow(old) == 2000, identical(old$job, new$job), isTRUE(all.equal(old$truth, new$truth)),
          isTRUE(all.equal(old$linear_t, new$linear_t)))
real <- unique(old$setting[old$b > 0])
s <- do.call(rbind, lapply(sort(real), function(k) {
  o <- old[old$setting == k, ]; n <- new[new$setting == k, ]
  gain <- sum(n$rank == 1 & o$rank != 1); loss <- sum(n$rank != 1 & o$rank == 1)
  data.frame(setting = k, case = o$case[1], rows = o$n[1], b = o$b[1], old_first = sum(o$rank == 1),
    new_first = sum(n$rank == 1), only_new = gain, only_old = loss,
    p = if (gain + loss > 0) binom.test(gain, gain + loss)$p.value else NA,
    old_ratio = mean(o$score) / mean(o$truth), new_ratio = mean(n$score) / mean(n$truth),
    old_covers = sum(o$low <= o$truth & o$truth <= o$high), new_covers = sum(n$low <= n$truth & n$truth <= n$high))
}))
write.csv(s, "simulation/comparison.csv", row.names = FALSE)
options(width = 200); print(format(s, digits = 2), row.names = FALSE)
false <- function(r) { r <- r[r$b == 0, ]; tapply(r$top_false_pair == "x2 : x1" & r$rank != 1, paste(r$case, r$n), sum) }
cat("\nb = 0: x1 and x2 first, of 100\n"); print(cbind(old = false(old), new = false(new)))
