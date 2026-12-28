# Summarizes simulation/results_depth/ into simulation/summary_depth.csv: default trees against deeper trees on the
# same 100 datasets in each of 5 settings (see tree_depth.R). Run from the project folder.
all <- lapply(list.files("simulation/results_depth", "^s.*rds$", full.names = TRUE), readRDS)
r <- do.call(rbind, lapply(all, `[[`, "row"))
stopifnot(length(all) == 1000, all(is.na(r$error)), all(table(r$setting, r$trees) == 100),
          !anyDuplicated(r[c("setting", "rep", "trees")]), !anyNA(unlist(lapply(all, `[[`, "means"))),
          all(vapply(all, function(z) length(z$means), 1L) == 45))
r <- r[order(r$setting, r$rep), ]
one <- function(k, v) {
  z <- r[r$setting == k & r$trees == v, ]; o <- r[r$setting == k & r$trees != v, ]
  stopifnot(identical(z$rep, o$rep), isTRUE(all.equal(z$truth, o$truth)))
  real <- z$b[1] > 0; first <- sum(z$rank == 1); ci <- round(100 * binom.test(first, 100)$conf.int)
  win <- sum(z$rank == 1 & o$rank != 1); lose <- sum(z$rank != 1 & o$rank == 1)
  x12 <- sum(z$top == "x2 : x1"); xi <- round(100 * binom.test(x12, 100)$conf.int)
  null <- r$highest[r$case == z$case[1] & r$b == 0 & r$trees == v]
  data.frame(setting = k, case = z$case[1], b = z$b[1], trees = v,
    first = if (real) first else NA, first_low = if (real) ci[1] else NA, first_high = if (real) ci[2] else NA,
    pass80 = if (real) first >= 80 else NA, pass90 = if (real) first >= 90 else NA,
    only_this = if (real) win else NA, only_other = if (real) lose else NA,
    paired_p = if (real && win + lose > 0) binom.test(win, win + lose)$p.value else NA,
    mean_score = mean(z$score), true_score = mean(z$truth), size_ratio = if (real) mean(z$score) / mean(z$truth) else NA,
    interval_covers = if (anyNA(z$truth)) NA else sum(z$low <= z$truth & z$truth <= z$high),
    highest_median = median(z$highest), highest_95 = unname(quantile(z$highest, 0.95)),
    above_null_95 = if (real && length(null)) sum(z$score > quantile(null, 0.95)) else NA,
    x1x2_first = x12, x1x2_low = xi[1], x1x2_high = xi[2], seconds = mean(z$seconds))
}
s <- do.call(rbind, lapply(sort(unique(r$setting)), function(k) rbind(one(k, "default"), one(k, "deeper"))))
write.csv(s, "simulation/summary_depth.csv", row.names = FALSE)
options(width = 220); print(format(s, digits = 2), row.names = FALSE)
