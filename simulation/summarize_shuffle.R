# Applies the rules in shuffle.R to the datasets in results_shuffle/.
# Usage, from the folder simulation/: Rscript summarize_shuffle.R
files <- list.files("results_shuffle", pattern = "[.]rds$", full.names = TRUE)
real_pair <- c(none = "", numeric = "V2 : V1", site = "site1 : V1")

standardize <- function(score, copies) (score - rowMeans(copies)) / apply(copies, 1, sd)
# Is the highest score larger than the highest one in all copies? Here the real data and the copies are scaled together
clear <- function(score, copies) {
  all <- cbind(score, copies)
  scaled <- (all - rowMeans(all)) / apply(all, 1, sd)
  highest <- apply(scaled, 2, max)
  highest[1] > max(highest[-1])
}
one <- function(file) {
  r <- readRDS(file)
  pairs <- names(r$score)
  scores <- list(current = r$score, outcome = standardize(r$score, r$copies$outcome),
                 residuals = standardize(r$score, r$copies$residuals))
  do.call(rbind, lapply(names(scores), function(method) {
    # a pair that scores 0 in the data and in every copy has no standardized score
    top <- pairs[which.max(scores[[method]])]
    data.frame(case = r$case, p = r$p, dataset = r$dataset, method = method, real_top = top == real_pair[[r$case]],
               site_top = grepl("site", top), site_pairs = mean(grepl("site", pairs)),
               clear = if (method == "current") NA else clear(r$score, r$copies[[method]]),
               missing = sum(is.na(scores[[method]])), first = max(r$first),
               first_real = pairs[which.max(r$first)] == real_pair[[r$case]])
  }))
}
all <- do.call(rbind, lapply(files, one))
cat(length(files), "datasets\n")
result <- aggregate(cbind(real_top, site_top, site_pairs, clear, missing) ~ method + p + case, all, mean,
                    na.action = na.pass)
result$datasets <- aggregate(real_top ~ method + p + case, all, length)$real_top
print(result, digits = 2, row.names = FALSE)
write.csv(result, "summary_shuffle.csv", row.names = FALSE)

cat("\nShare for ranking first: how often it is higher when the top pair is real (ties count half)\n")
present <- all[all$method == "current" & all$case != "none", ]
for (p in c(4, 10, 20)) {
  d <- present[present$p == p, ]
  real <- d$first[d$first_real]
  wrong <- d$first[!d$first_real]
  auc <- if (length(real) && length(wrong)) mean(outer(real, wrong, ">") + 0.5 * outer(real, wrong, "=="))
         else NA
  cat(p, "predictors:", round(auc, 3), " from", length(real), "real and", length(wrong), "wrong\n")
}
