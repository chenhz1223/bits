# Applies the rules in shuffle.R to the datasets in results_shuffle/.
# Usage, from the folder simulation/: Rscript summarize_shuffle.R
files <- list.files("results_shuffle", pattern = "[.]rds$", full.names = TRUE)
real_pair <- c(none = "", numeric = "V2 : V1", site = "site1 : V1")

# The pair with the highest value. If several share it, none is highest, so that the order of the columns can never
# decide whether the real pair was found
top_pair <- function(x) {
  top <- names(x)[which(x == max(x, na.rm = TRUE))]
  if (length(top) == 1) top else "tied"
}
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
  first_top <- top_pair(r$first)
  scores <- list(current = r$score, outcome = standardize(r$score, r$copies$outcome),
                 residuals = standardize(r$score, r$copies$residuals))
  do.call(rbind, lapply(names(scores), function(method) {
    # a pair that scores 0 in the data and in every copy has no standardized score
    top <- top_pair(scores[[method]])
    data.frame(case = r$case, p = r$p, dataset = r$dataset, method = method, real_top = top == real_pair[[r$case]],
               site_top = grepl("site", top), site_pairs = mean(grepl("site", pairs)),
               clear = if (method == "current") NA else clear(r$score, r$copies[[method]]),
               missing = sum(is.na(scores[[method]])), first = max(r$first),
               first_real = first_top == real_pair[[r$case]],
               first_of_top = if (top == "tied") NA else r$first[[top]], same_pair = top == first_top,
               tied = top == "tied" || first_top == "tied")
  }))
}
all <- do.call(rbind, lapply(files, one))
cat(length(files), "datasets\n")
result <- aggregate(cbind(real_top, site_top, site_pairs, clear, missing) ~ method + p + case, all, mean,
                    na.action = na.pass)
result$datasets <- aggregate(real_top ~ method + p + case, all, length)$real_top
print(result, digits = 2, row.names = FALSE)
write.csv(result, "summary_shuffle.csv", row.names = FALSE)

cat("\nDatasets in which several pairs share the highest value:", sum(all$tied[all$method == "current"]), "\n")

# how often the share is higher when the pair is real than when it is wrong; ties count half
informative <- function(share, real) {
  if (!any(real) || all(real)) return("not defined")
  higher <- outer(share[real], share[!real], ">") + 0.5 * outer(share[real], share[!real], "==")
  paste0(round(mean(higher), 3), " (", sum(real), " real and ", sum(!real), " wrong)")
}
present <- all[all$method == "current" & all$case != "none" & !all$tied, ]
cat("\nShare for ranking first: how often it is higher when the pair is real than when it is wrong\n")
for (p in c(4, 10, 20)) {
  d <- present[present$p == p, ]
  cat(p, "predictors. Pair that ranks first most often, as in the rule:", informative(d$first, d$first_real), "\n")
  # added on December 29, 2026, after the results: the pair in the first row of summary()
  cat("   Pair with the highest average score:", informative(d$first_of_top, d$real_top),
      " The two are the same pair in", sum(d$same_pair), "of", nrow(d), "datasets\n")
}
