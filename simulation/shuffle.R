# Does comparing each pair with data in which nothing interacts give a fairer ranking? And does the share for ranking
# first show whether the highest pair is real?
#
# Usage, from the folder simulation/: Rscript shuffle.R <first dataset> <last dataset> <processes>
# We ran datasets 1 to 100. Each is saved in results_shuffle/, so a run that was stopped continues where it was.
# summarize_shuffle.R prints the results and writes summary_shuffle.csv.
#
# The copies without interactions are made in two ways:
#   outcome:   the outcome is shuffled, which removes every effect.
#   residuals: BART with at most one split per tree is fitted, and its shuffled residuals are added back to its
#              predictions. This keeps the effects of single predictors (Friedman and Popescu, 2008).
# The new score of a pair is (score - mean over the copies) / standard deviation over the copies.
#
# Rules fixed on December 28, 2026, before any results. We use a new score only if all hold for 4, 10 and 20 predictors:
# 1. without an interaction, the highest pair includes a predictor with 6 categories at most 10 percentage points more
#    often than the share of such pairs;
# 2. when two numeric predictors interact, their pair is highest at most 5 points less often than with the current
#    score;
# 3. when a categorical predictor interacts, the real pair is highest at most 10 points less often than with it;
# 4. without an interaction, the highest new score is above the highest one of all copies in at most 10% of the
#    datasets.
# The share for ranking first is informative if it is higher for a real highest pair than for a wrong one in at least
# 75% of comparisons.
# Result: `outcome` failed rules 3 and 4, and `residuals` failed rules 2 and 3, so the ranking stays as it is. The share
# passed, with 81%, 81% and 78%.
#
# Changed after the run, on December 29, 2026: ranking first now follows the same rule as summary(). Before, a draw in
# which several pairs tied, or no pair scored above 0, counted for the first column. We fitted the first 6 datasets of
# each kind again, 54 in total, and found no such draw, so the results stay as they were.
suppressMessages(library(bits))
n_copies <- 20

# The strength of each interaction, set in other datasets (seeds from 500000) so that the current ranking finds the real
# pair in 50% to 80% of them
strength <- list(numeric = c(`4` = 0.33, `10` = 0.35, `20` = 0.30), site = c(`4` = 0.22, `10` = 0.22, `20` = 0.35))

simulate <- function(case, p, seed, beta = if (case == "none") 0 else strength[[case]][[as.character(p)]], n = 200) {
  set.seed(seed)
  q <- max(1, p / 10)  # this many yes/no predictors, and as many with 6 categories
  X <- as.data.frame(matrix(rnorm(n * (p - 2 * q)), n))
  for (i in seq_len(q)) X[[paste0("two", i)]] <- factor(sample(c("no", "yes"), n, TRUE))
  for (i in seq_len(q)) X[[paste0("site", i)]] <- factor(sample(LETTERS[1:6], n, TRUE))
  slope <- c(-1, 1, -1, 1, -1, 1)[as.integer(X$site1)]
  y <- X$V1 + X$V2 + switch(case, none = 0, numeric = beta * X$V1 * X$V2, site = beta * slope * X$V1) + rnorm(n)
  list(y = y, X = X)
}
real_pair <- c(none = "", numeric = "V2 : V1", site = "site1 : V1")

# The settings of fit_interaction(). The additive model has at most one split per tree
fit <- function(y, X, seed, additive = FALSE) {
  dbarts::bart2(y ~ ., cbind(y = y, X), power = if (additive) 1000 else 2, base = 0.95, n.trees = 50, n.chains = 4,
                n.threads = 1, n.burn = 1000, n.samples = 1000, seed = seed, keepTrees = TRUE, verbose = FALSE)
}
score <- function(model, X) {
  kept <- bits:::keep_model(model)
  bits:::score_pairs(kept$trees, kept$X, kept$scale, bits:::find_predictors(kept$X, X), " : ")
}

one_dataset <- function(case, p, dataset) {
  file <- sprintf("results_shuffle/%s_%02d_%03d.rds", case, p, dataset)
  if (file.exists(file)) return("done before")
  seed <- 1000 * match(case, c("none", "numeric", "site")) + 10000 * p + dataset
  s <- simulate(case, p, seed)
  scores <- score(fit(s$y, s$X, seed = 1), s$X)
  first <- colMeans(bits:::rank_pairs(scores) == 1)
  additive <- fit(s$y, s$X, seed = 1, additive = TRUE)
  fitted <- apply(additive$yhat.train, 3, mean)
  set.seed(seed + 500)
  copies <- list(outcome = replicate(n_copies, sample(s$y)),
                 residuals = replicate(n_copies, fitted + sample(s$y - fitted)))
  in_copies <- lapply(copies, function(ys) vapply(seq_len(n_copies), function(b) {
    colMeans(score(fit(ys[, b], s$X, seed = 1 + b), s$X))
  }, numeric(ncol(scores))))
  result <- list(case = case, p = p, dataset = dataset, score = colMeans(scores), first = first, copies = in_copies)
  saveRDS(result, paste0(file, ".part"))
  file.rename(paste0(file, ".part"), file)
  "finished"
}

if (sys.nframe() == 0) {
  use <- as.integer(commandArgs(TRUE))
  dir.create("results_shuffle", showWarnings = FALSE)
  jobs <- expand.grid(case = names(real_pair), p = c(4, 10, 20), dataset = use[1]:use[2], stringsAsFactors = FALSE)
  out <- parallel::mclapply(seq_len(nrow(jobs)), function(i) do.call(one_dataset, jobs[i, ]), mc.cores = use[3],
                            mc.preschedule = FALSE)
  out <- vapply(out, function(x) if (is.character(x) && !inherits(x, "try-error")) x else paste("FAILED:", x[1]), "")
  print(table(out))
}
