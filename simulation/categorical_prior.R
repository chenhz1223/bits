# Does giving every predictor the same chance in BART's prior stop categorical predictors from ranking too high? BART
# gives every column the same chance, and a predictor with more than two categories has one column per category.
#
# Usage, from the folder simulation/: Rscript categorical_prior.R <first dataset> <last dataset> <processes>
# Without numbers, it prints the results and writes summary_categorical_prior.csv. We ran datasets 1 to 100, on Linux.
#
# Methods:
#   current:        every column has the same chance.
#   fair:           every predictor has the same chance, without the "change" step of dbarts. In dbarts 0.9-34, this
#                   step applies unequal chances twice.
#   fair_change_on: the same with the change step. stan4bart cannot turn it off, so this is closest to models with
#                   groups.
#
# Rules fixed on December 28, 2026, before any results. We use a method only if all hold:
# 1. without an interaction, the highest pair includes `site` in at most 60% of the datasets, for 3 and 6 categories;
# 2. when two numeric predictors interact, their pair is highest at most 5 percentage points less often than now;
# 3. when `site` interacts, the real pair is highest at most 10 points less often than now;
# 4. with a real interaction, the shares for ranking first change by at most 0.10 between two seeds in at most 10 points
#    fewer datasets than now;
# 5. the average prediction error is at most 5% larger in each case.
# Result: `fair` failed rules 1 (3 categories: 73%) and 3 (33% instead of 77%), and `fair_change_on` failed rule 3 (6%).
# The prior stays as it is.
#
# Changed after the run, on December 29, 2026: ranking first now follows the same rule as summary(). Before, a draw in
# which several pairs tied, or no pair scored above 0, counted for the first column. In 48 fits of the same datasets, 1
# of 192,000 draws was like that. This is far too rare to matter, so the results stay as they were.
suppressMessages(library(bits))
methods <- c("current", "fair", "fair_change_on")

simulate <- function(scenario, k, beta, seed, n = 200) {
  set.seed(seed)
  d <- data.frame(a = rnorm(n), z = rnorm(n), two = factor(sample(c("n", "y"), n, TRUE)),
                  site = factor(sample(LETTERS[1:k], n, TRUE), levels = LETTERS[1:k]))
  slope <- rep(c(-1, 1), length.out = k)[as.integer(d$site)]
  truth <- d$a + switch(scenario, none = 0, numeric = beta * d$a * d$z, site = beta * slope * d$a)
  d$y <- truth + rnorm(n)
  list(data = d, truth = truth)
}

fit_one <- function(s, method, seed) {
  k <- nlevels(s$data$site)
  extra <- list()
  if (method != "current") extra$split.probs <- c(1, 1, 1, rep(1 / k, k)) / 4
  if (method == "fair") extra$proposal.probs <- c(birth_death = 0.6, swap = 0.4, change = 0, birth = 0.5)
  # the settings of fit_interaction()
  m <- do.call(dbarts::bart2, c(list(y ~ a + z + two + site, s$data, power = 2, base = 0.95, n.trees = 50, n.chains = 4,
                                     n.threads = 1, n.burn = 1000, n.samples = 1000, seed = seed, keepTrees = TRUE,
                                     verbose = FALSE), extra))
  kept <- bits:::keep_model(m)
  scores <- bits:::score_pairs(kept$trees, kept$X, kept$scale, bits:::find_predictors(kept$X, s$data), " : ")
  first <- colMeans(bits:::rank_pairs(scores) == 1)
  var <- kept$trees$var[kept$trees$var > 0]
  list(mean = colMeans(scores), first = first, site_splits = mean(var > 3),
       rmse = sqrt(mean((apply(m$yhat.train, 3, mean) - s$truth)^2)))
}
real_pair <- c(none = NA, numeric = "z : a", site = "site : a")
one_job <- function(j) {
  s <- simulate(j$scenario, j$k, j$beta, j$seed)
  f <- lapply(1:j$fits, function(i) fit_one(s, j$method, seed = i))
  best <- f[[1]]$mean == max(f[[1]]$mean)
  top <- if (sum(best) == 1) names(which(best)) else "tied"  # the order of the columns must not decide
  data.frame(j, top = top, site_top = grepl("site", top), real_top = top == real_pair[[j$scenario]],
             top_score = max(f[[1]]$mean), site_splits = f[[1]]$site_splits, rmse = f[[1]]$rmse,
             change = if (j$fits > 1) max(abs(f[[1]]$first - f[[2]]$first)) else NA)
}
run <- function(jobs, cores) {
  out <- parallel::mclapply(split(jobs, seq_len(nrow(jobs))), one_job, mc.cores = cores, mc.preschedule = FALSE)
  bad <- !vapply(out, is.data.frame, logical(1))
  if (any(bad)) print(out[bad][[1]])
  cat(sum(bad), "of", length(out), "jobs failed\n")
  do.call(rbind, out[!bad])
}

use <- as.integer(commandArgs(TRUE))
if (length(use) == 3) {
  cases <- data.frame(scenario = c("none", "none", "numeric", "site"), k = c(3, 6, 6, 6), beta = c(0, 0, 0.35, 0.2),
                      fits = c(1, 1, 2, 2), case = 1:4)
  jobs <- merge(cases, expand.grid(method = methods, r = use[1]:use[2], stringsAsFactors = FALSE))
  jobs$seed <- 60000 + 1000 * jobs$case + jobs$r
  dir.create("results_categorical_prior", showWarnings = FALSE)
  saveRDS(run(jobs, use[3]), sprintf("results_categorical_prior/%03d.rds", use[1]))
} else {
  all <- do.call(rbind, lapply(list.files("results_categorical_prior", full.names = TRUE), readRDS))
  all$stable <- all$change <= 0.10
  result <- aggregate(cbind(site_top, real_top, stable, site_splits, rmse) ~ method + k + scenario, all, mean,
                      na.action = na.pass)
  result$datasets <- aggregate(rmse ~ method + k + scenario, all, length)$rmse
  print(result, digits = 3, row.names = FALSE)
  write.csv(result, "summary_categorical_prior.csv", row.names = FALSE)
}
