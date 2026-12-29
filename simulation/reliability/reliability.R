# How reliably does bits find effect modification in clustered data, with the right shape and size?
#
# Usage: Rscript reliability.R <first dataset> <last dataset> <processes>. We run datasets 1 to 200 of 62 settings.
# Copy reliability.R, summarize_reliability.R and interventional.cpp to a folder of their own and run them there. The run
# saves about 2.4 GB in results/ and draws/, and took 14.5 hours with 8 processes on a Mac. If it is stopped, it
# continues where it was. summarize_reliability.R applies the rules.
#
# Plan fixed on December 28, 2026, before any results. The rules are in summarize_reliability.R.
# Part A: is a clinic characteristic w wrongly reported to change the treatment effect, and is a real change found?
#         Both models, (1 | clinic) and (1 + trt | clinic), are fitted to the same data.
# Part B: is a nonlinear change of the treatment effect with a patient characteristic z found, with the right shape?
# Part C: a factor with 6 levels, without and with an interaction with x3. The treatment effect is the same in all clinics.
#
# In all parts: 10 predictors, a yes/no treatment randomized within clinics, unequal clinic sizes, noise with sd 1.
# On December 28, 2026, before any results were seen, we decided to save more for each dataset: how it was made, results
# of each chain, diagnostics, tree use, a second fit, time, warnings, errors and versions. The design and rules are the same.
# A second fit with another seed doubles the time, so only datasets 1 to 40 of each setting have one. No rule uses it.
# The score of every pair in every draw is in draws/, as whole numbers: divide by 100000. This allows new indicators later.
# The trees are not saved, because they take too much space. The seeds allow a new fit.
#
# Every 10th draw is also scored with the interventional score, and compared with the current score on the same draws.
suppressMessages(library(bits))

shapes <- list(line = function(z) z, plateau = function(z) stats::plogis(4 * z), threshold = function(z) as.numeric(z > 0.5),
               ushape = function(z) z^2)
shape_sd <- vapply(shapes, function(f) stats::sd(f(stats::qnorm(stats::ppoints(1e5)))), 0)

part_a <- expand.grid(part = "A", shape = "none", strength = c(0, 0.5), clinics = c(10, 20, 40), per_clinic = c(10, 50),
                      slope_sd = c(0.25, 0.5), rho = 0, stringsAsFactors = FALSE)
part_b <- expand.grid(part = "B", shape = names(shapes), strength = c(0.35, 0.7), clinics = 20, per_clinic = c(20, 50),
                      slope_sd = 0.5, rho = c(0, 0.6), stringsAsFactors = FALSE)
part_b0 <- expand.grid(part = "B", shape = "none", strength = 0, clinics = 20, per_clinic = c(20, 50), slope_sd = 0.5,
                       rho = c(0, 0.6), stringsAsFactors = FALSE)
part_c <- expand.grid(part = "C", shape = "none", strength = c(0, 0.5), clinics = 20, per_clinic = 20, slope_sd = 0,
                      rho = 0, stringsAsFactors = FALSE)
settings <- rbind(part_a, part_b, part_b0, part_c)
settings$setting <- seq_len(nrow(settings))
real_pair <- c(A = "w : trt", B = "z : trt", C = "x7 : x3")

simulate <- function(s, seed) {
  set.seed(seed)
  G <- s$clinics
  n <- G * s$per_clinic
  # clinic sizes vary, with at least 4 patients each
  size <- 4 + as.vector(stats::rmultinom(1, n - 4 * G, stats::rgamma(G, 2)))
  clinic <- rep(seq_len(G), size)
  v <- matrix(rnorm(n * 8), n)
  if (s$rho > 0) v <- sqrt(s$rho) * rnorm(n) + sqrt(1 - s$rho) * v
  z <- v[, 1]
  x <- as.data.frame(v[, -1])
  names(x) <- paste0("x", 1:7)
  w <- rnorm(G)[clinic]
  # half of each clinic is treated. In a clinic with an odd number, chance decides about one patient
  trt <- stats::ave(runif(n), clinic, FUN = function(u) as.numeric(rank(u) <= floor(length(u) / 2 + runif(1))))
  # the part of the treatment effect that depends on the modifier
  change <- if (s$part == "A") s$strength * w
            else if (s$shape == "none") rep(0, n) else s$strength * shapes[[s$shape]](z) / shape_sd[[s$shape]]
  y <- 0.5 * trt + 0.5 * z + 0.5 * w + x$x1 + rnorm(G)[clinic] + (change + rnorm(G, 0, s$slope_sd)[clinic]) * trt + rnorm(n)
  if (s$part == "C") {
    level <- sample(6, n, TRUE)
    y <- y + s$strength * c(-1, 1)[level %% 2 + 1] * x$x3
    x$x7 <- factor(LETTERS[level], levels = LETTERS[1:6])
  }
  list(data = data.frame(y, trt, z, w, x, clinic = factor(clinic)), change = change)
}
predictors <- c("trt", "z", "w", paste0("x", 1:7))

# The ranking of the pairs from a table of scores, draws x pairs: average score, share of first places, and the real pair.
# As in summary(): ties count for both pairs, and a score of 0 never counts as first
ranking <- function(scores, real) {
  average <- colMeans(scores)
  best <- apply(scores, 1, max)
  first <- colMeans(scores == best & best > 0)
  data.frame(top = names(average)[which.max(average)], top_first = first[[which.max(average)]], most_first = max(first),
             real_place = rank(-average, ties.method = "max")[[real]], real_first = first[[real]],
             real_score = average[[real]], top_score = max(average), real_low = stats::quantile(scores[, real], 0.025)[[1]],
             real_high = stats::quantile(scores[, real], 0.975)[[1]])
}

# What is saved for every pair: average score, spread, quantiles, place, results of each chain, and diagnostics.
# The draws of the first chain come first. R-hat, effective sample sizes and Monte Carlo error are those of the posterior
# package. They are NA for a pair with the same score in every draw
pair_details <- function(scores, chains) {
  best <- apply(scores, 1, max)
  is_first <- scores == best & best > 0
  chain <- rep(seq_len(chains), each = nrow(scores) / chains)
  per_chain <- function(x) t(rowsum(x + 0, chain)) / (nrow(scores) / chains)  # pairs x chains
  first <- per_chain(is_first)
  quantiles <- t(apply(scores, 2, stats::quantile, c(0.025, 0.05, 0.25, 0.5, 0.75, 0.95, 0.975)))
  diagnostics <- t(apply(scores, 2, function(x) {
    x <- matrix(x, ncol = chains)
    c(rhat = posterior::rhat(x), ess_bulk = posterior::ess_bulk(x), ess_tail = posterior::ess_tail(x),
      mcse_mean = posterior::mcse_mean(x))
  }))
  list(pairs = data.frame(pair = colnames(scores), mean = colMeans(scores), sd = apply(scores, 2, stats::sd), quantiles,
                          place = rank(-colMeans(scores), ties.method = "min"), first = colMeans(is_first),
                          first_se = apply(first, 1, stats::sd) / sqrt(chains), zero_share = colMeans(scores == 0),
                          diagnostics, row.names = NULL, check.names = FALSE),
       chain_mean = per_chain(scores), chain_first = first,
       no_winner = mean(best == 0), tied_first = mean(rowSums(is_first) > 1))
}

# Saves the scores of all draws, rounded to 5 decimals
save_draws <- function(scores, name) {
  scores <- round(scores * 1e5)
  storage.mode(scores) <- "integer"
  file <- sprintf("draws/%s.rds", name)
  saveRDS(scores, paste0(file, ".part"), compress = "xz")
  file.rename(paste0(file, ".part"), file)
}

# Runs code and keeps its warnings and messages, with how often each one came
with_warnings <- function(code) {
  seen <- character()
  note <- function(kind, restart) function(w) {
    seen <<- c(seen, paste0(kind, ": ", trimws(conditionMessage(w))))
    invokeRestart(restart)
  }
  value <- withCallingHandlers(code, warning = note("warning", "muffleWarning"), message = note("message", "muffleMessage"))
  list(value = value, warnings = as.data.frame(table(text = seen), responseName = "times", stringsAsFactors = FALSE))
}

fit_and_score <- function(sim, s, model, second, name) {
  d <- sim$data
  group <- if (model == "slope") "(1 + trt | clinic)" else "(1 | clinic)"
  formula <- stats::as.formula(paste("y ~ bart(", paste(predictors, collapse = " + "), ") +", group))
  run <- function(seed) {
    time <- system.time(utils::capture.output(
      out <- with_warnings(fit_interaction(formula, d, cores = 1, seed = seed))))[["elapsed"]]
    list(fit = out$value, warnings = out$warnings, seconds = time)
  }
  first_run <- run(1)
  fit <- first_run$fit
  time <- first_run$seconds
  scores <- as.matrix(fit$scores)
  save_draws(scores, name)
  real <- real_pair[[s$part]]
  if (!real %in% colnames(scores)) stop("the real pair is not among the scores")

  # both scores on every 10th draw
  numbers <- bits:::predictor_numbers(fit$predictors)
  kept <- fit$trees[fit$trees$posterior_sample %% 10 == 0, ]
  kept$posterior_sample <- kept$posterior_sample %/% 10L
  kept <- kept[order(kept$posterior_sample, kept$tree), ]
  X <- matrix(as.double(fit$X), nrow(fit$X))
  other <- iv(kept$posterior_sample, kept$var, kept$value, X, numbers, nrow(scores) %/% 10L, FALSE)
  other <- other * rep(fit$scale, each = dim(other)[1] / length(fit$scale))
  place <- which(lower.tri(diag(length(predictors))), arr.ind = TRUE)
  other <- vapply(seq_len(nrow(place)), function(k) other[, place[k, "row"], place[k, "col"]], numeric(dim(other)[1]))
  colnames(other) <- colnames(scores)

  result <- rbind(cbind(score = "current", draws = "all", ranking(scores, real)),
                  cbind(score = "current", draws = "tenth", ranking(scores[seq_len(nrow(scores)) %% 10 == 0, ], real)),
                  cbind(score = "interventional", draws = "tenth", ranking(other, real)))
  # The curve: how far the modifier moves each patient's treatment effect from the average. From the signed values, it
  # is 2 * value / (trt - mean(trt)). Both curves are centered over the patients
  curve <- c(correlation = NA, size = NA, covered = NA)
  points <- NULL
  if (s$part != "C" && s$strength > 0) {
    pair <- match(strsplit(real, " : ")[[1]], names(fit$predictors))
    v <- bits:::pair_values(fit$trees, fit$X, pair, numbers)
    v <- 2 * v * rep(fit$scale, each = length(v) / length(fit$scale)) / (d$trt - mean(d$trt))
    v <- sweep(v, 2, colMeans(v))
    truth <- sim$change - mean(sim$change)
    ends <- apply(v, 1, stats::quantile, c(0.025, 0.975), names = FALSE)
    estimate <- rowMeans(v)
    # a flat curve has no correlation, and counts as 0
    curve <- c(correlation = if (stats::sd(estimate) == 0) 0 else stats::cor(estimate, truth),
               size = stats::cov(estimate, truth) / stats::var(truth), covered = mean(ends[1, ] <= truth & truth <= ends[2, ]))
    points <- signif(cbind(truth, estimate, lower = ends[1, ], upper = ends[2, ]), 4)  # one row per patient
  }
  chains <- length(fit$scale)
  trees <- tree_summary(fit)
  details <- c(list(formula = fit$formula, settings = fit$settings, warnings = first_run$warnings, seconds = time),
               pair_details(scores, chains),
               list(interventional = data.frame(pair = colnames(other), mean = colMeans(other), row.names = NULL),
                    trees = unclass(trees), curve = points))
  if (second) {
    # the same data and model with another seed. Seeds far apart, so that the two fits share no chain
    details$second <- tryCatch({
      again <- run(501)
      again_scores <- as.matrix(again$fit$scores)
      save_draws(again_scores, paste0(name, "_second"))
      c(list(seed = 501, warnings = again$warnings, seconds = again$seconds),
        pair_details(again_scores, chains))
    }, error = function(e) paste("FAILED:", conditionMessage(e)))
  }
  list(row = data.frame(model, result, t(curve), seconds = time, row.names = NULL), details = details)
}

versions <- function() {
  package <- function(p) as.character(utils::packageVersion(p))
  list(bits = package("bits"), bits_commit = Sys.getenv("BITS_COMMIT", NA), dbarts = package("dbarts"),
       stan4bart = package("stan4bart"), lme4 = package("lme4"), posterior = package("posterior"), R = R.version.string,
       system = Sys.info()[["sysname"]], random_numbers = RNGkind(),
       scripts = tools::md5sum(c("reliability.R", "interventional.cpp")))
}

# The comparison: linear mixed models with (1 + trt | clinic). Each pair is added in turn, as a product or as a curved
# interaction, and tested with an F test. The variances are estimated once, without interactions
linear_models <- function(sim, s) {
  d <- sim$data
  numeric <- setdiff(predictors, c("trt", if (s$part == "C") "x7"))
  squares <- paste0("I(", numeric, "^2)")
  base <- stats::as.formula(paste("y ~", paste(c(predictors, squares), collapse = " + "), "+ (1 + trt | clinic)"))
  fit <- suppressWarnings(suppressMessages(lme4::lmer(base, d)))
  G <- as.matrix(lme4::VarCorr(fit)$clinic)[1:2, 1:2] / stats::sigma(fit)^2
  B <- lme4::getME(fit, "X")
  pairs <- utils::combn(predictors, 2)
  columns <- function(p, curved) {
    a <- if (is.factor(d[[p[1]]])) stats::model.matrix(~ d[[p[1]]])[, -1] else cbind(d[[p[1]]])
    b <- if (is.factor(d[[p[2]]])) stats::model.matrix(~ d[[p[2]]])[, -1] else cbind(d[[p[2]]])
    out <- do.call(cbind, lapply(seq_len(ncol(a)), function(k) a[, k] * b))
    if (curved && p[2] %in% numeric) out <- cbind(out, do.call(cbind, lapply(seq_len(ncol(a)), function(k) a[, k] * b^2)))
    if (curved && p[1] %in% numeric) out <- cbind(out, do.call(cbind, lapply(seq_len(ncol(b)), function(k) a^2 * b[, k])))
    out
  }
  sets <- list(product = lapply(seq_len(ncol(pairs)), function(k) columns(pairs[, k], FALSE)),
               curved = lapply(seq_len(ncol(pairs)), function(k) columns(pairs[, k], TRUE)))
  # remove the correlation within clinics
  all <- cbind(d$y, B, do.call(cbind, sets$product), do.call(cbind, sets$curved))
  for (rows in split(seq_len(nrow(d)), d$clinic)) {
    Z <- cbind(1, d$trt[rows])
    root <- chol(diag(length(rows)) + Z %*% G %*% t(Z))
    all[rows, ] <- backsolve(root, all[rows, ], transpose = TRUE)
  }
  base_qr <- qr(all[, 1 + seq_len(ncol(B))])
  y <- qr.resid(base_qr, all[, 1])
  used <- 1 + ncol(B)
  names_ <- apply(pairs, 2, function(p) paste(p[2], ":", p[1]))
  out <- list()
  for (kind in names(sets)) {
    p <- vapply(sets[[kind]], function(m) {
      block <- qr(qr.resid(base_qr, all[, used + seq_len(ncol(m)), drop = FALSE]))
      used <<- used + ncol(m)
      gain <- sum(qr.fitted(block, y)^2)
      rest <- nrow(d) - ncol(B) - block$rank
      stats::pf(gain / block$rank / ((sum(y^2) - gain) / rest), block$rank, rest, lower.tail = FALSE, log.p = TRUE)
    }, 0)
    names(p) <- names_
    out[[kind]] <- data.frame(kind, top = names(p)[which.min(p)], top_log_p = min(p),
                              real_place = rank(p, ties.method = "max")[[real_pair[[s$part]]]],
                              real_log_p = p[[real_pair[[s$part]]]])
  }
  do.call(rbind, out)
}

one_dataset <- function(setting, dataset) {
  file <- sprintf("results/%02d_%03d.rds", setting, dataset)
  if (file.exists(file)) return("done before")
  s <- settings[setting, ]
  data_seed <- 3000000 + 1000 * setting + dataset
  started <- Sys.time()
  sim <- simulate(s, seed = data_seed)  # not used by any pilot, test or earlier simulation
  models <- switch(s$part, A = c("level", "slope"), B = "slope", C = "level")
  attempt <- function(code) tryCatch(code, error = function(e) paste("FAILED:", conditionMessage(e)))
  bits <- lapply(models, function(m) attempt(fit_and_score(sim, s, m, second = dataset <= 40,
                                                             name = sprintf("%02d_%03d_%s", setting, dataset, m))))
  names(bits) <- models
  details <- lapply(bits, function(b) if (is.character(b)) b else b$details)
  bits <- lapply(bits, function(b) if (is.character(b)) b else b$row)
  linear <- attempt(linear_models(sim, s))
  # the data can be made again with simulate(setting, data_seed). The checksum shows whether they are the same
  result <- list(setting = s, dataset = dataset, bits = bits, linear = linear, details = details,
                 true_pairs = if (s$strength > 0) real_pair[[s$part]] else character(),
                 data = list(seed = data_seed, rows = nrow(sim$data), clinic_sizes = as.vector(table(sim$data$clinic)),
                             checksum = sum(sim$data$y), change_sd = stats::sd(sim$change)),
                 versions = versions(), started = started, finished = Sys.time())
  saveRDS(result, paste0(file, ".part"))
  file.rename(paste0(file, ".part"), file)
  if (any(vapply(c(bits, list(linear), lapply(details, function(x) if (is.list(x)) x$second)), is.character, NA))) "finished, with a failed fit" else "finished"
}

if (sys.nframe() == 0) {
  use <- as.integer(commandArgs(TRUE))
  dir.create("results", showWarnings = FALSE)
  dir.create("draws", showWarnings = FALSE)
  dir.create("compiled", showWarnings = FALSE)
  Rcpp::sourceCpp("interventional.cpp", cacheDir = "compiled")
  # the larger datasets first within each repetition, so that no process waits at the end
  jobs <- expand.grid(setting = settings$setting, dataset = use[1]:use[2])
  jobs <- jobs[order(jobs$dataset, -(settings$clinics * settings$per_clinic)[jobs$setting]), ]
  out <- parallel::mclapply(seq_len(nrow(jobs)), function(i) one_dataset(jobs$setting[i], jobs$dataset[i]),
                            mc.cores = use[3], mc.preschedule = FALSE)
  print(table(vapply(out, function(x) if (is.character(x) && !inherits(x, "try-error")) x else paste("CRASHED:", x[1]), "")))
}
