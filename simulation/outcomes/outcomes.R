# How reliably does bits find an interaction with a yes/no outcome, and when patients have several visits?
#
# Usage: Rscript outcomes.R <first dataset> <last dataset> <processes>. We run datasets 1 to 100 of 30 settings.
# Run it in a folder of its own. It saves one small file per dataset in results/, and continues where it was if it is
# stopped. summarize_outcomes.R applies the rules, which were fixed before the run.
#
# Part D: a yes/no outcome with 5%, 20% or 50% events. A treatment is randomized within 20 clinics, and its effect changes
#         with a patient characteristic z, in a straight line or at a threshold, or with nothing.
#         Model: bart(all 10 predictors) + (1 + trt | clinic).
# Part E: a numeric outcome measured at 4 visits per patient. Treatment is randomized between patients, and its effect
#         changes with a patient characteristic z, with time, or with nothing.
#         Two models for the same data: with (1 | patient), and without any group term.
suppressMessages(library(bits))

part_d <- expand.grid(part = "D", modifier = c("none", "line", "threshold"), events = c(0.05, 0.2, 0.5),
                      n = c(400, 1000), patient_sd = 0, stringsAsFactors = FALSE)
part_e <- expand.grid(part = "E", modifier = c("none", "z", "time"), events = NA, n = c(400, 1000), patient_sd = c(0.5, 1),
                      stringsAsFactors = FALSE)
settings <- rbind(part_d, part_e)
settings$setting <- seq_len(nrow(settings))
predictors <- list(D = c("trt", "z", "w", paste0("x", 1:7)), E = c("trt", "z", "time", paste0("x", 1:7)))
real_pair <- function(s) if (s$modifier == "time") "time : trt" else "z : trt"

# a yes/no outcome from a probit model. All effects are in standard deviations of the hidden normal variable
simulate_yes_no <- function(s) {
  eta <- function(n) {
    clinic <- rep(1:20, length.out = n)
    x <- as.data.frame(matrix(rnorm(n * 8), n, dimnames = list(NULL, c("z", paste0("x", 1:7)))))
    w <- rnorm(20)[clinic]
    trt <- stats::ave(runif(n), clinic, FUN = function(u) as.numeric(rank(u) <= length(u) / 2))
    change <- switch(s$modifier, none = 0 * x$z, line = x$z, threshold = ((x$z > 0.5) - stats::pnorm(-0.5)) /
                       sqrt(stats::pnorm(-0.5) * stats::pnorm(0.5)))
    value <- 0.3 * trt + 0.3 * x$z + 0.3 * w + 0.5 * x$x1 + rnorm(20, 0, 0.5)[clinic] +
      (0.7 * change + rnorm(20, 0, 0.25)[clinic]) * trt
    list(value = value, data = data.frame(trt, z = x$z, w, x[-1], clinic = factor(clinic)))
  }
  # the intercept that gives the wanted share of events on average, found from many other clinics
  many <- unlist(lapply(1:200, function(k) eta(1000)$value))
  start <- stats::uniroot(function(a) mean(stats::pnorm(a + many)) - s$events, c(-10, 10))$root
  one <- eta(s$n)
  data.frame(y = as.numeric(start + one$value + rnorm(s$n) > 0), one$data)
}

# a numeric outcome at 4 visits. z and x1 to x3 belong to the patient, and x4 to x7 change between visits
simulate_visits <- function(s) {
  patients <- s$n / 4
  patient <- rep(seq_len(patients), each = 4)
  time <- rep(0:3, patients)
  own <- matrix(rnorm(patients * 4), patients)[patient, ]
  changing <- matrix(rnorm(s$n * 4), s$n)
  trt <- as.numeric(rank(runif(patients)) <= patients / 2)[patient]
  change <- switch(s$modifier, none = 0, z = 0.5 * own[, 1], time = 0.5 * (time - 1.5) / sqrt(1.25))
  y <- 0.5 * trt + 0.5 * own[, 1] + 0.3 * time + own[, 2] + 0.5 * changing[, 1] + change * trt +
    rnorm(patients, 0, s$patient_sd)[patient] + rnorm(s$n)
  data <- data.frame(y, trt, z = own[, 1], time, own[, 2:4], changing, patient = factor(patient))
  names(data)[5:11] <- paste0("x", 1:7)
  data
}

fit_one <- function(d, s, model) {
  group <- c(clinic = "+ (1 + trt | clinic)", patient = "+ (1 | patient)", none = "")[[model]]
  formula <- stats::as.formula(paste("y ~ bart(", paste(predictors[[s$part]], collapse = " + "), ")", group))
  warned <- 0
  seconds <- system.time(utils::capture.output(fit <- withCallingHandlers(
    fit_interaction(formula, d, cores = 1, seed = 1, keep_trees = FALSE),
    warning = function(w) {
      warned <<- warned + 1
      invokeRestart("muffleWarning")
    }, message = function(m) invokeRestart("muffleMessage"))))[["elapsed"]]
  r <- summary(fit)
  real <- match(real_pair(s), r$pair)
  # R-hat of the pair with the highest average score
  rhat <- posterior::rhat(matrix(fit$scores[[r$pair[1]]], ncol = fit$info$chains))
  data.frame(model, top = r$pair[1], top_first = r$first[1], most_first = max(r$first),
             most_first_pair = r$pair[which.max(r$first)], real_place = real, real_first = r$first[real], real_mean = r$mean[real], top_mean = r$mean[1], top_rhat = rhat,
             divergent = fit$info$divergent, warnings = warned, seconds)
}

one_dataset <- function(setting, dataset) {
  file <- sprintf("results/%02d_%03d.rds", setting, dataset)
  if (file.exists(file)) return("done before")
  s <- settings[setting, ]
  set.seed(5000000 + 1000 * setting + dataset)  # not used by any test or earlier simulation
  d <- if (s$part == "D") simulate_yes_no(s) else simulate_visits(s)
  rows <- lapply(if (s$part == "D") "clinic" else c("patient", "none"), function(model) {
    tryCatch(fit_one(d, s, model), error = function(e) data.frame(model, failed = conditionMessage(e)))
  })
  saveRDS(list(setting = s, dataset = dataset, share = mean(d$y), rows = rows, versions = fit_versions()),
          paste0(file, ".part"))
  file.rename(paste0(file, ".part"), file)
  if (any(vapply(rows, function(r) "failed" %in% names(r), NA))) "finished, with a failed fit" else "finished"
}
fit_versions <- function() vapply(c("bits", "dbarts", "stan4bart"), function(p) as.character(utils::packageVersion(p)), "")

if (sys.nframe() == 0) {
  use <- as.integer(commandArgs(TRUE))
  dir.create("results", showWarnings = FALSE)
  jobs <- expand.grid(setting = settings$setting, dataset = use[1]:use[2])
  out <- parallel::mclapply(seq_len(nrow(jobs)), function(i) one_dataset(jobs$setting[i], jobs$dataset[i]),
                            mc.cores = use[3], mc.preschedule = FALSE)
  print(table(unlist(lapply(out, function(x) if (inherits(x, "try-error")) paste("CRASHED:", x[1]) else x))))
}
