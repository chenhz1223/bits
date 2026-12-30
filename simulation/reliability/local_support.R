# Study B of the v0.6 plan: how do the errors of a curve depend on the data that support each part of it? No new fits.
#
# Usage: Rscript local_support.R. It reads results/ (settings 25 to 56), results_longer_chains/ and results_k/, and makes the
# covariates again from the saved seeds. This analysis is descriptive and has no pass rule. Its definitions were fixed before
# any result by support was seen; coverage by region was already known for some U settings.
#
# Regions of the standardized modifier z: limits -2, -1, 1, 2 for lines, plateaus and U-shapes. For thresholds, which jump at
# 0.5: limits -0.5, 0.5, 1.5. The two ends are always kept apart.
# Support of a region: patients in the smaller treatment arm, clinics, and clinics with both arms.
# Errors, for the known real pair: estimate minus truth (region means), RMSE, coverage, interval width and interval score.
# Comparisons hold the setting and the region fixed: datasets with less support than the median against the others.
# The true effect is larger in extreme regions, so differences between regions do not show that few patients cause the errors.
source("reliability.R")
z_limits <- function(shape) if (shape == "threshold") c(-Inf, -0.5, 0.5, 1.5, Inf) else c(-Inf, -2, -1, 1, 2, Inf)
z_names <- function(shape) if (shape == "threshold") c("below -0.5", "-0.5 to 0.5", "0.5 to 1.5", "above 1.5") else
  c("below -2", "-2 to -1", "-1 to 1", "1 to 2", "above 2")

by_region <- function(z, trt, clinic, truth, estimate, lower, upper, shape) {
  where <- cut(z, z_limits(shape), z_names(shape))
  outside <- pmax(lower - truth, truth - upper, 0)
  do.call(rbind, lapply(z_names(shape), function(r) {
    i <- which(where == r)
    arms <- table(factor(trt[i], c(0, 1)))
    both <- sum(vapply(split(trt[i], as.character(clinic[i])), function(a) length(unique(a)) == 2, NA))
    data.frame(region = r, patients = length(i), control = arms[[1]], treated = arms[[2]], smaller_arm = min(arms),
               clinics = length(unique(clinic[i])), clinics_both = both, truth = mean(truth[i]), estimate = mean(estimate[i]),
               rmse = sqrt(mean((estimate[i] - truth[i])^2)), covered = mean(outside[i] == 0), width = mean((upper - lower)[i]),
               interval_score = mean((upper - lower + 40 * outside)[i]))
  }))
}

read_study <- function(file) {
  r <- readRDS(file)
  curve <- r$details$slope$curve
  if (is.null(curve)) return(NULL)
  sim <- simulate(r$setting, r$data$seed)
  d <- sim$data
  stopifnot(isTRUE(all.equal(sum(d$y), r$data$checksum)), all.equal(signif(sim$change - mean(sim$change), 4), unname(curve[, "truth"])))
  data.frame(source = "study", fit = "default", setting = r$setting$setting, shape = r$setting$shape, dataset = r$dataset, method = "SHAP",
             by_region(d$z, d$trt, d$clinic, curve[, "truth"], curve[, "estimate"], curve[, "lower"], curve[, "upper"], r$setting$shape))
}
read_long <- function(file) {
  r <- readRDS(file)
  if (is.character(r$out)) return(NULL)
  d <- simulate(r$setting, 3000000 + 1000 * r$setting$setting + r$dataset)$data
  stopifnot(isTRUE(all.equal(sum(d$y), r$checksum)))
  do.call(rbind, lapply(c(SHAP = "shap", direct = "direct"), function(m) { p <- r$out[[m]]$points
    data.frame(source = "longer chains", fit = r$arm, setting = r$setting$setting, shape = r$setting$shape, dataset = r$dataset,
               method = if (m == "shap") "SHAP" else "direct",
               by_region(d$z, d$trt, d$clinic, p[, "truth"], p[, "estimate"], p[, "lower"], p[, "upper"], r$setting$shape)) }))
}
read_k <- function(file) {
  r <- readRDS(file)
  if (is.character(r$out) || is.null(r$out$points)) return(NULL)
  p <- as.data.frame(r$out$points)
  do.call(rbind, lapply(c("shap", "direct"), function(m)
    data.frame(source = "k study", fit = paste("k =", r$k), setting = r$setting$setting, shape = r$setting$shape, dataset = r$dataset,
               method = if (m == "shap") "SHAP" else "direct",
               by_region(p$z, p$trt, p$clinic, p$truth, p[[paste0(m, ".estimate")]], p[[paste0(m, ".lower")]], p[[paste0(m, ".upper")]], r$setting$shape))))
}
cores <- as.integer(Sys.getenv("SUPPORT_CORES", "2"))
read_all <- function(files, read) {
  out <- parallel::mclapply(files, read, mc.cores = cores)
  bad <- vapply(out, inherits, NA, "try-error")
  if (any(bad)) stop(sum(bad), " files could not be used, the first: ", files[bad][1], ": ", out[bad][[1]])
  do.call(rbind, out)
}
study_files <- list.files("results", "[.]rds$", full.names = TRUE)
study_files <- study_files[as.integer(substr(basename(study_files), 1, 2)) %in% 25:56]
all <- rbind(read_all(study_files, read_study), read_all(list.files("results_longer_chains", "[.]rds$", full.names = TRUE), read_long),
             read_all(list.files("results_k", "[.]rds$", full.names = TRUE), read_k))
s <- settings[match(all$setting, settings$setting), ]
all <- data.frame(all, patients_total = s$clinics * s$per_clinic, strength = s$strength, rho = s$rho)
write.csv(all, "support_datasets.csv", row.names = FALSE)
cat("datasets and fits used:", nrow(unique(all[c("source", "fit", "setting", "dataset")])), "\n")

key <- c("source", "fit", "method", "shape", "strength", "patients_total", "rho", "setting", "region")
group <- function(d) split(d, interaction(d[key], drop = TRUE, lex.order = TRUE))
average <- function(x) mean(x, na.rm = TRUE)
table_one <- do.call(rbind, lapply(group(all), function(g) data.frame(g[1, key], datasets = nrow(g), empty = sum(g$patients == 0),
  one_arm = sum(g$patients > 0 & g$smaller_arm == 0), patients = median(g$patients), smaller_arm = median(g$smaller_arm),
  smallest_arm = min(g$smaller_arm), clinics = median(g$clinics), clinics_both = median(g$clinics_both), truth = average(g$truth),
  estimate = average(g$estimate), rmse = average(g$rmse), covered = average(g$covered), width = average(g$width),
  interval_score = average(g$interval_score))))
write.csv(table_one, "support_regions.csv", row.names = FALSE)

# less against more support, within setting and region. Error is |estimate - truth| of the region means
compare <- function(g, by) {
  g <- g[g$patients > 0, ]
  if (nrow(g) < 20) return(NULL)
  low <- g[[by]] < median(g[[by]])
  if (sum(low) < 10 || sum(!low) < 10) return(NULL)
  difference <- function(x) { t <- stats::t.test(x[low], x[!low]); c(t$estimate[[1]] - t$estimate[[2]], t$conf.int) }
  g$error <- abs(g$estimate - g$truth)
  one <- function(name) { x <- g[[name]]; v <- if (stats::sd(x) < 1e-12) c(0, 0, 0) else tryCatch(difference(x), error = function(e) rep(NA_real_, 3))
    setNames(data.frame(t(v)), paste0(name, c("", "_low", "_high"))) }
  data.frame(g[1, key], by, n_less = sum(low), n_more = sum(!low), support_less = mean(g[[by]][low]), support_more = mean(g[[by]][!low]),
             truth_less = mean(g$truth[low]), truth_more = mean(g$truth[!low]), covered_less = mean(g$covered[low]), covered_more = mean(g$covered[!low]),
             one("covered"), one("error"), one("rmse"), one("width"), one("interval_score"))
}
table_two <- do.call(rbind, lapply(group(all), function(g) do.call(rbind, lapply(c("smaller_arm", "clinics_both"), function(b) compare(g, b)))))
write.csv(table_two, "support_comparison.csv", row.names = FALSE)

# summary over settings, each setting with equal weight: default fits of the study
options(width = 200)
study <- table_one[table_one$source == "study", ]
cat("\nStudy, averages over settings with the same shape, strength and size (both correlations):\n")
print(aggregate(cbind(smaller_arm, smallest_arm, clinics_both, empty, one_arm, truth, estimate, rmse, covered, width, interval_score) ~
                  region + patients_total + strength + shape, study, mean), digits = 3, row.names = FALSE)
cat("\nLess minus more support within setting and region, study, averaged over the same groups. `clear` counts the settings whose 95% interval for coverage excludes 0:\n")
t2 <- table_two[table_two$source == "study", ]
t2$clear_worse <- t2$covered_high < 0
t2$clear_better <- t2$covered_low > 0
print(aggregate(cbind(support_less, support_more, covered_less, covered_more, covered, error, width, clear_worse, clear_better) ~
                  by + region + patients_total + strength + shape, t2, mean, na.action = na.pass), digits = 3, row.names = FALSE)
cat("\nSHAP and direct intervals by region, longer chains and k study:\n")
print(aggregate(cbind(smaller_arm, truth, estimate, covered, width, interval_score) ~ region + method + fit + setting,
                table_one[table_one$source != "study", ], mean), digits = 3, row.names = FALSE)
