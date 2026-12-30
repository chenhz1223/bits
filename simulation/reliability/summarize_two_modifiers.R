# Applies the rules of Study C to results_two_modifiers/. Usage: Rscript summarize_two_modifiers.R
#
# These rules were fixed on December 30, 2026, before any fit. Values are not rounded first.
# 1. Both found: with two modifiers, both real pairs are among the top three in at least 80% of datasets, for each correlation.
# 2. Not hidden: the pair z : trt is among the top three less often by at most 10 points than alone, for each correlation.
# 3. Few false findings: a wrong pair is first in more than half of the draws in at most 10% of datasets, in each of the four
#    groups. With one modifier, x2 : trt is a wrong pair.
# 4. Same curve: the average SHAP size of the U-shape changes by at most 0.10 when the second modifier is added, for each correlation.
# "Uncertain" means that the 95% interval contains the limit. If fits failed, the verdicts are not final.
# The place of a pair is the rank of its average score. Ties get the worse place.
files <- list.files("results_two_modifiers", "[.]rds$", full.names = TRUE)
fits <- lapply(files, readRDS)
failed <- vapply(fits, function(f) is.character(f$out), NA)
cat(length(fits), "of 400 fits,", sum(failed), "failed\n")
if (any(failed)) print(table(vapply(fits[failed], function(f) paste(f$group, f$modifiers, f$out), "")))
key <- vapply(fits, function(f) paste(f$group, f$dataset), "")
noise <- vapply(fits, function(f) f$noise_checksum, 0)
cat("datasets with the same patients and noise in both versions:", sum(tapply(noise, key, function(x) length(x) == 2 && abs(diff(x)) < 1e-7)), "\n")
fits <- fits[!failed]
rows <- do.call(rbind, lapply(fits, function(f) {
  o <- f$out
  curve <- function(name) setNames(as.data.frame(t(o$curves[[name]])), paste(name, names(o$curves[[name]]), sep = "_"))
  p <- o$details$pairs
  data.frame(o$row, curve("z"), curve("x2"), curve("direct"), rhat_z = p$rhat[p$pair == "z : trt"], divergent = o$info$divergent,
             checksum = f$checksum)
}))
rows$z_top3 <- rows$place_z <= 3
rows$x2_top3 <- rows$place_x2 <= 3
rows$both_top3 <- rows$z_top3 & rows$x2_top3
rows$false <- rows$wrong_most > 0.5
write.csv(rows, "two_modifiers_fits.csv", row.names = FALSE)

wilson <- function(x, n) { z <- qnorm(0.975); p <- x / n; (p + z^2 / (2 * n) + c(-1, 1) * z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) / (1 + z^2 / n) }
paired <- function(x) c(mean(x), mean(x) + c(-1, 1) * qt(0.975, length(x) - 1) * sd(x) / sqrt(length(x)))
# change of a share on the same datasets, with the Bonett-Price interval
share_change <- function(a, b) { n <- length(a); up <- (sum(!a & b) + 1) / (n + 2); down <- (sum(a & !b) + 1) / (n + 2)
  c(mean(b) - mean(a), up - down + c(-1, 1) * qnorm(0.975) * sqrt((up + down - (up - down)^2) / (n + 2))) }
options(width = 200)
show <- function(title, x) { cat("\n", title, "\n", sep = ""); print(x, digits = 3, row.names = FALSE) }
by_group <- function(f) do.call(rbind, lapply(split(rows, list(rows$modifiers, rows$rho), drop = TRUE), function(g) data.frame(rho = g$rho[1], modifiers = g$modifiers[1], f(g))))

ranking <- by_group(function(g) data.frame(fits = nrow(g), z_top3 = mean(g$z_top3), x2_top3 = mean(g$x2_top3), both_top3 = mean(g$both_top3),
  z_first = mean(g$place_z == 1), x2_first = mean(g$place_x2 == 1), both_top2 = mean(pmax(g$place_z, g$place_x2) <= 2), z_majority = mean(g$first_z > 0.5),
  x2_majority = mean(g$first_x2 > 0.5), share_z = mean(g$first_z), share_x2 = mean(g$first_x2), false = sum(g$false),
  change_sd = mean(g$change_sd), rhat_over_1.1 = mean(g$rhat_z > 1.1, na.rm = TRUE), divergent_fits = mean(g$divergent > 0), seconds = mean(g$seconds)))
show("Ranking:", ranking)
curves <- do.call(rbind, lapply(c("z", "x2", "direct"), function(n) by_group(function(g) { x <- g[paste(n, c("size", "correlation", "rmse", "covered", "width", "interval_score"), sep = "_")]
  names(x) <- c("size", "correlation", "rmse", "covered", "width", "interval_score")
  data.frame(curve = n, size = mean(x$size), median_size = median(x$size), correlation = median(x$correlation), rmse = mean(x$rmse), covered = mean(x$covered), width = mean(x$width), interval_score = mean(x$interval_score)) })))
show("Curves (z and x2: SHAP against their own true curve; direct: against the sum of the true curves). x2 is truly flat with one modifier:", curves)
write.csv(merge(ranking, curves), "two_modifiers_groups.csv", row.names = FALSE)

# points by region: z at -2, -1, 1, 2; x2 at -0.5, 0.5, 1.5
regions <- do.call(rbind, lapply(fits, function(f) do.call(rbind, lapply(c("z", "x2", "direct"), function(n) {
  p <- as.data.frame(f$out$points[[n]])
  by <- if (n == "x2") cut(f$out$rows$x2, c(-Inf, -0.5, 0.5, 1.5, Inf)) else cut(f$out$rows$z, c(-Inf, -2, -1, 1, 2, Inf))
  do.call(rbind, lapply(split(p, by), function(q) if (nrow(q)) data.frame(truth = mean(q$truth), estimate = mean(q$estimate),
    covered = mean(q$lower <= q$truth & q$truth <= q$upper), width = mean(q$upper - q$lower)))) -> t
  data.frame(rho = f$out$row$rho, modifiers = f$modifiers, curve = n, region = rownames(t), t)
}))))
by_region <- aggregate(cbind(truth, estimate, covered, width) ~ region + modifiers + rho + curve, regions, mean)
write.csv(by_region, "two_modifiers_regions.csv", row.names = FALSE)
show("Points by region (direct: by z):", by_region)
averages <- do.call(rbind, lapply(fits, function(f) data.frame(rho = f$out$row$rho, modifiers = f$modifiers, dataset = f$dataset, f$out$averages)))
averages$covered <- averages$lower <= averages$truth & averages$truth <= averages$upper
averages$width <- averages$upper - averages$lower
write.csv(averages, "two_modifiers_averages.csv", row.names = FALSE)
one <- aggregate(cbind(datasets = 1, rows, truth, estimate, covered, width) ~ region + modifiers + rho + modifier, averages, mean)
one$datasets <- aggregate(covered ~ region + modifiers + rho + modifier, averages, length)$covered
show("Average direct difference in each region (version 0.6): share of datasets whose 95% interval contains the true average:", one)

changes <- do.call(rbind, lapply(sort(unique(rows$rho)), function(r) {
  m <- merge(rows[rows$rho == r & rows$modifiers == 1, ], rows[rows$rho == r & rows$modifiers == 2, ], by = "dataset", suffixes = c("_1", "_2"))
  one <- function(name, x) setNames(data.frame(t(x)), paste0(name, c("", "_low", "_high")))
  data.frame(rho = r, pairs = nrow(m), one("z_top3", share_change(m$z_top3_1, m$z_top3_2)), one("z_size", paired(m$z_size_2 - m$z_size_1)),
             one("z_covered", paired(m$z_covered_2 - m$z_covered_1)), one("false", share_change(m$false_1, m$false_2)))
}))
show("Change when the second modifier is added, same datasets:", changes)
write.csv(changes, "two_modifiers_changes.csv", row.names = FALSE)
shares <- function(name, g) { w <- wilson(sum(g[[name]]), nrow(g)); data.frame(count = sum(g[[name]]), datasets = nrow(g), share = mean(g[[name]]), low = w[1], high = w[2]) }
both <- by_group(function(g) shares("both_top3", g))
both <- both[both$modifiers == 2, ]
false <- by_group(function(g) shares("false", g))
show("Both real pairs in the top three:", both)
show("False findings:", false)
if (any(rows$false)) { cat("\nWrong pairs with a majority:\n"); print(table(paste("rho", rows$rho, "modifiers", rows$modifiers, rows$wrong_pair)[rows$false])) }

crosses <- function(low, high, limit) any(low < limit & limit < high)
verdict <- function(name, holds, uncertain) cat(name, ": ", if (isTRUE(holds)) "holds" else "does not hold", if (uncertain) " (uncertain)", "\n", sep = "")
cat("\nRules", if (any(failed) || length(files) != 400) "(NOT FINAL: fits failed or are missing)", "\n")
verdict("1. Both modifiers found", all(both$share >= 0.80), crosses(both$low, both$high, 0.80))
verdict("2. The second does not hide the first", all(changes$z_top3 >= -0.10), crosses(changes$z_top3_low, changes$z_top3_high, -0.10))
verdict("3. Few false findings", all(false$share <= 0.10), crosses(false$low, false$high, 0.10))
verdict("4. The U-shape is drawn equally well", all(abs(changes$z_size) <= 0.10),
        crosses(changes$z_size_low, changes$z_size_high, 0.10) || crosses(changes$z_size_low, changes$z_size_high, -0.10))
