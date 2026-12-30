# Saves trees and their Python scores as test files, so the C++ code can be checked after Python is removed.
# Run from the package folder: Rscript data-raw/save_python_scores.R
# Needs the R packages pkgload and reticulate, and the Python packages shap, numpy, pandas and tqdm
# Every case is simulated. x1 and x2 have their own effects, and x3 and x4 interact.
if (!requireNamespace("pkgload", quietly = TRUE)) stop("Install pkgload first.")
pkgload::load_all(".", quiet = TRUE)
reticulate::py_require(c("shap", "numpy", "pandas", "tqdm"))
bits_shap <- reticulate::import_from_path("bits_shap", path = "data-raw")

make_data <- function(n, p = 4) {
  d <- as.data.frame(matrix(rnorm(n * p), n, dimnames = list(NULL, paste0("x", 1:p))))
  d$site <- factor(sample(c("A", "B", "C"), n, TRUE))
  d$g <- factor(rep(1:10, length.out = n))
  d$y <- d$x1 + d$x2 + d$x3 * d$x4 + (d$site == "B") * d$x3 + rnorm(10)[d$g] + rnorm(n, 0, 0.5)
  d$yes <- as.integer(d$y > 0)
  d
}

# 4 chains, as in calc.interaction(), but short: only a few draws are saved
fit <- function(formula, data, power = 2.5, base = 0.5, groups) {
  trees <- list(power = power, base = base, n.trees = 50, keepTrees = TRUE)
  if (groups) {
    do.call(stan4bart::stan4bart, list(formula = formula, data = data, chains = 4, cores = 1, seed = 42, verbose = -1,
                                       iter = 400, warmup = 300, bart_args = trees))
  } else {
    do.call(dbarts::bart2, c(list(formula, data = data, n.chains = 4, n.threads = 1, n.burn = 300, n.samples = 100,
                                  seed = 42, verbose = FALSE), trees[c("power", "base", "n.trees", "keepTrees")]))
  }
}

# trees and Python scores for `n_draws` draws, spread over the 4 chains
save_case <- function(model, n_draws = 12) {
  X <- bart_predictors(model)
  trees <- as.data.frame(dbarts::extract(model, "trees"))
  draw <- (trees$chain - 1) * max(trees$sample) + trees$sample
  keep <- round(seq(1, max(draw), length.out = n_draws))
  trees$posterior_sample <- match(draw, keep)
  trees <- trees[!is.na(trees$posterior_sample), c("posterior_sample", "tree", "n", "var", "value")]
  rownames(trees) <- NULL
  list(trees = trees, X = X, scores = bits_shap$run_shap_trees(trees, X))
}

set.seed(2026)
d <- make_data(100)
wide <- make_data(100, p = 10)
long <- make_data(500)
ten <- reformulate(paste0("x", 1:10), "y")
invisible(capture.output(suppressWarnings(suppressMessages({
  cases <- list(
    "groups" = save_case(fit(y ~ bart(x1 + x2 + x3 + x4) + (1 | g), d, groups = TRUE)),
    "no groups" = save_case(fit(y ~ x1 + x2 + x3 + x4, d, groups = FALSE)),
    "yes/no outcome, groups" = save_case(fit(yes ~ bart(x1 + x2 + x3 + x4) + (1 | g), d, groups = TRUE)),
    "yes/no outcome, no groups" = save_case(fit(yes ~ x1 + x2 + x3 + x4, d, groups = FALSE)),
    "categorical predictor" = save_case(fit(y ~ bart(x1 + x3 + x4 + site) + (1 | g), d, groups = TRUE)),
    "predictor outside bart()" = save_case(fit(y ~ x1 + bart(x2 + x3 + x4) + (1 | g), d, groups = TRUE)),
    "usual BART trees, groups" = save_case(fit(y ~ bart(x1 + x2 + x3 + x4) + (1 | g), d, power = 2, base = 0.95, groups = TRUE)),
    "usual BART trees, no groups" = save_case(fit(y ~ x1 + x2 + x3 + x4, d, power = 2, base = 0.95, groups = FALSE)),
    "deeper trees" = save_case(fit(y ~ x1 + x2 + x3 + x4, d, power = 0.75, base = 0.95, groups = FALSE)),
    "2 predictors" = save_case(fit(y ~ x3 + x4, d, power = 2, base = 0.95, groups = FALSE)),
    "10 predictors" = save_case(fit(ten, wide, groups = FALSE)),
    "500 rows" = save_case(fit(y ~ bart(x1 + x2 + x3 + x4) + (1 | g), long, groups = TRUE), n_draws = 6)
  )
}))))

# made by hand: rows that sit exactly on a split, which go to the left branch
on_split <- data.frame(posterior_sample = 1, tree = 1, n = c(9, 6, 4, 2, 3, 2, 1), var = c(1, 2, -1, -1, 2, -1, -1),
                       value = c(0, 0, 1, -1, 0, -1, 1))
grid <- as.matrix(expand.grid(x1 = c(-1, 0, 1), x2 = c(-1, 0, 1)))
cases[["rows exactly on a split"]] <- list(trees = on_split, X = grid,
                                           scores = bits_shap$run_shap_trees(on_split, grid))

attr(cases, "made_with") <- c(shap = reticulate::import("shap")$`__version__`,
                              dbarts = as.character(packageVersion("dbarts")),
                              stan4bart = as.character(packageVersion("stan4bart")))
saveRDS(cases, "tests/testthat/fixtures/python_scores.rds", compress = "xz")
