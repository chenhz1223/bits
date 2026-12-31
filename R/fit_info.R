# What a saved fit says about itself, in fit$info. Fits saved before version 0.4 have no `info`, so read it with
# fit_info()

# The part that comes from the fitted model. It holds counts and names, and no values from the user's data
describe_model <- function(bart_model, formula, data) {
  grouped <- inherits(bart_model, "stan4bartFit")
  yes_no <- if (grouped) bart_model$family$family == "binomial" else bart_model$fit$control@binary
  package <- if (grouped) "stan4bart" else "dbarts"
  version <- function(name) as.character(utils::packageVersion(name))
  outcome <- column_names(paste(deparse(formula[[2]], backtick = TRUE), collapse = " "))
  list(versions = c(R = as.character(getRversion()), bits = version("bits"), dbarts = version("dbarts"),
                    if (grouped) c(stan4bart = version("stan4bart"))),
       package = package,
       outcome = outcome,
       outcome_type = if (yes_no) "yes/no" else "numeric",
       link = if (yes_no) "probit" else "identity",
       units = if (yes_no) "probit scale" else paste0("units of `", outcome, "`"),
       rows_left_out = nrow(data) - nrow(bart_predictors(bart_model)),
       divergent = if (grouped) count_divergent(bart_model$stan) else NA_integer_)
}

# In how many kept draws the sampler for the terms outside bart() failed to follow its path ("divergent transitions").
# stan4bart 0.0-13 records this but does not warn about it. `draws` has the parameters in its first dimension
count_divergent <- function(draws) {
  row <- match("divergent__", dimnames(draws)[[1]])
  if (is.na(row)) return(NA_integer_)
  as.integer(sum(draws[slice.index(draws, 1) == row]))
}

# `info` of a fit. For a fit from before version 0.4, what can be worked out is filled in, and the rest is NA
fit_info <- function(fit) {
  if (!is.null(fit$info)) {
    info <- fit$info
    if (is.null(info[["rows"]])) info$rows <- nrow(fit$X)  # fits from before `keep_trees` was added
    return(info)
  }
  chains <- length(fit$scale)
  draws <- nrow(fit$scores) / chains
  agrees <- identical(c(chains, draws) + 0, c(fit$settings$chains, fit$settings$draws) + 0)
  list(versions = NA, package = NA, outcome = NA, outcome_type = NA, link = NA, units = NA, rows = nrow(fit$X),
       rows_left_out = NA, divergent = NA, warnings = NA, chains = if (agrees) chains else NA,
       draws = if (agrees) draws else NA, method = "path-dependent SHAP", variables = NA,
       pairs = pair_table(names(fit$predictors)))
}

# The columns of `scores`: the name of each pair, and the numbers of its two predictors
scored_pairs <- function(fit) {
  if (is.null(fit$settings$pairs_with)) pair_table(names(fit$predictors)) else fit$info$pairs
}

# If only some pairs were scored, a line that says so. Otherwise NULL
some_pairs_line <- function(fit) {
  pairs_with <- fit$settings$pairs_with
  if (is.null(pairs_with)) return(NULL)
  paste0("Only pairs with ", paste0("`", pairs_with, "`", collapse = " or "), " were scored: ", ncol(fit$scores),
         " of ", choose(length(fit$predictors), 2),
         if (fit$settings$categories == "separate") ", without pairs of two categories of the same variable",
         ". Rankings are among these pairs only.")
}

# what the reader of a printed fit should know about the scores, one line each
info_lines <- function(info) {
  if (is.na(info$units)) {
    return("Saved with bits 0.3, which did not record the units of the scores or how many rows were left out.")
  }
  c(paste0("Scores are in the ", info$units, "."),
    if (info$rows_left_out > 0) paste0("Rows left out because of missing values: ", info$rows_left_out, "."),
    if (isTRUE(info$divergent > 0)) {
      paste0("The sampler had problems (divergent transitions) in ", info$divergent, " of ", info$chains * info$draws,
             " draws, so the terms outside bart() may be unreliable. A higher `adapt_delta` can reduce them. ",
             "The default is 0.8, so try 0.95 or 0.99.")
    },
    if (length(info$warnings) > 0) paste0("Warnings during the fit: ", length(info$warnings),
                                          ". They are kept in `info$warnings`."))
}

# Stops if a fit was made with `keep_trees = FALSE`. `what` is the function that needs the trees
check_trees <- function(fit, what) {
  if (is.null(fit$trees)) {
    stop(what, " needs the trees, and this fit was made with `keep_trees = FALSE`. Fit the model again with ",
         "`keep_trees = TRUE`.", call. = FALSE)
  }
}
