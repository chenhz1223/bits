#' @importFrom dplyr %>% group_by mutate ungroup cur_group_id summarize_all
#' @importFrom stan4bart stan4bart
#' @importFrom comprehenr to_list
#' @importFrom reticulate py r_to_py
#' @importFrom stats as.formula quantile reformulate terms
# stan4bart needs lme4 installed to run, but lists it only as optional
#' @importFrom lme4 glmerControl
NULL

# Python packages that inst/python/bits_shap.py needs. reticulate sets them up on first use
.onLoad <- function(libname, pkgname) {
  reticulate::py_require(c("shap", "numpy", "pandas", "tqdm"))
}

# load the package's own Python file
bits_shap <- function() {
  reticulate::import_from_path("bits_shap", path = system.file("python", package = "bits", mustWork = TRUE))
}

# run shapley values
run_shap_int <- function(tree_df, X, n_samples, avg_forest=T, combine_chains=T){ 
  X <- t(X)
  trees_class <- class(trees)[1]
  if (trees_class == "arviz.data.inference_data.InferenceData"){ 
    shap_ints <- py$return_shap_pymc(tree_df,X,n_samples=n_samples) 
  } 
  else if (trees_class=="data.frame"){
    shap_ints <- py$run_shap_trees(r_to_py(tree_df),r_to_py(as.data.frame(X)),n_samples = n_samples)
  } 
  else {
    return(NULL)
  }
  return(shap_ints)
}

separate_data <- function(formula, data) {
  formula_text <- as.character(formula)
  formula_text <- gsub("bart\\((.*?)\\)", "\\1", formula_text, perl = TRUE)
  new_formula <- as.formula(paste0(formula_text[2], formula_text[1], formula_text[3]))
  response <- as.character(new_formula[[2]])
  independent_terms <- attr(terms(new_formula, data = data), "term.labels")
  independent_terms <- independent_terms[!grepl("\\|", independent_terms, perl = TRUE)]
  dependent_matrix <- data[, response, drop = FALSE]
  independent_matrix <- data[, independent_terms, drop = FALSE]
  return(list(dependent_matrix, independent_matrix))
}

# the bart(...) part of a formula, or NULL if there is none
find_bart <- function(expr) {
  if (!is.call(expr)) return(NULL)
  if (identical(expr[[1]], as.name("bart"))) return(expr)
  for (part in as.list(expr)[-1]) {
    found <- find_bart(part)
    if (!is.null(found)) return(found)
  }
  NULL
}

# stop early, with a clear message, on input that would otherwise fail inside dbarts or stan4bart
check_input <- function(formula, data, uses_stan4bart) {
  outcome <- gsub("`", "", paste(deparse(formula[[2]]), collapse = " "))
  if (!outcome %in% names(data)) {
    stop("The outcome must be a column of `data`. Not found: ", outcome,
         ". Add a transformed outcome to `data` as a new column first.", call. = FALSE)
  }
  if (!is.numeric(data[[outcome]]) && !is.logical(data[[outcome]])) {
    stop("The outcome must be numeric. Code a yes/no outcome as 0 and 1.", call. = FALSE)
  }

  # the predictors to score: those inside bart(), or all of them if there is no bart()
  scored <- formula
  in_bart <- find_bart(formula[[3]])
  if (!is.null(in_bart)) scored[[3]] <- in_bart[[2]]
  scored <- attr(terms(scored, data = data), "term.labels")
  scored <- gsub("`", "", scored[!grepl("|", scored, fixed = TRUE)])
  unknown <- setdiff(scored, names(data))
  if (length(unknown) > 0) {
    stop("Each scored predictor must be a column of `data`. Not found: ", paste(unknown, collapse = ", "),
         ". Add transformed predictors and products to `data` as new columns first.", call. = FALSE)
  }

  # dbarts drops rows with missing values, but stan4bart fails on them unless only the outcome is missing
  if (uses_stan4bart) {
    used <- setdiff(intersect(c(scored, all.vars(formula)), names(data)), outcome)
    missing <- used[vapply(data[used], anyNA, logical(1))]
    if (length(missing) > 0) {
      stop("Missing values in: ", paste(missing, collapse = ", "),
           ". Remove those rows or fill in the values first.", call. = FALSE)
    }
  }
}

# The predictor table BART was fitted on. Tree variable numbers refer to its columns, so names must come from here
bart_predictors <- function(bart_model) {
  if (inherits(bart_model, "stan4bartFit")) X <- bart_model$bartData@x
  else X <- bart_model$fit$data@x
  if (ncol(X) < 2) stop("Interactions need at least 2 predictors inside bart().")
  return(X)
}

# BART fits a numeric outcome on a scale with range 1. This gives the factor back to the outcome's units, one per chain.
# stan4bart stores the range it used, which is not the range of the outcome itself. Yes/no outcomes are not rescaled
outcome_scale <- function(bart_model, n_chains) {
  if (inherits(bart_model, "stan4bartFit")) {
    if (bart_model$family$family == "binomial") return(rep(1, n_chains))
    return(as.numeric(bart_model$range.bart["max", ] - bart_model$range.bart["min", ]))
  }
  if (bart_model$fit$control@binary) return(rep(1, n_chains))
  rep(diff(range(bart_model$fit$data@y)), n_chains)
}

#' Score variable interactions with BART
#'
#' Fits a Bayesian additive regression trees (BART) model and scores how strongly each pair of
#' predictors interacts, using SHAP interaction values. There is one score per pair for each
#' posterior draw, so the spread of the draws shows how uncertain the score is.
#'
#' @param formula A model formula. To model groups, put the predictors inside `bart()` and add a
#'   group term, such as `y ~ bart(x1 + x2) + (1 | clinic)`. Without groups, use `y ~ x1 + x2`.
#' @param data A data frame with the variables in `formula`.
#' @param power,base Settings of the tree prior. A split at depth d has prior probability
#'   `base / (1 + d)^power`, so a larger `power` or a smaller `base` gives smaller trees.
#' @param n_trees Number of trees in each posterior draw.
#'
#' @details
#' **Model.** If the formula has a term outside `bart()`, the model is fitted with
#' [stan4bart::stan4bart()]. Otherwise it is fitted with [dbarts::bart2()]. Both use 4 chains, with
#' 1000 warm-up and 1000 kept draws each, and a fixed seed of 42.
#'
#' **Score.** For each draw, the signed SHAP interaction values of a pair are added over the trees.
#' The score is the absolute value of that sum, averaged over the observations. Effects that cancel
#' between trees therefore do not count. A draw whose trees cannot hold an interaction scores 0.
#'
#' **Reading the scores.**
#' * A score is never negative, and noise makes it larger than 0 even when a pair does not
#'   interact. Compare pairs with each other instead of testing whether a score is above 0.
#' * Scores are in the units of the outcome, so they change if you change its units. Compare pairs
#'   within one model, not between models with different outcomes.
#' * SHAP splits an interaction equally between the two variables. A score covers one half.
#'
#' **Limits.**
#' * Only predictors inside `bart()` are scored. A predictor outside it enters as a straight line.
#' * A categorical predictor is scored one category at a time, such as `site.B : x1`, so
#'   categories of the same predictor also appear as pairs.
#' * A yes/no outcome must be coded 0 and 1. Its scores are on the probit scale.
#' * Transformations such as `log(x1)` and products such as `x1 * x2` are not supported for the
#'   outcome or the scored predictors. Add them to `data` as columns first.
#' * Rows with a missing outcome are dropped. Rows with missing predictors are dropped if the model
#'   has nothing outside `bart()`. Otherwise the function stops and names the columns.
#'
#' The first run in a session may download Python packages through
#' \href{https://rstudio.github.io/reticulate/}{reticulate}.
#'
#' @return A data frame with one row per posterior draw (4000) and one column per pair, named like
#'   `x2 : x1`.
#'
#' @references
#' Chipman HA, George EI, McCulloch RE (2010). BART: Bayesian additive regression trees.
#' *The Annals of Applied Statistics*, 4(1), 266-298. \doi{10.1214/09-AOAS285}
#'
#' Lundberg SM, et al. (2020). From local explanations to global understanding with explainable AI
#' for trees. *Nature Machine Intelligence*, 2, 56-67. \doi{10.1038/s42256-019-0138-9}
#'
#' @examplesIf interactive()
#' # x3 and x4 interact, and each of 10 clinics has its own level
#' set.seed(1)
#' d <- data.frame(x1 = rnorm(200), x2 = rnorm(200), x3 = rnorm(200), x4 = rnorm(200),
#'                 clinic = factor(rep(1:10, 20)))
#' d$y <- d$x1 + d$x2 + d$x3 * d$x4 + rnorm(10)[d$clinic] + rnorm(200, 0, 0.3)
#'
#' scores <- calc.interaction(y ~ bart(x1 + x2 + x3 + x4) + (1 | clinic), d)
#'
#' # average score of each pair, highest first
#' sort(colMeans(scores), decreasing = TRUE)
#'
#' # 95% interval for the score of one pair
#' quantile(scores[["x4 : x3"]], c(0.025, 0.975))
#' @export
calc.interaction <- function(formula, data, power = 2.5,
                             base = 0.5, n_trees = 50){
  formula_tmp <- paste0(as.character(formula)[2], as.character(formula)[1],as.character(formula)[3])
  # stan4bart needs a term outside bart(), such as (1 | group). If there is none, use bart2 instead
  term_labels <- attr(terms(formula, data = data), "term.labels")
  in_bart <- grepl("^bart\\(", term_labels)
  has_groups <- any(grepl("|", term_labels, fixed = TRUE))
  uses_bart2 <- !has_groups && (all(in_bart) || !any(in_bart))
  check_input(formula, data, uses_stan4bart = !uses_bart2)
  if (uses_bart2){
    predictors <- names(separate_data(formula,data)[[2]])
    bart_formula <- reformulate(paste0("`", predictors, "`"), response = formula[[2]])
    # same chains, iterations and seed as the stan4bart call below
    bart_model <- dbarts::bart2(bart_formula, data = data, power = power, base = base, n.trees = n_trees,
                        n.chains = 4, n.threads = 4, n.burn = 1000, n.samples = 1000,
                        seed = 42, keepTrees = TRUE)
  }
  else{
      eval(parse(text = paste0("bart_model <- stan4bart(formula=", formula_tmp, ",data,",
                           "cores = 4, seed = 42, verbose = 1, ",
                           "bart_args= list(power=", power, ",base=", base, ",n.trees=",n_trees, 
                           ",keepTrees=T",
                           "))")))
  }
  X <- bart_predictors(bart_model)
  trees <- dbarts::extract(bart_model, "trees")
  # keep every draw: one whose trees cannot hold an interaction scores 0
  tree.df <- trees %>% group_by(chain,sample) %>%
    mutate(posterior_sample = cur_group_id()) %>% ungroup()
  tree.df <- tree.df %>% mutate(tree_id = paste0(chain,"_",sample,"_",tree))
  # one score per draw and pair: |sum of signed SHAP values over trees|, averaged over observations
  shap.ints.final <- bits_shap()$run_shap_trees(tree.df,X)
  # put the scores in the outcome's units. Rows are draws, and each draw uses the factor of its chain
  draw_chain <- tree.df$chain[match(seq_len(dim(shap.ints.final)[1]), tree.df$posterior_sample)]
  shap.ints.final <- shap.ints.final * outcome_scale(bart_model, max(draw_chain))[draw_chain]
  var.int<-matrix(1:prod(dim(shap.ints.final)[2:3]),nrow=dim(shap.ints.final)[2],byrow=T)
  int.df<-as.data.frame(t(apply(shap.ints.final,c(1),c)))[,var.int[lower.tri(var.int)],drop=FALSE]
  int.names<-var.int
  for (i in 1:ncol(var.int)){
    for (j in 1:nrow(var.int)){
      int.names[i,j]<-paste(as.character(colnames(X)[i])," : ",as.character(colnames(X)[j]),sep="")
    }
  }
  colnames(int.df)<-int.names[lower.tri(var.int)]
  return(int.df)
}

bart_explain <- function(bart_model, dat.orig){
  trees <- dbarts::extract(bart_model, "trees")
  # keep every draw: one whose trees cannot hold an interaction scores 0
  tree.df <- trees %>% group_by(chain,sample) %>%
    mutate(posterior_sample = cur_group_id()) %>% ungroup()
  tree.df <- tree.df %>% mutate(tree_id = paste0(chain,"_",sample,"_",tree))
  
  X <- as.matrix(dat.orig[, colnames(bart_predictors(bart_model)), drop = FALSE])
  
  # one score per draw and pair: |sum of signed SHAP values over trees|, averaged over observations
  shap.ints.final <- bits_shap()$run_shap_trees(tree.df,X)
  # put the scores in the outcome's units. Rows are draws, and each draw uses the factor of its chain
  draw_chain <- tree.df$chain[match(seq_len(dim(shap.ints.final)[1]), tree.df$posterior_sample)]
  shap.ints.final <- shap.ints.final * outcome_scale(bart_model, max(draw_chain))[draw_chain]
  var.int<-matrix(1:prod(dim(shap.ints.final)[2:3]),nrow=dim(shap.ints.final)[2],byrow=T)
  int.df<-as.data.frame(t(apply(shap.ints.final,c(1),c)))[,var.int[lower.tri(var.int)],drop=FALSE]
  int.names<-var.int
  for (i in 1:ncol(var.int)){
    for (j in 1:nrow(var.int)){
      int.names[i,j]<-paste(as.character(colnames(X)[i]),":",as.character(colnames(X)[j]),sep="")
    }
  }
  colnames(int.df)<-int.names[lower.tri(var.int)]
  return(int.df)
}

return.mod<-function(dat, int.vars, outcome_variable, random_effect_column = NULL){
  mod<-brm(formula <- create.formula(data, outcome_variable, random_effect_column),seed=42, prior=prior(normal(0,5)), cores=4,  data=dat, refresh=0)
  mod<-add_criterion(mod,c("loo", "waic"))
  return(mod)
}

return.int<-function(int.df,qT_,pT){
  threshold<-quantile(as.vector(as.matrix(int.df)),qT_)
  int.extract<-do.call(c,as.vector(int.df %>% summarize_all(function(x){mean(x>=threshold)>pT})))
  return(names(int.extract[int.extract]))
}

int.var2txt<-function(int.vars){
  if (length(int.vars)>0){
    int.txt<-paste(paste(int.vars,collapse="+")," + ")
  } else {
    int.txt <- ""
  }
  return(int.txt)
}

grid.search<-function(int.df, dat, outcome_variable, random_effect_column = NULL, pT=0., qT= seq(0.3,1.,by=0.05)){
  interactions<-to_list(for (qT_ in qT) return.int(int.df, qT_, pT))
  names(interactions)<-as.character(qT)
  new_interactions<-interactions[!duplicated(interactions)]
  for (nm in names(new_interactions)){
    new_interactions[[nm]]<-int.var2txt(new_interactions[[nm]])
  }
  new_interactions[["NULL"]]<-""
  mods<-to_list(for (int.vars in new_interactions) return.mod(dat, int.vars, outcome_variable, random_effect_column))  # algorithm="meanfield", tol_rel_obj=1e-6, iter=10000)
  names(mods)<-c(unlist(new_interactions)[1:(length(new_interactions)-1)],"NULL")
  return(mods)
}

