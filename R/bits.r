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

# The predictor table BART was fitted on. Tree variable numbers refer to its columns, so names must come from here
bart_predictors <- function(bart_model) {
  if (inherits(bart_model, "stan4bartFit")) X <- bart_model$bartData@x
  else X <- bart_model$fit$data@x
  if (ncol(X) < 2) stop("Interactions need at least 2 predictors inside bart().")
  return(X)
}

#' @export
calc.interaction <- function(formula, data, power = 2.5,
                             base = 0.5, n_trees = 50){
  formula_tmp <- paste0(as.character(formula)[2], as.character(formula)[1],as.character(formula)[3])
  # stan4bart needs a term outside bart(), such as (1 | group). If there is none, use bart2 instead
  term_labels <- attr(terms(formula, data = data), "term.labels")
  in_bart <- grepl("^bart\\(", term_labels)
  has_groups <- any(grepl("|", term_labels, fixed = TRUE))
  if (!has_groups && (all(in_bart) || !any(in_bart))){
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

