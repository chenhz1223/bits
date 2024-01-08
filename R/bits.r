library(reticulate)
library(dbarts)
library(abind)
library(stan4bart)
library(tidyverse)
library(comprehenr)

# Load python module
source_python("./python/bits.py")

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

#' @export
calc.interaction <- function(formula, data, power = 2.5,
                             base = 0.5, n_trees = 50){
  X_df <- separate_data(formula,data)[[2]]
  X <- as.matrix(X_df)
  formula_tmp <- paste0(as.character(formula)[2], as.character(formula)[1],as.character(formula)[3])
  # if the formula does not have random effects, then we use bart instead of stan4bart
  if (is.null(attr(terms(formula, data = data), "term.labels"))){
    bart_model <- bart(formula = formula_tmp, data = data, 
                       power = power, base = base, n_trees = n_trees, keepTrees = TRUE)
  }
  else{
      eval(parse(text = paste0("bart_model <- stan4bart(formula=", formula_tmp, ",data,",
                           "cores = 4, seed = 42, verbose = 1, ",
                           "bart_args= list(power=", power, ",base=", base, ",n_trees=",n_trees, 
                           ",keepTrees=T",
                           "))")))
  }
  trees <- dbarts::extract(bart_model, "trees")
  tree.df <- trees %>% group_by(chain,sample,tree) %>% 
    mutate(n=n()) %>% ungroup() %>% group_by(chain,sample) %>%
    mutate(posterior_sample = cur_group_id(),not_remove=any(n>3)) %>% ungroup() %>% filter(not_remove)
  tree.df <- tree.df %>% mutate(tree_id = paste0(chain,"_",sample,"_",tree))
  shap.ints <- aperm(abind(py$run_shap_trees(tree.df,X),along=3),c(3,1,2))
  shap.ints.final<-apply(array_reshape(shap.ints,
                                       c(dim(shap.ints)[1]/n_trees,n_trees,ncol(X),ncol(X))),c(1,3,4),mean)
  var.int<-matrix(1:prod(dim(shap.ints.final)[2:3]),nrow=dim(shap.ints.final)[2],byrow=T)
  int.df<-as.data.frame(t(apply(shap.ints.final,c(1),c)))[,var.int[lower.tri(var.int)]]
  int.names<-var.int
  for (i in 1:ncol(var.int)){
    for (j in 1:nrow(var.int)){
      int.names[i,j]<-paste(as.character(names(X_df)[i])," : ",as.character(names(X_df)[j]),sep="")
    }
  }
  colnames(int.df)<-int.names[lower.tri(var.int)]
  return(int.df)
}

bart_explain <- function(bart_model, dat.orig){
  trees <- dbarts::extract(bart_model, "trees")
  tree.df <- trees %>% group_by(chain,sample,tree) %>% 
    mutate(n=n()) %>% ungroup() %>% group_by(chain,sample) %>%
    mutate(posterior_sample = cur_group_id(),not_remove=any(n>3)) %>% ungroup() %>% filter(not_remove)
  tree.df <- tree.df %>% mutate(tree_id = paste0(chain,"_",sample,"_",tree))
  n_trees <- max(unique(tree.df$tree))
  
  dat <- dat.orig %>% select(names(bart_model[["frame"]])) 
  to_rm <- c(as.character(bart_model[["formula"]][[2]]), names(dat)[ncol(dat)])
  X_df <- dat[,!colnames(dat) %in% to_rm]
  X <- as.matrix(X_df)
  
  shap.ints <- aperm(abind(py$run_shap_trees(tree.df,X),along=3),c(3,1,2))
  shap.ints.final<-apply(array_reshape(shap.ints,
                                       c(dim(shap.ints)[1]/n_trees,n_trees,ncol(X),ncol(X))),c(1,3,4),mean)
  var.int<-matrix(1:prod(dim(shap.ints.final)[2:3]),nrow=dim(shap.ints.final)[2],byrow=T)
  int.df<-as.data.frame(t(apply(shap.ints.final,c(1),c)))[,var.int[lower.tri(var.int)]]
  int.names<-var.int
  for (i in 1:ncol(var.int)){
    for (j in 1:nrow(var.int)){
      int.names[i,j]<-paste(as.character(names(X_df)[i]),":",as.character(names(X_df)[j]),sep="")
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

