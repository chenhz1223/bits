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

create.formula <- function(data, outcome_variable, random_effect_column = NULL) {
  predictor_variables <- setdiff(names(data), c(outcome_variable, random_effect_column))
  if (is.null(random_effect_column)) {
    formula <- as.formula(paste(outcome_variable, "~", paste(predictor_variables, collapse = "+")))
  } else {
    formula <- as.formula(paste(outcome_variable, "~", paste(predictor_variables, collapse = "+"), "+", 
                               paste("(", 1, "|", random_effect_column, ")", sep = "")))
  }
  return(formula)
}

extract.independent.variables <- function(data, outcome_variable, random_effect_column = NULL) {
  independent_vars <- setdiff(names(data), c(outcome_variable, random_effect_column))
  if (is.null(random_effect_column)) {
    independent_vars <- independent_vars[!(independent_vars %in% outcome_variable)]
  }
  independent_matrix <- as.matrix(data[, independent_vars])
  return(independent_matrix)
}

calc.interaction <- function(data, outcome_variable, random_effect_column = NULL, power = 2.5,
                             base = 0.5, n_trees = 50){
  formula <- create.formula(data, outcome_variable, random_effect_column)
  X <- extract.independent.variables(data, random_effect_column)
  bart_model <- stan4bart(formula, data = data,
                          bart_args = list(power = power,
                          base = base, n_trees = n_trees))
  trees <- dbarts::extract(bart_model, "trees")
  tree.df <- trees %>% group_by(chain,sample,tree) %>% 
  mutate(n=n()) %>% ungroup() %>% group_by(chain,sample) %>%
  mutate(posterior_sample = cur_group_id(),not_remove=any(n>3)) %>% ungroup() %>% filter(not_remove)
  tree.df <- tree.df %>% mutate(tree_id = paste0(chain,"_",sample,"_",tree))
  shap.ints <- aperm(abind(py$run_shap_trees(tree.df,X),along=3),c(3,1,2))
  shap.ints.final<-apply(array_reshape(shap.ints, c(dim(shap.ints)[1]/n_trees,n_trees,ncol(X),ncol(X))),c(1,3,4),mean)

  var.int<-matrix(1:prod(dim(shap.ints.final)[2:3]),nrow=dim(shap.ints.final)[2],byrow=T)
  int.df<-as.data.frame(t(apply(shap.ints.final,c(1),c)))[,var.int[lower.tri(var.int)]]
  int.names<-var.int
  for (i in 1:ncol(var.int)){
    for (j in 1:nrow(var.int)){
      int.names[i,j]<-paste("V",as.character(i),":V",as.character(j),sep="")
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

