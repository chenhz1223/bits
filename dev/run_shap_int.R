# Not part of the installed package. Nothing uses it, and it does not work yet: it uses `trees`, which is not defined.
# It would also need py and r_to_py from reticulate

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
