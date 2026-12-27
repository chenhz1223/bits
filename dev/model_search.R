# Not part of the installed package. Left out of v0.1.0 because it does not work yet:
# - return.mod() calls create.formula(), which does not exist, and never uses int.vars, so every model would be the same
# - it needs brms, which is not a dependency of the package, and grid.search() needs comprehenr and dplyr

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

