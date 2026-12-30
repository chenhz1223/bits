// The change of each prediction from no treatment to treatment, rows x draws, from the trees that contain the treatment.
// Trial code for this study, not part of bits. A tree is stored parent, left branch, right branch; x <= value goes left
#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::export]]
NumericMatrix direct(IntegerVector draw, IntegerVector var, NumericVector value, NumericMatrix X, int ndraw, int trt, NumericVector lo_hi, int first, NumericVector scale){
  int n=X.nrow(); NumericMatrix out(n,ndraw); int N=var.size(), i=0;
  std::vector<int> r;
  while(i<N){ // one tree in preorder
    int s=i, need=1; bool has=false; r.assign(1,0); std::vector<int> st;
    int j=i; std::vector<int> right(1,0); std::vector<int> stack; right.clear();
    while(need>0){ int id=j-s; right.push_back(-1); if(var[j]>0){need++; if(var[j]==trt) has=true; stack.push_back(id);} else {need--; if(need>0){right[stack.back()]=id+1; stack.pop_back();}} j++; }
    if(has){ int d=draw[s]-first; double sc=scale[d];
      for(int k=0;k<n;k++) for(int t=0;t<2;t++){ int p=0; while(var[s+p]>0){ double x= var[s+p]==trt? lo_hi[t] : X(k,var[s+p]-1); p = x<=value[s+p]? p+1 : right[p]; } out(k,d)+=(t?1:-1)*sc*value[s+p]; } }
    i=j; }
  return out; }
