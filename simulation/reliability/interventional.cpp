// Interventional pair values, computed from the leaves of the trees. Trial code for this study, not part of bits.
// Every row serves as foreground and background. Checked against the definition on the saved models of bits 0.3.0
#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <map>
using namespace Rcpp;
struct Cond{int col,place;double lo,hi;};
struct Ctx{const int*var;const double*val;const NumericMatrix&X;const int*pred;double*out;int n,p;std::vector<double> fact;};
static double w(int a,int b,Ctx&c){return c.fact[a]*c.fact[b]/c.fact[a+b+1];}
static int walk(int node,std::vector<int> P,std::vector<Cond> C,Ctx&c){
  if(c.var[node]<0){int d=P.size(); if(d<2) return node+1;
    std::vector<int> m(c.n,(1<<d)-1); for(auto&k:C) for(int i=0;i<c.n;i++){double x=c.X(i,k.col); if(!(x>k.lo&&x<=k.hi)) m[i]&=~(1<<k.place);}
    std::map<int,double> cnt; for(int i=0;i<c.n;i++) cnt[m[i]]+=1.0/c.n;
    int full=(1<<d)-1; std::map<int,std::vector<double>> res;
    for(auto&F:cnt){std::vector<double> v(d*d,0.0); for(auto&R:cnt){ if((F.first|R.first)!=full) continue; int A=F.first&~R.first,B=R.first&~F.first;
        int a=__builtin_popcount(A),b=__builtin_popcount(B); for(int j=0;j<d;j++)for(int k=0;k<j;k++){ bool ja=A>>j&1,jb=B>>j&1,ka=A>>k&1,kb=B>>k&1; if(!(ja||jb)||!(ka||kb)) continue;
          double q; if(ja&&ka) q=w(a-2,b,c); else if(jb&&kb) q=w(a,b-2,c); else q=-w(a-1,b-1,c); v[j*d+k]+=0.5*c.val[node]*q*R.second;}} res[F.first]=v;}
    for(int j=0;j<d;j++)for(int k=0;k<j;k++){int u=std::max(P[j],P[k])-1,l=std::min(P[j],P[k])-1; double*o=c.out+(size_t)c.n*(u+(size_t)c.p*l); for(int i=0;i<c.n;i++) o[i]+=res[m[i]][j*d+k];}
    return node+1;}
  int col=c.var[node]-1,pr=c.pred[col]; size_t pl=0; while(pl<P.size()&&P[pl]!=pr)pl++; if(pl==P.size())P.push_back(pr);
  auto L=C,R=C; L.push_back({col,(int)pl,R_NegInf,c.val[node]}); R.push_back({col,(int)pl,c.val[node],R_PosInf});
  int nx=walk(node+1,P,L,c); return walk(nx,P,R,c);}
// signed values, rows x p x p x draws if signed_out, else draws x p x p mean absolute
// [[Rcpp::export]]
NumericVector iv(IntegerVector draw,IntegerVector var,NumericVector value,NumericMatrix X,IntegerVector pred,int n_draws,bool signed_out){
  int n=X.nrow(),p=max(pred); std::vector<double> buf((size_t)n*p*p); Ctx c{var.begin(),value.begin(),X,pred.begin(),buf.data(),n,p,{}};
  c.fact.push_back(1); for(int i=1;i<40;i++)c.fact.push_back(c.fact[i-1]*i);
  NumericVector out=signed_out?NumericVector(Dimension(n*p*p,n_draws)):NumericVector(Dimension(n_draws,p,p));
  int i=0,N=var.size(); while(i<N){int d=draw[i]; std::fill(buf.begin(),buf.end(),0.0); while(i<N&&draw[i]==d) i=walk(i,{},{},c);
    if(signed_out) std::copy(buf.begin(),buf.end(),out.begin()+(size_t)n*p*p*(d-1)); else for(int u=0;u<p;u++)for(int l=0;l<u;l++){double s=0; for(int r=0;r<n;r++) s+=std::fabs(buf[r+(size_t)n*(u+(size_t)p*l)]); out[d-1+n_draws*(u+(size_t)p*l)]=out[d-1+n_draws*(l+(size_t)p*u)]=s/n;}}
  return out;}
