#include <algorithm>
#include <cmath>
#include <vector>
// Stable marginal log likelihoods for sparse normal means.
// Cache cubic Lagrange coefficients on a uniform grid and aggregate
// interpolation weights within each column before looping over priors.
static double addlog(double a,double b){
 if(a<b)std::swap(a,b);
 return a+std::log1p(std::exp(b-a));
}
extern "C" void evidence(double* x, int* dims, double* out){
 const int n=dims[0], nc=dims[1], J=dims[2], P=(J+1)*12;
 const double h=1./32;
 double mx=0;
 for(int i=0;i<n*nc;i++)mx=std::max(mx,std::fabs(x[i]));
 const int bins=4+int(mx/h);
 std::vector<double> table(bins*P), hist(bins), ll(P);
 for(int i=0;i<bins;++i){
   double y=(i-1)*h;
   double broad=-std::log(n)-std::log(37.)/2+18*y*y/37;
   for(int j=0;j<=J;++j){
     double p=std::ldexp(1.,-j);
     for(int k=1;k<=12;++k){
       double a=k*.5;
       double f=std::log1p(-1./n)+addlog(std::log1p(-p),std::log(p)-a*a/2+(std::fabs(y*a)+std::log1p(std::exp(-2*std::fabs(y*a)))-std::log(2.)));
       table[i*P+j*12+k-1]=addlog(broad,f);
     }
   }
 }
 for(int col=0;col<nc;++col){
   std::fill(hist.begin(),hist.end(),0.);
   for(int j=0;j<n;++j){
     double t=std::fabs(x[col*n+j])/h; int i=int(t); t-=i;
     hist[i]-=t*(t-1)*(t-2)/6;
     hist[i+1]+=(t+1)*(t-1)*(t-2)/2;
     hist[i+2]-=(t+1)*t*(t-2)/2;
     hist[i+3]+=(t+1)*t*(t-1)/6;
   }
   std::fill(ll.begin(),ll.end(),0.);
   for(int i=0;i<bins;++i)if(hist[i]!=0){
     for(int j=0;j<P;++j)ll[j]+=hist[i]*table[i*P+j];
   }
   double best=*std::max_element(ll.begin(),ll.end()), sm=0;
   for(double a:ll)sm+=std::exp(a-best);
   out[col]=best+std::log(sm/P);
 }
}
