// Sorted l1 proximal map, soft-threshold score and their maximum.
// Column-major input. Code has no R headers or external dependencies.
#include <algorithm>
#include <cmath>
#include <vector>
#include <functional>
extern "C" void score_columns(double* x, int *dim, double *weights,
                          double *noise, double *out) {
  int n=dim[0], nc=dim[1], jmax=dim[2];
  std::vector<double> a(n), sums(n);
  std::vector<int> count(n);
  for (int k=0; k<nc; ++k) {
    for (int i=0; i<n; ++i) a[i]=std::fabs(x[k*n+i]);
    std::sort(a.begin(),a.end(),std::greater<double>());
    int top=0;
    // Pool adjacent blocks if their means violate decreasing order.
    for(int i=0; i<n; ++i) {
      sums[top]=a[i]-weights[i]; count[top]=1; ++top;
      while(top>1 && sums[top-2]*count[top-1]<sums[top-1]*count[top-2]) {
        sums[top-2]+=sums[top-1]; count[top-2]+=count[top-1]; --top;
      }
    }
    double sq=0;
    for (int h=0; h<top && sums[h]>0; ++h)
      sq+=sums[h]*sums[h]/count[h];
    double soft=0, raw=0;
    for (int j=0; j<=jmax; ++j) {
      double v=0;
      for (int i=0; i<n && a[i]>j; ++i) {
        double z=a[i]-j;
        v+=z*z;
      }
      if (j==0) raw=std::sqrt(v);
      soft=std::max(soft,std::sqrt(v)-noise[j]-j);
    }
    out[3*k]=std::sqrt(sq); out[3*k+1]=soft; out[3*k+2]=raw;
  }
}
