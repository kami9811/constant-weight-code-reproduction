// Enumerate short vectors of a parity coset in a real Cholesky factor, used only to propose exactly checked cuts.
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <vector>
#include <cstring>
using namespace std;
extern "C" int parity_vectors(int n,const double*r,const int*par,int bound,int maxout,int maxnodes,int*ans){
 vector<int> a(n);int count=0,visits=0;
 auto go=[&](auto&&self,int i,double left)->void{
  if(count>=maxout||visits++>=maxnodes)return;
  if(i<0){memcpy(ans+n*count++,a.data(),sizeof(int)*n);return;}
  double s=0;for(int j=i+1;j<n;j++)s+=r[i*n+j]*a[j];
  double center=-s/r[i*n+i],width=sqrt(max(left,0.0))/r[i*n+i]+1.e-6;
  int lo=ceil(center-width),hi=floor(center+width);
  int near=2*(int)round((center-par[i])/2)+par[i];
  for(int k=0;k<=hi-lo+2;k++){
   int x=near+(k%2?(k+1):-k);
   if(x<lo||x>hi)continue;a[i]=x;double q=s+r[i*n+i]*x;
   if(left>=q*q-1.e-6)self(self,i-1,left-q*q);
  }};
 go(go,n-1,bound+1.e-5);return count;
}

