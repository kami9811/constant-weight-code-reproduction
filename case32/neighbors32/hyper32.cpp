// Exact small-subset hypermetric inequalities for the column Gram square.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>
#include <array>
using namespace std;
int minsq(int n,int s){if(!n)return s?10000000:0;int q=s/n,r=s%n;if(r<0){r+=n;--q;}return n*q*q+r*(2*q+1);}
extern "C" void hypermetric(int n,int fixed,int pairtest,int maxcoef,int ne,int nb,const int*ed,const int*base,const int*vec,int stride,uint8_t*out){
 const int m=fixed+1;struct Linear{array<int,10> z{};};vector<Linear> forms;
 auto gen=[&](auto&&self,Linear l,int i)->void{
  if(i==m){forms.push_back(l);return;}
  if(i==m-1){l.z[i]=1;self(self,l,i+1);return;}
  for(int t=-maxcoef;t<=maxcoef;t++)if(!pairtest||i!=m-2||t){l.z[i]=t;self(self,l,i+1);}
 };
 gen(gen,Linear{},0);int c[10],v[10],D[10][10]{},H[10][10],sw[10],sa[10],sb[10];
 auto read=[&](int i,const int*x){c[i]=x[0];v[i]=c[i]?x[1]:((1<<nb)-1-x[1]);sw[i]=0;
  for(int n=0;n<2*ne;n++)sw[i]+=(x[1]>>ed[n])&1;
  for(int j=0;j<i;j++)D[j][i]=D[i][j]=x[2+j];};
 for(int j=0;j<fixed;j++)read(j,base+j*stride);
 for(int a=0;a<n;a++){
  read(fixed,vec+a*stride);int na=14,nn=18;
  for(int j=0;j<m;j++){if(c[j])nn--;else na--;}
  for(int i=0;i<m;i++){
    int A=(c[i]?-1:1)+sw[i],B=9-c[i]-A;
    for(int j=0;j<m;j++)if(c[j])B-=D[i][j];else A-=D[i][j];sa[i]=A;sb[i]=B;
    for(int j=0;j<=i;j++){int f=0;for(int k=0;k<ne;k++){int u=ed[2*k],w=ed[2*k+1];f+=(v[i]>>u&1)*(v[j]>>w&1)+(v[i]>>w&1)*(v[j]>>u&1);}
     int val=(i==j?7:0)-6*D[i][j]+(c[i]==c[j]?1:-1)*((c[i]!=c[j]?-1:(c[i]?5:8))-f);
     for(int l=0;l<m;l++)val-=D[i][l]*D[j][l];H[i][j]=H[j][i]=val;
    }}
  out[a]=1;for(auto&l:forms){int A=0,B=0,h=0;for(int i=0;i<m;i++)if(l.z[i]){
    A+=sa[i]*l.z[i];B+=sb[i]*l.z[i];int s=H[i][i]*l.z[i];for(int j=0;j<i;j++)s+=2*l.z[j]*H[i][j];h+=s*l.z[i];}
   if(h<minsq(na,A)+minsq(nn,B)){out[a]=0;break;}}
 }
}

