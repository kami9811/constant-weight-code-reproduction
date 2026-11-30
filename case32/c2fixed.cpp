// Enumerate fixed-coordinate restrictions of a hypothetical involution, and test the remaining orbit Gram.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <string>
using namespace std;int pc(int x){return __builtin_popcount((unsigned)x);}
struct Check{
 string name;int r,a,b,nf0,nm0,n,f,F,A,goal[16],d[27],G[27][27],L[29][29],mask[27],sa[27],sb[27],load[16]{},pairload[16][16]{},sz[27];vector<int> opt[27];long long nodes=0,full=0,cap;bool timeout=false;
 bool input(){if(!(cin>>name>>r>>a>>b>>nf0>>nm0))return false;n=26-r;f=26-2*r;F=32-2*(a+b);A=(1<<(14-2*a))-1;
  for(int i=0;i<n;i++)cin>>d[i];for(int i=0;i<n;i++)for(int j=0;j<n;j++)cin>>G[i][j];return true;}
 void setup(){int m=a+b;L[0][0]=m;L[0][1]=L[1][0]=L[1][1]=a;
  for(int j=0;j<F;j++)goal[j]=(A>>j&1)?10:11;
  for(int i=0;i<n;i++){sz[i]=i<f?1:2;
   for(int u=0;u<(1<<F);u++){
    int x=5+d[i]-pc(u&A),y=8-d[i]-pc(u&~A),sz1=pc(u);
    if(x<0||y<0||x>2*a||y>2*b)continue;
    if(i<f){if((x|y)&1)continue;}
    else{int k=8+(18-G[i][i]);bool good=false;
     for(int z=0;z<=a;z++){int q=k-z;if(q<0||q>b)continue;
      if((x-z)%2||(y-q)%2||x<z||y<q||z+(x-z)/2>a||q+(y-q)/2>b)continue;good=true;break;}
     if(!good)continue;
    }
    opt[i].push_back(u);
   }
  }
 }
 bool matrix(int t){ // Modular rank and square determinants, independent of floating arithmetic.
  int p=101,rows=t+2,norm=a+b;
  if(rows<norm)return true;int C[28][28],ix[28],ir=0,ip[101];ip[1]=1;for(int j=2;j<p;j++)ip[j]=p-p/j*ip[p%j]%p;
  for(int i=0;i<rows;i++){ix[i]=i;for(int j=0;j<rows;j++)C[i][j]=(L[i][j]%p+p)%p;}
  for(int j=0;j<rows;j++){int i=ir;while(i<rows&&!C[i][j])i++;if(i==rows)continue;
   swap(ix[ir],ix[i]);for(int k=0;k<rows;k++)swap(C[ir][k],C[i][k]);int iv=ip[C[ir][j]];
   for(int k=ir+1;k<rows;k++){int q=C[k][j]*iv%p;if(!q)continue;for(int l=j;l<rows;l++)C[k][l]=(C[k][l]+p*p-q*C[ir][l])%p;}
   if(++ir>norm)return false;
  }
  if(ir!=norm)return true;
  // Independent integral rows have a square Gram determinant in a square ambient factor.
  int det=1;for(int i=0;i<ir;i++)for(int j=0;j<ir;j++)C[i][j]=(L[ix[i]][ix[j]]+p)%p;
  for(int i=0;i<ir;i++){int j=i;while(j<ir&&!C[j][i])j++;if(j==ir)return true;
   if(i!=j){for(int k=i;k<ir;k++)swap(C[i][k],C[j][k]);det=p-det;}
   det=det*C[i][i]%p;int k=ip[C[i][i]];for(int h=i+1;h<ir;h++){int q=k*C[h][i]%p;for(int l=i;l<ir;l++)C[h][l]=(C[h][l]+p*p-q*C[i][l])%p;}}
  for(int j=1;j<p;j++)if(j*j%p==det)return true;return false;
 }
 bool pairwise(int i,int u){int k=i+2;int x=5+d[i]-pc(u&A),y=8-d[i]-pc(u&~A);
  if(i<f)x/=2,y/=2;sa[i]=x;sb[i]=y;L[k][0]=L[0][k]=x+y;L[k][1]=L[1][k]=x;
  for(int j=0;j<=i;j++){
    int z=pc(u&(j==i?u:mask[j]));int h=G[i][j];
    if(i<f&&j<f){if((h-z)%2)return false;h=(h-z)/2;}
    else if(i>=f&&j>=f)h-=2*z;else h-=z;
    int top=min(sz[i]*sa[j],sz[j]*x)+min(sz[i]*sb[j],sz[j]*y);
    int bot=max(0,sz[i]*sa[j]+sz[j]*x-sz[i]*sz[j]*a)+max(0,sz[i]*sb[j]+sz[j]*y-sz[i]*sz[j]*b);
    if(h<bot||h>top)return false;L[j+2][k]=L[k][j+2]=h;
  }
  return matrix(i+1);
 }
 void go(int i){
  if(++nodes>cap){timeout=true;return;} if(i==n){full++;return;}
  int remain=0;for(int j=i+1;j<n;j++)remain+=sz[j];
  for(int u:opt[i]){
   // Sort each set of interchangeable ordinary row-orbits descending. Columns are sorted descending by incidence prefix as seen from the high bits.
   if((i>nf0&&i<f)||(i>f+nm0))if(u>mask[i-1])continue;
   bool ok=true;for(int j=0;j<F&&ok;j++)if(u>>j&1)for(int h=j+1;h<F;h++)if(goal[j]==goal[h]&&!(u>>h&1)){
    bool equal=true;for(int k=0;k<i;k++)if(((mask[k]>>j)^(mask[k]>>h))&1){equal=false;break;}
    if(equal){ok=false;break;}}
   if(!ok)continue;
   for(int j=0;j<F&&ok;j++){int v=load[j]+sz[i]*(u>>j&1);if(v>goal[j]||v+remain<goal[j])ok=false;
    for(int h=0;h<j;h++){int z=pairload[j][h]+sz[i]*(u>>j&u>>h&1);
      if(z>5||z+remain<(goal[h]==10&&goal[j]==10?2:3))ok=false;}}
   if(!ok||!pairwise(i,u))continue;
   mask[i]=u;for(int j=0;j<F;j++){load[j]+=sz[i]*(u>>j&1);for(int h=0;h<j;h++)pairload[j][h]+=sz[i]*(u>>j&u>>h&1);}
   go(i+1);for(int j=0;j<F;j++){load[j]-=sz[i]*(u>>j&1);for(int h=0;h<j;h++)pairload[j][h]-=sz[i]*(u>>j&u>>h&1);}if(timeout)return;
  }
 }
};
int main(int argc,char**argv){long long lim=stoll(argv[1]);for(;;){Check c;if(!c.input())break;c.cap=lim;c.setup();c.go(0);cout<<c.name<<" "<<c.nodes<<" "<<c.full<<" "<<c.timeout<<endl;}}

