// Projection of (T-I)u onto the incidence rows, checked by integer column-intersection bounds.
#include <algorithm>
#include <array>
#include <cstdlib>
using namespace std;
int pc(int m){return __builtin_popcount((unsigned)m);}
extern "C" int trade_pair(int n,int ne,const int*edges,int c,int m,int d,int z,int ell){
 if(ell>(5)||ell<(c||d?3:2))return 0;
 int t=ell-4+(!c&&!d);int deg[26]{},D[26][26]{},x[26]{},y[26]{};
 for(int k=0;k<ne;k++){int i=edges[2*k],j=edges[2*k+1];deg[i]++;deg[j]++;D[i][j]++;D[j][i]++;}
 for(int i=0;i<n;i++){x[i]=m>>i&1;y[i]=z>>i&1;}
 int q=n,ab=ell-pc(m&z),a=10+c-pc(m)-ab,b=10+d-pc(z)-ab;
 if(min({a,b,ab,26-n-a-b-ab})<0)return 0;
 for(int j=0;j<ab;j++,q++)x[q]=y[q]=1;for(int j=0;j<a;j++,q++)x[q]=1;for(int j=0;j<b;j++,q++)y[q]=1;
 int xx[26]{},yy[26]{},Dxx=0,Dxy=0,Dyy=0,dx=0,dy=0;
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){xx[i]+=D[i][j]*(x[j]-!c);yy[i]+=D[i][j]*(y[j]-!d);}
 for(int i=0;i<n;i++){Dxx+=(x[i]-!c)*xx[i];Dxy+=(x[i]-!c)*yy[i];Dyy+=(y[i]-!d)*yy[i];dx+=x[i]*deg[i];dy+=y[i]*deg[i];}
 int A1=dx-1+!c,A2=dy-1+!d,B1=7+!c-A1,B2=7+!d-A2;
 int co[2][6]={{1,1,1,1,2,2},{-1,1,-2,2,-1,1}};
 for(int it=0;it<6;it++){int u=co[0][it],v=co[1][it],A0=u*A1+v*A2,B0=u*B1+v*B2;
  int norm0=u*u*(8+(c?5:8)-Dxx)+v*v*(8+(d?5:8)-Dyy)+2*u*v*((c==d?(c?5:8):1)-Dxy-8*t);
  for(int sa=-2;sa<=2;sa++)for(int sb=-2;sb<=2;sb++){
   int norm=norm0-2*(sa*A0+sb*B0)+14*sa*sa+18*sb*sb;
   if(norm<0)return 0;if(norm>24)continue;
   int A=A0-14*sa,B=B0-18*sb,L=3*(u+v)-5*sa-8*sb;
   int h1=-u+v*t-(c?sb:sa),h2=-v+u*t-(d?sb:sa);
   int target[26],normx=0,tx=0,ty=0,lo=999,hi=-999,plus=0,minus=0;
   for(int i=0;i<26;i++){
    int h=L-u*xx[i]-v*yy[i]-(sa-sb)*deg[i];normx+=h*h;tx+=h*x[i];ty+=h*y[i];target[i]=h-h1*x[i]-h2*y[i];
    lo=min(lo,target[i]);hi=max(hi,target[i]);plus+=max(0,target[i]);minus+=max(0,-target[i]);
   }
   tx-=(10+c)*h1+ell*h2;ty-=(10+d)*h2+ell*h1;
   int ar=A-(c?0:h1)-(d?0:h2),br=B-(c?h1:0)-(d?h2:0),rem=norm-h1*h1-h2*h2;
   if(rem<abs(ar)+abs(br)||(rem-ar-br)%2)return 0;
   bool possible=false;
   for(int na=max(0,-ar);na*2+ar+abs(br)<=rem&&!possible;na++)for(int nb=max(0,-br);2*(na+nb)+ar+br<=rem&&!possible;nb++){
    int pa=ar+na,pb=br+nb,P=pa+pb,Q=na+nb;
    if(lo< -Q||hi>P||plus>10*pa+11*pb||minus>10*na+11*nb)continue;
    if(tx<3*P-(!c)*pa-5*Q||tx>5*P-3*Q+(!c)*na)continue;
    if(ty<3*P-(!d)*pa-5*Q||ty>5*P-3*Q+(!d)*na)continue;
    int PA=pa+(!c)*max(0,h1)+(!d)*max(0,h2),QA=na+(!c)*max(0,-h1)+(!d)*max(0,-h2);
    P+=max(0,h1)+max(0,h2);Q+=max(0,-h1)+max(0,-h2);
    if(normx<8*norm+3*(P*P+Q*Q)-PA*PA-QA*QA-10*P*Q)continue;
    if(normx>6*norm+5*(P*P+Q*Q)-6*P*Q+2*PA*QA)continue;
    possible=true;
   }
   if(!possible)return 0;
  }
 }
 return 1;
}

