// Tiny exact support kernels for candidate column pairs; all squared products use signed 128-bit integers.
#include <cstdint>
#include <cmath>
using i128=__int128;using u128=unsigned __int128;using i64=int64_t;
bool square(u128 a){u128 q=static_cast<u128>(sqrt(static_cast<long double>(a)));while(q*q>a)--q;while((q+1)*(q+1)<=a)++q;return q*q==a;}
extern "C" void edge_masks(int n,int dim,i64 den,i64 ra,i64 sf,const i64*base,const i64*rs,const int*lo,const int*hi,const uint8_t*allow,int nprime,const int*F,uint8_t*out){
 for(int j=0;j<n;j++){int bits=allow[j];int y=0;for(int l=lo[j];l<=hi[j]&&l<=6;l++){
  if(!(bits&(1<<l)))continue;i128 h=(i128)base[j]+den/8*l;i128 val=(i128)ra*rs[j]-h*h;
  if(val<0)continue;if(!val){y|=1<<l;continue;}if(dim<=1)continue;
  if(dim==2){if(val%sf==0&&square((u128)(val/sf)))y|=1<<l;continue;}
  bool ok=true;for(int z=0;z<nprime;z++){
   const int*p=F+z*56;int pr=p[0],av=p[1],au=p[2],target=p[3],dv=p[4],du=p[5];
   u128 a=val;int v=0;while(a%pr==0){v^=1;a/=pr;}int m=pr==2?8:pr,u=a%m;
   if(dim==4){if(dv!=v)continue;int q=(du*u)%m;if(pr==2?q!=1:p[7+q]!=0)continue;}
   int hs=pr==2?((au-1)/2)*((u-1)/2)+av*((u*u-1)/8)+v*((au*au-1)/8):av*v*((pr-1)/2)+v*p[6]+av*p[7+u];
   if((hs&1)!=target){ok=false;break;}
  }if(ok)y|=1<<l;
 }out[j]=y;}
}
