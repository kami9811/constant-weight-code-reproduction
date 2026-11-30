#include <cstdint>
using U=unsigned __int128;
extern "C" void allowed_local(int n,const uint64_t*lo,const uint64_t*hi,int count,const int*r,unsigned char*out){
 for(int i=0;i<n;i++){U v=U(lo[i])+(U(hi[i])<<64);bool valid=true;
  for(int t=0;t<count&&valid;t++){const int*row=r+52*t;int p=row[0],mask=row[1],j;
   if(p==2){int k=lo[i]?__builtin_ctzll(lo[i]):64+__builtin_ctzll(hi[i]);j=4*(k&1)+int((v>>k)&7)/2;}
   else{U z=v;int e=0,u=z%p;while(!u){z/=p;e^=1;u=z%p;}j=2*e+row[2+u];}
   valid=bool(mask&(1<<j));}
  out[i]=valid;}}

