// Enumerate compressed binary columns subject to the exact class-subcode intersection bound.
#include <array>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <cstring>
using namespace std;
int comb2(int z){return z*(z-1)/2;}
bool feasible(int p,int s,int m,int e){if(m<2)return true;int N=32-p,t=m*(13-s),q=t/N,r=t%N;return comb2(m)*(5-s)-e>=N*comb2(q)+r*q;}
struct Job{
 int n,nb,p,ng,ne;const int *size,*types,*edges,*cats;int nc;
 vector<int> us,uid,sz,bids,gid,tw;vector<array<int,27>> options;int k[27]{},lo[28]{},hi[28]{};
 vector<uint8_t> out;
 Job(int nn,int b,int pp,int ee,const int*a,const int*t,const int*ed,int cc,const int*c):n(nn),nb(b),p(pp),ne(ee),size(a),types(t),edges(ed),cats(c),nc(cc){
  us.assign(t,t+n);sort(us.begin(),us.end());us.erase(unique(us.begin(),us.end()),us.end());ng=us.size();uid.resize(n);sz.assign(ng,0);bids.assign(ng,0);gid.assign(ng,-1);tw.resize(ng);
  for(int i=0;i<n;i++){int j=lower_bound(us.begin(),us.end(),t[i])-us.begin();uid[i]=j;sz[j]+=size[i];if(i<nb)bids[j]|=1<<i;else gid[j]=i-nb;tw[j]=__builtin_popcount((unsigned)t[i]);}
  options.resize(n-nb);
 }
 void run(){
  for(int b=0;b<(1<<nb);b++){int sb=__builtin_popcount((unsigned)b);int e0[26]{},e1[26]{};for(int a=0;a<ne;a++){int i=edges[2*a],j=edges[2*a+1];if(uid[i]!=uid[j])continue;if((b>>i&1)==(b>>j&1))((b>>i&1)?e1:e0)[uid[i]]++;}
   bool ok=true;for(int j=0;j<ng;j++){int g=gid[j],v=__builtin_popcount((unsigned)(b&bids[j])),lim=g<0?0:size[nb+g],nst=0;
    for(int x=0;x<=lim;x++)if(feasible(p+1,tw[j]+1,v+x,e1[j])&&feasible(p+1,tw[j],sz[j]-v-x,e0[j])){if(g>=0)options[g][nst]=x;nst++;}
    if(!nst){ok=false;break;}if(g>=0)k[g]=nst;
   }if(!ok)continue;int tot=n-nb;
   for(int j=tot-1;j>=0;j--){lo[j]=lo[j+1]+options[j][0];hi[j]=hi[j+1]+options[j][k[j]-1];}
   uint8_t val[27];for(int i=0;i<nb;i++)val[i]=(b>>i)&1;
   auto rec=[&](auto&&self,int j,int need)->void{if(need<lo[j]||need>hi[j])return;if(j==tot){out.insert(out.end(),val,val+n);return;}
    for(int h=0;h<k[j];h++){int x=options[j][h];if(need-x<lo[j+1])break;val[nb+j]=x;self(self,j+1,need-x);}};
   for(int c=0;c<nc;c++)rec(rec,0,cats[c]-sb);
  }
 }
};
extern "C" void* column_patterns(int n,int nb,int p,int ne,const int*size,const int*t,const int*edges,int nc,const int*c,size_t*count){
 Job q(n,nb,p,ne,size,t,edges,nc,c);q.run();*count=q.out.size()/n;uint8_t*ret=new uint8_t[q.out.size()+1];memcpy(ret,q.out.data(),q.out.size());return ret;}
extern "C" void free_patterns(void*p){delete[] (uint8_t*)p;}

