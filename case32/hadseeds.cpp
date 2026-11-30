// Constructive search around independently switched order-32 Hadamard bases.
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdint>
#include <fstream>
#include <numeric>
#include <random>
#include <vector>
#include <unordered_set>
#include <unordered_map>
#include "near25.hpp"
using namespace std;
using W=uint32_t;using U=uint64_t;
int wt(W x){return __builtin_popcount(x);}
struct S{
 mt19937 pr;vector<W> H,base;unordered_set<W>seen;
 S(int seed):pr(seed),H(32){for(int i=0;i<32;i++)for(int j=0;j<32;j++)if(wt(i&j)%2)H[i]|=W(1)<<j;}
 int pick(int n){return pr()%n;}
 void switchH(){for(int tr=0;tr<400;tr++){int i=pick(32),j=pick(32),k=pick(32);if(i==j||i==k||j==k)continue;
 W u=H[i]^H[j]^H[k];auto it=find_if(H.begin(),H.end(),[u](W v){return v==u||v==~u;});if(it==H.end())continue;
 int l=it-H.begin();W a=H[i]^H[j],b=H[i]^H[k];if(pick(2))a=~a;if(pick(2))b=~b;
 W field=a&b;for(int z:{i,j,k,l})H[z]^=field;return;}}
 int score(W v){int s=0;for(W x:H){int k=wt(v^x);s+=k==13||k==19;}return s;}
 W flip(){int i=pick(32),j=(i+1+pick(31))%32;return (W(1)<<i)|(W(1)<<j);}
 W nearby(){W t=pr();if(!(wt(t)%2))t^=1;W b=t;int sb=score(t),s=sb;
 for(int i=0;i<3500;i++){W p=t^flip();int z=score(p);if(z>sb){b=p;sb=z;}if(z>=s||(pick(1000)<(i%500<100?100:4))){s=z;t=p;}if(i%500==499){t=b^flip()^flip();s=score(t);}if(sb>=23)break;}return b;}
 struct Cand{W word,bad;array<unsigned char,32>e;};
 vector<Cand> candidates(int q,int trials){
 int n=base.size();vector<int> ix(n);iota(ix.begin(),ix.end(),0);
 unordered_set<W> words;vector<Cand> out;array<U,65536> lo,hi;
 for(int it=0;it<trials;it++){shuffle(ix.begin(),ix.end(),pr);const int k=7;array<U,32> f{};
 U tar=13;for(int j=0;j<32;j++)f[j]=1;
 for(int i=0;i<k;i++){U u=U(1)<<(5*(i+1));tar+=5*u;for(int j=0;j<32;j++)if(base[ix[i]]>>j&1)f[j]+=u;}
 lo[0]=hi[0]=0;unordered_multimap<U,int> table;table.reserve(90000);table.emplace(0,0);
 for(int i=1;i<65536;i++){int j=__builtin_ctz(i),h=i&(i-1);lo[i]=lo[h]+f[j];hi[i]=hi[h]+f[16+j];table.emplace(lo[i],i);}
 for(int i=0;i<65536;i++){auto ran=table.equal_range(tar-hi[i]);for(auto jt=ran.first;jt!=ran.second;++jt){
 W x=W(i)<<16|W(jt->second);if(wt(x)!=13||!words.insert(x).second)continue;
 if(find(base.begin(),base.end(),x)!=base.end())continue;
 Cand c{x,0,{}};array<int,6> hist{};int es=0;
 for(int j=0;j<n;j++){int v=5-wt(base[j]&x);if(v<0)c.bad|=W(1)<<j;else{c.e[j]=v;es+=v;hist[v]++;}}
 int nb=wt(c.bad);if(nb>q)continue;
 for(int k=q-nb,z=5;z&&k;z--){int ex=min(k,hist[z]);es-=ex*z;k-=ex;}
 if(es<=5)out.push_back(c);
 }}}
 return out;}
 int dcnt[11]={};unordered_set<U> archived;int top=0;vector<W>result;long long nodes=0;
 bool rec(vector<pair<W,int>>const &v,vector<W>&s,int budget){
 nodes++;if(s.size()==25){int low=-1;if(extend25(s,&low)){result=s;return true;}
 if(low>=5&&low<=10){dcnt[low]++;if(dcnt[low]<=20||dcnt[low]%200==0){U key=0;
 for(W a:s){U b=a+U(0x9e3779b97f4a7c15ULL);b=(b^(b>>30))*0xbf58476d1ce4e5b9ULL;key^=b^(b>>27);}
 if(archived.insert(key).second){ofstream ff("seeds25.txt",ios::app);ff<<low;for(auto x:s)ff<<" "<<x;ff<<"\n";}}}return false;}
 if(int(s.size())>top){top=s.size();if(top>=25)fprintf(stderr,"local %d\n",top);}
 if(s.size()==26){result=s;ofstream f("solution26-had.txt");for(W x:s)f<<x<<"\n";return true;}
 for(size_t i=0;i<v.size()&&s.size()+v.size()-i>=25;i++){
 auto [w,d]=v[i];if(d>budget)continue;vector<pair<W,int>> nx;
 for(size_t j=i+1;j<v.size();j++){int e=5-wt(v[j].first&w);if(e>=0&&v[j].second+e<=budget-d)nx.emplace_back(v[j].first,v[j].second+e);}
 s.push_back(w);if(rec(nx,s,budget-d))return true;s.pop_back();
 }return false;}
 bool search(int runs){
 for(int it=0;it<runs;it++){if(it==0||it%4==0){for(int z=0;z<1+it%7;z++)switchH();seen.clear();}
 W t=nearby();if(!seen.insert(t).second)continue;base.clear();
 for(W w:H){int z=wt(t^w);if(z==13||z==19)base.push_back(z==13?t^w:~(t^w));}
 int n=base.size();if(n<20)continue;int q=min(4,n-17);auto pool=candidates(q,18);long long total=0;
 for(int nq=0;nq<=q;nq++){W rem=(W(1)<<nq)-1;
 while(rem<(W(1)<<n)){vector<W> kept;for(int j=0;j<n;j++)if(!(rem>>j&1))kept.push_back(base[j]);
 vector<pair<W,int>>opts;
 for(auto &a:pool){if(a.bad&~rem)continue;int e=0;for(int j=0;j<n;j++)if(!(rem>>j&1))e+=a.e[j];if(e<=5)opts.emplace_back(a.word,e);}
 if(kept.size()+opts.size()>=25){total++;sort(opts.begin(),opts.end(),[](auto &a,auto &b){return a.second<b.second;});if(rec(opts,kept,5))return true;}
 if(!nq)break;W v=rem&-rem,nx=rem+v;rem=nx+((nx^rem)/v>>2);
 }}
 if(it%10==0)printf("base %d size %d pool %zu viable %lld nodes %lld best %d\n",it,n,pool.size(),total,nodes,top),fflush(stdout);
 }return false;}
};
int main(int argc,char**argv){S s(atoi(argv[1]));return s.search(atoi(argv[2]))?0:1;}
