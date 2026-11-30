// Large-neighborhood repair of balanced 26-word arrays.  Up to seven columns are jointly mutable.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <vector>
#include <unordered_set>
#include "near25.hpp"
using namespace std;using W=uint32_t;using U=uint64_t;using Code=array<W,26>;
int wt(W x){return __builtin_popcount(x);}
int diff(const Code&z,vector<pair<int,int>>&bad){bad.clear();int e=0;for(int i=0;i<26;i++)for(int j=0;j<i;j++){int q=wt(z[i]&z[j])-5;if(q>0){bad.push_back({i,j});e+=q;}}return e;}
U hmix(U a){a=(a^(a>>30))*0xbf58476d1ce4e5b9ULL;a=(a^(a>>27))*0x94d049bb133111ebULL;return a^(a>>31);}
U hashcode(const Code&z){array<U,32>b{};array<U,26>a{};for(int i=0;i<26;i++)for(int j=0;j<26;j++)a[i]+=hmix(wt(z[i]&z[j])+7);
 for(int j=0;j<32;j++){int c=0;for(int i=0;i<26;i++)if(z[i]>>j&1)b[j]+=a[i],c++;b[j]=hmix(b[j]+c);}
 for(int i=0;i<26;i++){for(W t=z[i];t;t&=t-1)a[i]+=b[__builtin_ctz(t)];a[i]=hmix(a[i]);}return accumulate(a.begin(),a.end(),U(0))+accumulate(b.begin(),b.end(),U(0));}
struct CSP{
 mt19937_64 rng;U allowed[26][26][36];array<vector<int>,26> dom;array<U,26> choose;array<array<U,7>,26> positive;array<W,128> masks;Code base,cand;int k,nodes=0,limit,col[7];W selected=0;bool newonly;
 CSP(unsigned seed):rng(seed){}
 bool leaf(array<U,26>&v){
  for(int i=0;i<26;i++)for(int j=0;j<i;j++)if(!(allowed[i][j][__builtin_ctzll(v[i])]&v[j]))return false;
  int cc[7]={};for(int i=0;i<26;i++){int h=dom[i][__builtin_ctzll(v[i])];for(int j=0;j<k;j++)cc[j]+=h>>j&1;cand[i]=(base[i]&~selected)|masks[h];}
  for(int j=0;j<k;j++)if(cc[j]<10||cc[j]>11)return false;
  if(newonly&&hashcode(cand)==hashcode(base))return false;return true;
 }
 bool dfs(array<U,26>&v){
  if(++nodes>limit)return false;int ix=-1,nmin=128;int lo[7]={},hi[7]={};
  for(int i=0;i<26;i++){int s=__builtin_popcountll(v[i]);if(!s)return false;
   if(s>1&&s<nmin)nmin=s,ix=i;for(int j=0;j<k;j++){lo[j]+=!(v[i]&~positive[i][j]);hi[j]+=!!(v[i]&positive[i][j]);}}
  for(int j=0;j<k;j++)if(hi[j]<10||lo[j]>11)return false;
  if(ix<0)return leaf(v);
  U choices=v[ix];while(choices&&nodes<=limit){int a=__builtin_ctzll(choices);choices&=choices-1;
   auto w=v;w[ix]=U(1)<<a;bool ok=true;
   for(int j=0;j<26;j++)if(j!=ix&&!(w[j]&=allowed[ix][j][a])){ok=false;break;}
   if(ok&&dfs(w))return true;
  }return false;
 }
 bool run(const Code&z,W set,const int slack[26][26],int lim,bool change){
  base=z;selected=set;k=wt(set);limit=lim;nodes=0;newonly=change;if(k>7)abort();
  int f=0;for(W t=set;t;t&=t-1)col[f++]=__builtin_ctz(t);
  for(int h=0;h<(1<<k);h++){W m=0;for(int j=0;j<k;j++)if(h>>j&1)m|=W(1)<<col[j];masks[h]=m;}
  array<W,26> outside{};for(int i=0;i<26;i++){outside[i]=z[i]&~set;dom[i].clear();positive[i].fill(0);int q=wt(z[i]&set);
   for(int h=0;h<(1<<k);h++)if(wt(h)==q)dom[i].push_back(h);shuffle(dom[i].begin(),dom[i].end(),rng);
   choose[i]=(U(1)<<dom[i].size())-1;
   for(int a=0;a<(int)dom[i].size();a++)for(int j=0;j<k;j++)if(dom[i][a]>>j&1)positive[i][j]|=U(1)<<a;
  }
  for(int i=0;i<26;i++)for(int j=0;j<i;j++){
    int need=5+slack[i][j]-wt(outside[i]&outside[j]);if(need<0)return false;
    for(size_t b=0;b<dom[j].size();b++)allowed[j][i][b]=0;
    for(size_t a=0;a<dom[i].size();a++){U x=0;for(size_t b=0;b<dom[j].size();b++)if(wt(dom[i][a]&dom[j][b])<=need){x|=U(1)<<b;allowed[j][i][b]|=U(1)<<a;}allowed[i][j][a]=x;}
  }
  // Pre-propagate even pairs of singleton domains: every accepted leaf then meets all pair bounds.
  bool again=true;while(again){again=false;for(int i=0;i<26;i++)for(int j=0;j<26;j++)if(i!=j){
   U w=choose[i],n=0;while(w){U a=w&-w;w^=a;if(allowed[i][j][__builtin_ctzll(a)]&choose[j])n|=a;}
   if(!n)return false;if(n!=choose[i])choose[i]=n,again=true;}}
  return dfs(choose);
 }
};
struct Search{
 mt19937_64 rng;CSP s;vector<Code> pool[5];unordered_set<U> seen;long long nodes=0,tests=0;bool found=false;int moves=0;
 Search(unsigned r):rng(r),s(r^499){}
 bool add(Code z){
  vector<pair<int,int>>bad;int e=diff(z,bad);if(e>4)return false;
  for(W x:z)if(wt(x)!=13)abort();for(int j=0;j<32;j++){int c=0;for(W x:z)c+=x>>j&1;if(c<10||c>11)abort();}
  if(!e){ofstream f("solution26-repair.txt");for(W x:z)f<<x<<"\n";found=true;return true;}
  if(seen.insert(hashcode(z)).second){pool[e].push_back(z);return true;}return false;
 }
 void seeds(const char*name,int stop){
  ifstream f(name);string line;while(getline(f,line)&&int(seen.size())<stop){istringstream t(line);int l;t>>l;Code z;
   int c[32]={};for(int i=0;i<25;i++){t>>z[i];for(W w=z[i];w;w&=w-1)c[__builtin_ctz(w)]++;}
   W lo=0,mid=0;for(int j=0;j<32;j++){if(c[j]==9)lo|=W(1)<<j;if(c[j]==10)mid|=W(1)<<j;}
   int best=5;W win=0;visit_sub(mid,13-wt(lo),[&](W x){x|=lo;int e=0;for(int i=0;i<25&&e<best;i++)e+=max(0,wt(x&z[i])-5);if(e<best)best=e,win=x;return false;});
   if(best<=4){z[25]=win;add(z);}
  }
 }
 void iterate(int count){
  for(int it=0;it<count&&!found;it++){
   int e=1;while(e<5&&pool[e].empty())e++;if(e==5)return;
   if(rng()%4==0){int x=1+rng()%4;if(!pool[x].empty())e=x;}
   auto&bag=pool[e];const Code z=bag[(rng()%2||bag.size()<40)?rng()%bag.size():bag.size()-1-rng()%40];vector<pair<int,int>>bad;diff(z,bad);
   W set=0;int k=4+rng()%4;for(auto [a,b]:bad){W h=z[a]&z[b];if(!(h&set)) {int s=rng()%wt(h);while(s--)h&=h-1;set|=h&-h;}}
   while(wt(set)<k)set|=W(1)<<(rng()%32);
   int slack[26][26]={};bool change=it%4!=0;
   if(change){int budget=(it%5==0?min(4,e+1):e),mode=it%3;
    for(auto [a,b]:bad)if(mode&&budget&&rng()%3!=0)slack[a][b]++,budget--;
    while(budget--){int a=rng()%26,b=rng()%25;if(b>=a)b++;slack[max(a,b)][min(a,b)]++;}}
   bool ok=s.run(z,set,slack,k<=5?700:1800,change);tests++;nodes+=s.nodes;
   if(ok){vector<pair<int,int>>v;int err=diff(s.cand,v);if(!change&&err)abort();if(add(s.cand))moves++;}
   if(it%2000==0)cout<<it<<" levels "<<pool[1].size()<<" "<<pool[2].size()<<" "<<pool[3].size()<<" "<<pool[4].size()<<" nodes "<<nodes<<" new "<<moves<<endl;
  }
 }
};
int main(int argc,char**argv){unsigned seed=stoul(argv[2]);Search a(seed);a.seeds(argv[1],600);a.iterate(stoi(argv[3]));return a.found?0:1;}

