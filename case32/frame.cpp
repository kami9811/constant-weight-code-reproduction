// Complete a square Gram decomposition by seeking an orthogonal basis of integral columns.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <unordered_map>
#include <unordered_set>
#include <vector>
using namespace std;using W=uint32_t;using L=int64_t;
int pop(W x){return __builtin_popcount(x);}
struct Frame{
 int n,ng;L D,Q[27][27];int G[27][27];vector<W> cl,w;vector<array<int,27>> coef;
 unordered_map<W,int> lookup;unsigned long long nodes=0;int deepest=0;double limit=0;bool timeout=false;chrono::steady_clock::time_point start;string name;vector<int> sel;mt19937 rng;
 void read(string p,unsigned seed){
  ifstream in(p,ios::binary);if(!in){cerr<<"missing input "<<p<<endl;exit(2);}name=p;rng.seed(seed);
  in.read((char*)&n,4);in.read((char*)&ng,4);in.read((char*)&D,8);in.read((char*)Q,sizeof(Q));in.read((char*)G,sizeof(G));
  cl.resize(ng);w.resize(n);in.read((char*)cl.data(),4*ng);in.read((char*)w.data(),4*n);if(!in)abort();
  coef.resize(n);for(int i=0;i<n;i++){lookup[w[i]]=i;
   for(int j=0;j<27;j++){L val=Q[0][j];for(W t=w[i];t;t&=t-1)val+=Q[1+__builtin_ctz(t)][j];if(abs(val)>100000000)abort();coef[i][j]=val;}}
 }
 struct Table{int q[4][128]{};void fill(const array<int,27>&u){
  for(int k=0;k<4;k++)for(int m=1;m<(1<<(k<2?7:6));m++){int j=__builtin_ctz((unsigned)m);q[k][m]=q[k][m&(m-1)]+u[1+(k==0?0:k==1?7:k==2?14:20)+j];}q[0][0]+=0;}
  int dot(W v,int u)const{return u+q[0][v&127]+q[1][(v>>7)&127]+q[2][(v>>14)&63]+q[3][v>>20];}};
 struct Family{int i=-1,j=-1,vi=0,vj=0,n=0;bool has(W z)const{return i<0||((int(z>>i&1)==vi)&&(int(z>>j&1)==vj));}};
 bool family(const vector<int>&V,Family&best){
  int total=27-sel.size(),N=V.size(),cnt[26]={},co[26][26]{};
  int cells=(N+63)/64;vector<uint64_t> bits(26*cells);
  for(int h=0;h<N;h++)for(W z=w[V[h]];z;z&=z-1){int i=__builtin_ctz(z);bits[i*cells+(h>>6)]|=uint64_t(1)<<(h&63);cnt[i]++;}
  int rem[26],rg[26][26];
  for(int i=0;i<26;i++){rem[i]=G[i+1][i+1];for(int j=0;j<i;j++)rg[i][j]=G[i+1][j+1];}
  for(int z:sel){W a=w[z];for(int i=0;i<26;i++)if(a>>i&1){rem[i]--;for(int j=0;j<i;j++)rg[i][j]-=a>>j&1;}}
  best.n=N+1;
  for(int i=0;i<26;i++)for(int j=0;j<i;j++){
   int c=0;for(int k=0;k<cells;k++)c+=__builtin_popcountll(bits[i*cells+k]&bits[j*cells+k]);
   int y=rg[i][j],nn[]={c,cnt[i]-c,cnt[j]-c,N-cnt[i]-cnt[j]+c},tt[]={y,rem[i]-y,rem[j]-y,total-rem[i]-rem[j]+y};
   for(int k=0;k<4;k++){if(tt[k]<0||nn[k]<tt[k])return false;if(tt[k]&&nn[k]<best.n)best={i,j,int(k<2),1-int(k&1),nn[k]};}
  }return true;
 }
 W canon(W a,const vector<W>&groups){W x=0;for(W cell:groups){int k=pop(a&cell);for(W z=cell;k--;z&=z-1)x|=z&-z;}return x;}
 bool search(const vector<int>&v,const vector<W>&groups){
  nodes++;if(int(sel.size())>deepest){deepest=sel.size();cout<<"depth "<<deepest<<" candidates "<<v.size()<<" nodes "<<nodes<<endl;}
  if(sel.size()==27){ofstream f(name+".sol");for(int i:sel)f<<w[i]<<"\n";return true;}
  if(v.size()+sel.size()<27||timeout)return false;
  if(nodes%128==0&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>limit){timeout=true;return false;}
  Family f;if(!family(v,f))return false;unordered_set<W> seen;vector<int> choose;
  for(int j:v)if(f.has(w[j])){W z=canon(w[j],groups);if(seen.insert(z).second){auto it=lookup.find(z);if(it==lookup.end())abort();choose.push_back(it->second);}}
  shuffle(choose.begin(),choose.end(),rng);
  for(int i:choose){Table t;t.fill(coef[i]);vector<int> nx;nx.reserve(v.size()/3);
   for(int j:v)if(t.dot(w[j],coef[i][0])==0)nx.push_back(j);
   vector<W> ng;for(W z:groups){if(z&w[i])ng.push_back(z&w[i]);if(z&~w[i])ng.push_back(z&~w[i]);}
   sel.push_back(i);if(search(nx,ng))return true;sel.pop_back();if(timeout)return false;
  }
  return false;
 }
};
int main(int argc,char**argv){Frame f;f.read(argv[1],stoul(argv[3]));f.limit=stod(argv[2]);f.start=chrono::steady_clock::now();vector<int>v(f.n);iota(v.begin(),v.end(),0);
 bool found=f.search(v,f.cl);cout<<"finish found "<<found<<" timeout "<<f.timeout<<" nodes "<<f.nodes<<" depth "<<f.deepest<<endl;}

