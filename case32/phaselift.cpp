// Independent phase lift: enumerate all binary supports giving the prescribed local orbit counts.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;using W=uint32_t;int pc(W x){return __builtin_popcount(x);}
struct R{int o,d;vector<int> ks;};struct O{array<W,4> w{};bool first;};
struct Solver{
 int id,j,n,m;vector<int>v,off;vector<R>rr;vector<vector<O>>p;vector<int>take,used;unsigned long long nodes=0;int depth=0;
 W rot(W x,int s){W q=0;for(int i=0;i<n;i++){int k=v[i],f=(1<<k)-1,a=x>>off[i]&f,h=s%k;q|=W(((a<<h)|(a>>(k-h)))&f)<<off[i];}return q;}
 int rotpart(int x,int k,int s){s%=k;return ((x<<s)|(x>>(k-s)))&((1<<k)-1);}
 void add(int a,int i,W mask,bool first){auto&r=rr[a];if(i==n){O z;z.first=first;for(int h=0;h<r.o;h++){z.w[h]=rot(mask,h);if(h&&(z.w[h]<=mask||pc(z.w[h]&mask)>5))return;}p[a].push_back(z);return;}
  for(int b=0;b<(1<<v[i]);b++){if(pc(b)!=r.ks[i]||rotpart(b,v[i],r.o)!=b)continue;bool small=true;
   for(int h=1;h<v[i];h++)if(rotpart(b,v[i],h)<b)small=false;add(a,i+1,mask|(W(b)<<off[i]),first&&small);}}
 bool go(vector<vector<int>>const&pool){
  nodes++;depth=max(depth,(int)take.size());
  if(take.size()==size_t(m)){
    vector<W> words;for(int i=0;i<m;i++){int a=take[i];auto&o=p[a][used[i]];for(int s=0;s<rr[a].o;s++)words.push_back(o.w[s]);}
    if(words.size()!=26)abort();for(int i=0;i<26;i++){if(pc(words[i])!=13)abort();for(int j=0;j<i;j++)if(pc(words[i]^words[j])<16)abort();}
    ofstream f("solution26-power.txt");for(auto x:words)f<<x<<endl;return true;}
  int next=-1,nv=1000000000;for(int i=0;i<m;i++)if(find(take.begin(),take.end(),i)==take.end()){
    if(pool[i].empty())return false;
    if((int)pool[i].size()<nv){nv=pool[i].size();next=i;}}
  for(int z:pool[next]){auto&can=p[next][z];if(take.empty()&&!can.first)continue;vector<vector<int>>np(m);bool ok=true;
   for(int j=0;j<m;j++)if(j!=next&&find(take.begin(),take.end(),j)==take.end()){
    for(int u:pool[j]){bool yes=true;auto&x=p[j][u];for(int h=0;h<rr[next].o;h++)if(pc(x.w[0]&can.w[h])>5){yes=false;break;}if(yes)np[j].push_back(u);}
    if(np[j].empty()){ok=false;break;}}
   if(!ok)continue;take.push_back(next);used.push_back(z);if(go(np))return true;used.pop_back();take.pop_back();}
  return false;}
 bool input(){if(!(cin>>id>>j>>n>>m))return false;v.resize(n);off.resize(n);for(int&i:v)cin>>i;for(int i=1;i<n;i++)off[i]=off[i-1]+v[i-1];
  rr.resize(m);for(auto&r:rr){cin>>r.o>>r.d;r.ks.resize(n);for(int&x:r.ks)cin>>x;}return true;}
 bool run(){p.resize(m);vector<vector<int>>s(m);for(int i=0;i<m;i++){add(i,0,0,true);s[i].resize(p[i].size());iota(s[i].begin(),s[i].end(),0);}
  return go(s);}
};int main(){while(true){Solver s;if(!s.input())break;bool a=s.run();cout<<s.id<<" "<<s.j<<" "<<s.nodes<<" "<<s.depth<<" "<<a<<endl;if(a)break;}}

