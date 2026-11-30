// Exhaustive cyclic orbit-sum search. The incidence patterns of each full orbit
// are scanned from the input; compatibility is checked with exact integers.
#include <algorithm>
#include <array>
#include <chrono>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
struct Pat{int o,d,di;vector<int>k,h,sc,load;};
struct Case{
 int id,na,nb,P,n,s,N;vector<int> vs;vector<Pat> p;vector<vector<int>> seq;vector<vector<int>> by;vector<int> chosen;
 vector<vector<int>> corr;unsigned long long nodes=0,hits=0;double sec;bool timeout=false;chrono::steady_clock::time_point start;ofstream *out;
 bool read(){
  if(!(cin>>id>>na>>nb>>P>>n>>s))return false;N=na+nb;vs.resize(N);for(int&v:vs)cin>>v;p.resize(n);by.resize(33);
  for(int i=0;i<n;i++){auto &b=p[i];cin>>b.o>>b.d>>b.di;b.k.resize(N);
   for(int j=0;j<N;j++){int &v=b.k[j];cin>>v;int t=vs[j]-2*v;b.h.push_back(t);b.sc.push_back(t*(P/vs[j]));b.load.push_back(b.o*v/vs[j]);}
   by[b.o].push_back(i);}
  seq.resize(s);for(auto&r:seq){int z;cin>>z;r.resize(z);for(int&t:r)cin>>t;}return true;
 }
 int dot(int i,int j){if(!corr.empty()&&corr[i][j]!=-10000)return corr[i][j];int z=0;for(int t=0;t<N;t++)z-=p[i].sc[t]*p[j].h[t];if(!corr.empty())corr[i][j]=corr[j][i]=z;return z;}
 void dfs(const vector<int>&ss,int k,vector<vector<int>>&vp,vector<int>&needs,vector<int>&left,int budget,int remain){
  if(++nodes%65536==0&&chrono::duration<double>(chrono::steady_clock::now()-start).count()>sec){timeout=true;return;}
  if(k==(int)ss.size()){if(budget||any_of(needs.begin(),needs.end(),[](int z){return z!=0;})||any_of(left.begin(),left.end(),[](int z){return z!=0;}))return;
   hits++;*out<<id;for(int i:chosen)*out<<" "<<i;*out<<endl;return;}
  int o=ss[k],last=(k&&ss[k-1]==o)?chosen.back():-1,next=remain-o;
  for(int idx:vp[o]){
   if(idx<=last)continue;auto &u=p[idx];if(u.d*o>budget)continue;
   bool canonical=true;
   for(int h=0;h<N && canonical;h++)for(int t=h+1;t<N;t++){
     if ((h<na)!=(t<na) || vs[h]!=vs[t] || u.k[h]<=u.k[t]) continue;
     bool same=true;for(int earlier:chosen)if(p[earlier].k[h]!=p[earlier].k[t]){same=false;break;}
     if(same){canonical=false;break;}
   }
   if(!canonical)continue;bool ok=true;int own=u.d-u.di;
   for(int z=0;z<N;z++)if(u.load[z]>left[z]||left[z]-u.load[z]>next){ok=false;break;}if(!ok)continue;
   vector<int>cur;for(int t=0;t<k;t++){int v=dot(chosen[t],idx);int m=p[chosen[t]].o,x=o*v/(4*P),y=m*v/(4*P);
    if(v<0||o*v%(4*P)||m*v%(4*P)||needs[t]<x||own<y){ok=false;break;}cur.push_back(needs[t]-x);own-=y;}
   if(!ok)continue;cur.push_back(own);vector<vector<int>> future(33);int m=-1;
   for(int h=k+1;h<(int)ss.size()&&ok;h++){if(ss[h]==m)continue;m=ss[h];int count=0;
    for(int j:vp[m]){if(m==o&&j<=idx)continue;const auto &w=p[j];if(w.d*m+u.d*o>budget)continue;int v=dot(idx,j);
      if(v<0||o*v%(4*P)||m*v%(4*P)||v*m/(4*P)>own||v*o/(4*P)>w.d-w.di)continue;future[m].push_back(j);count++;}
    int req=1;while(h+req<(int)ss.size()&&ss[h+req]==m)req++;if(count<req)ok=false;}
   if(!ok)continue;for(int z=0;z<N;z++)left[z]-=u.load[z];chosen.push_back(idx);
   dfs(ss,k+1,future,cur,left,budget-u.d*o,next);chosen.pop_back();for(int z=0;z<N;z++)left[z]+=u.load[z];if(timeout||hits)return;
  }
 }
 void run(){start=chrono::steady_clock::now();if(n<5000)corr.assign(n,vector<int>(n,-10000));for(auto&ss:seq){vector<int>z,load(N,11);for(int i=0;i<na;i++)load[i]=10;dfs(ss,0,by,z,load,10,26);if(timeout||hits)break;}}
};
int main(int argc,char**argv){double sec=stod(argv[1]);ofstream out(argv[2]);int lo=argc>3?stoi(argv[3]):0,hi=argc>4?stoi(argv[4]):1000;
 while(true){Case c;if(!c.read())break;if(c.id<lo||c.id>hi)continue;c.sec=sec;c.out=&out;c.run();cout<<c.id<<" "<<c.n<<" "<<c.s<<" "<<c.nodes<<" "<<c.hits<<" "<<c.timeout<<endl;}}

