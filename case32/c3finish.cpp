// Exact enumeration of the 5 fixed rows and the seven moving triples on eight fixed columns and eight triples.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <string>
using namespace std;using W=uint32_t;
int wt(W x){return __builtin_popcount(x);}
struct Search{
 int ma,fa,maskA,Af;int G[12][12],deg[12],F[5]{},U[5]{},N[16]{},row[7]{};
 long long fblocks=0,anchors=0,quotients=0,liftnodes=0;vector<int> famA,famB,pat[7];
 bool found=false;
 vector<vector<int>> fixedmat(int cnt,int color){
  vector<int> opt;for(int s=0;s<32;s++)if(wt(s)%3==(color?2:1))opt.push_back(s);
  vector<vector<int>> out;vector<int> cols;
  auto walk=[&](auto&& self,int j)->void{
   if((int)cols.size()==cnt){for(int i=0;i<5;i++){int z=0;for(int x:cols)z+=x>>i&1;
    int w=color?8-deg[i]:5+deg[i];if(z>w||(w-z)%3)return;}out.push_back(cols);return;}
   for(int k=j;k<(int)opt.size();k++){cols.push_back(opt[k]);self(self,k);cols.pop_back();}
  };walk(walk,0);return out;
 }
 bool canonical(int x,int upto,const int *prev,int n,int colA){
  for(int k=0;k<n;k++)for(int j=0;j<k;j++)if((k<colA)==(j<colA)&&(x>>j&1)>(x>>k&1)){
   bool diff=false;for(int z=0;z<upto;z++)if(((prev[z]>>k)^(prev[z]>>j))&1){diff=true;break;}if(!diff)return false;
  }return true;
 }
 void anchorsDFS(int i){
  if(found)return;
  if(i==5){anchors++;complete();return;}
  int w=(13-wt(F[i]))/3,wa=(5+deg[i]-wt(F[i]&Af))/3;
  for(int x=0;x<256;x++){if(wt(x)!=w||wt(x&maskA)!=wa||!canonical(x,i,U,8,ma))continue;
   bool ok=true;for(int j=0;j<i;j++)if(wt(F[i]&F[j])+3*wt(x&U[j])!=G[i][j])ok=false;
   if(ok){U[i]=x;anchorsDFS(i+1);}
  }
 }
 void complete(){
  for(int j=0;j<8;j++){int f=0,u=0;for(int i=0;i<5;i++){f+=F[i]>>j&1;u+=U[i]>>j&1;}
   N[j]=((j<fa?10:11)-f)/3;N[8+j]=(j<ma?3:4)-u;if(N[8+j]<0||N[8+j]>7)return;}
  for(int i=0;i<7;i++){pat[i].clear();for(int x=0;x<65536;x++)if(wt(x)==5){
    int f=x&255,u=x>>8;if(wt(f&Af)+wt(u&maskA)+ma!=5+deg[5+i])continue;
    bool ok=true;for(int j=0;j<5;j++)if(wt(f&F[j])+wt(U[j])+wt(u&U[j])!=G[5+i][j]){ok=false;break;}
    if(ok)pat[i].push_back(x);
  }if(pat[i].empty())return;}
  int ord[7];for(int i=0;i<7;i++)ord[i]=i;
  stable_sort(ord,ord+7,[&](int i,int j){return pat[i].size()<pat[j].size();});
  auto walk=[&](auto&& self,int depth)->void{
   if(found)return;if(depth==7){quotients++;lift();return;}int i=ord[depth];
   for(int x:pat[i]){bool ok=true;int f=x&255,u=x>>8;
    for(int z=0;z<depth;z++){int j=ord[z],y=row[j];if(!deg[5+i]&&!deg[5+j]&&x<y){ok=false;break;}
      if(3*wt(f&(y&255))+wt(u)+wt(y>>8)+wt(u&(y>>8))!=G[5+i][5+j]-8){ok=false;break;}}
    if(!ok)continue;for(int j=0;j<16;j++){int v=N[j]-(x>>j&1);if(v<0||v>6-depth){ok=false;break;}}
    if(!ok)continue;row[i]=x;for(int j=0;j<16;j++)N[j]-=x>>j&1;self(self,depth+1);for(int j=0;j<16;j++)N[j]+=x>>j&1;
   }
  };walk(walk,0);
 }
 void lift(){
  array<array<W,3>,7> code{};
  auto walk=[&](auto&& self,int a)->bool{
   liftnodes++;if(a==7){
    vector<W> ww;for(int i=0;i<5;i++){W w=F[i];for(int k=0;k<8;k++)if(U[i]>>k&1)w|=W(7)<<(8+3*k);ww.push_back(w);}
    for(auto rr:code)for(W w:rr)ww.push_back(w);
    for(int i=0;i<26;i++){if(wt(ww[i])!=13)abort();for(int j=0;j<i;j++)if(wt(ww[i]&ww[j])>5)abort();}
    ofstream f("solution26-c3.txt");for(auto w:ww)f<<w<<"\n";return true;}
   for(int s=0;s<(a?2187:1);s++){
    int n=s;array<W,3>w;w.fill(row[a]&255);
    for(int k=0;k<8;k++){int ph=k?n%3:0;if(k)n/=3;
     for(int t=0;t<3;t++){int bits=1<<((ph+t)%3);if(row[a]>>(8+k)&1)bits^=7;w[t]|=W(bits)<<(8+3*k);}}
    bool ok=true;for(int b=0;b<a;b++)for(W z:code[b])if(wt(z&w[0])>5)ok=false;
    if(ok){code[a]=w;if(self(self,a+1))return true;}
   }return false;
  };found=walk(walk,0);
 }
 void run(){
  fa=14-3*ma;Af=(1<<fa)-1;maskA=(1<<ma)-1;
  auto aa=fixedmat(fa,0),bb=fixedmat(8-fa,1);
  for(auto &a:aa)for(auto &b:bb){vector<int>x=a;x.insert(x.end(),b.begin(),b.end());
   for(int i=0;i<5;i++){F[i]=0;for(int k=0;k<8;k++)if(x[k]>>i&1)F[i]|=1<<k;}
   bool ok=true;for(int i=0;i<5;i++)for(int j=0;j<i;j++){int d=G[i][j]-wt(F[i]&F[j]);if(d<0||d%3)ok=false;}
   if(!ok)continue;fblocks++;anchorsDFS(0);if(found)return;}
 }
};
int main(int argc,char**argv){ifstream f(argv[1]);string key;while(f>>key){Search s;f>>s.ma;
 for(int i=0;i<12;i++)f>>s.deg[i];for(auto &rr:s.G)for(int &x:rr)f>>x;
 s.run();cout<<key<<" "<<s.fblocks<<" "<<s.anchors<<" "<<s.quotients<<" "<<s.liftnodes<<" "<<s.found<<endl;
 if(s.found)return 0;}}

