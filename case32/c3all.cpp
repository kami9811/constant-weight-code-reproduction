// Integer enumeration of quotient matrices for an order-three permutation.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
using namespace std;using W=uint32_t;
int bw(W v){return __builtin_popcount(v);}
struct Pat{int f;array<int,10> k{};};
struct Solver{
 int r,a,b,m,nf,nx,af,maskA,maskf,nn;array<int,16> deg{},F{},U{},oc{},remaining{};int G[16][16]{};
 int selected[8]{};bool anchoronly=false,timeout=false,found=false;double limit;chrono::steady_clock::time_point start;
 vector<Pat> opts[8];long long fixedblocks=0,anchors=0,qq=0,phase=0,nodes=0;
 bool expired(){return chrono::duration<double>(chrono::steady_clock::now()-start).count()>limit;}
 bool canon(int x,int depth,const array<int,16>&old,int len,int split){
  for(int i=0;i<len;i++)if(x>>i&1)for(int j=i+1;j<len;j++)if(!(x>>j&1)&&(i<split)==(j<split)){
   bool different=false;for(int s=0;s<depth;s++)if(((old[s]>>i)^(old[s]>>j))&1){different=true;break;}
   if(!different)return false;
  }return true;
 }
 void doit(){
  m=a+b;nf=26-3*r;nx=32-3*m;af=14-3*a;maskA=(1<<a)-1;maskf=(1<<af)-1;nn=nf+r;
  start=chrono::steady_clock::now();buildF(0);
 }
 void buildF(int i){
  if(timeout||found)return;
  if(i==nf){for(int j=0;j<nx;j++){int k=j<af?10:11;for(int y=0;y<nf;y++)k-=F[y]>>j&1;if(k<0||k>3*r||k%3)return;}
    fixedblocks++;buildU(0);return;}
  for(int x=0;x<(1<<nx);x++){
   int wa=5+deg[i]-bw(x&maskf),wb=8-deg[i]-bw(x&~maskf);
   if(wa<0||wb<0||wa%3||wb%3||wa>3*a||wb>3*b||!canon(x,i,F,nx,af))continue;
   bool ok=true;for(int j=0;j<i;j++){int z=G[i][j]-bw(x&F[j]);if(z<0||z%3){ok=false;break;}}
   if(ok){F[i]=x;buildF(i+1);}
  }
 }
 void buildU(int i){
  if(timeout||found)return;if(++nodes%65536==0&&expired()){timeout=true;return;}
  if(i==nf){anchors++;if(!anchoronly)complete();return;}
  int wa=(5+deg[i]-bw(F[i]&maskf))/3,wb=(8-deg[i]-bw(F[i]&~maskf))/3;
  for(int x=0;x<(1<<m);x++){if(bw(x&maskA)!=wa||bw(x&~maskA)!=wb||!canon(x,i,U,m,a))continue;
   bool ok=true;for(int j=0;j<i;j++)if(bw(F[i]&F[j])+3*bw(x&U[j])!=G[i][j]){ok=false;break;}
   if(ok){U[i]=x;buildU(i+1);}
  }
 }
 bool isless(const Pat&x,const Pat&y){if(x.f!=y.f)return x.f<y.f;return x.k<y.k;}
 void complete(){
  for(int j=0;j<nx;j++){int k=j<af?10:11;for(int i=0;i<nf;i++)k-=F[i]>>j&1;remaining[j]=k/3;}
  for(int j=0;j<m;j++){int k=j<a?10:11;for(int i=0;i<nf;i++)k-=U[i]>>j&1;remaining[nx+j]=k;}
  for(int x=0;x<r;x++){int i=nf+x,nmixed=13-(G[i][i]-13)/2;opts[x].clear();
   for(int f=0;f<(1<<nx);f++){
    bool afit=true;for(int j=0;j<nx;j++)if((f>>j&1)>remaining[j])afit=false;
    if(!afit)continue;
    int sa=5+deg[i]-bw(f&maskf),sb=8-deg[i]-bw(f&~maskf);if(sa<0||sb<0)continue;
    array<int,16> required{};for(int z=0;z<nf;z++)required[z]=G[i][z]-bw(f&F[z]);Pat pt{f,{}};
    auto rec=[&](auto&& self,int j,int aa,int bb,int nm)->void{
     if(nm<0||nm>m-j||aa<0||bb<0||aa>3*max(0,a-j)||bb>3*min(b,m-j))return;
     if(j==m){for(int z=0;z<nf;z++)if(required[z])return;opts[x].push_back(pt);return;}
     for(int k=0;k<=min(3,remaining[nx+j]);k++){
      bool ok=true;for(int z=0;z<nf;z++)if(U[z]>>j&1){required[z]-=k;if(required[z]<0)ok=false;}
      pt.k[j]=k;if(ok)self(self,j+1,aa-(j<a?k:0),bb-(j<a?0:k),nm-(k==1||k==2));
      for(int z=0;z<nf;z++)if(U[z]>>j&1)required[z]+=k;
     }
    };rec(rec,0,sa,sb,nmixed);
   }if(opts[x].empty())return;
  }
  int ord[8];for(int i=0;i<r;i++)ord[i]=i;
  stable_sort(ord,ord+r,[&](int x,int y){return opts[x].size()<opts[y].size();});
  auto choose=[&](auto&& self,int d)->void{
   if(found||timeout)return;if(++nodes%16384==0&&expired()){timeout=true;return;}
   if(d==r){qq++;lift();return;}int x=ord[d];
   for(int ix=0;ix<(int)opts[x].size();ix++){auto &v=opts[x][ix];bool ok=true;
    for(int t=0;t<d;t++){int y=ord[t];auto&w=opts[y][selected[y]];
     if(!deg[nf+x]&&!deg[nf+y]&&isless(v,w)){ok=false;break;}
     int q=3*bw(v.f&w.f);for(int j=0;j<m;j++)q+=v.k[j]*w.k[j];if(q!=G[nf+x][nf+y]){ok=false;break;}}
    if(!ok)continue;
    for(int j=0;j<nx+m;j++){int val=j<nx?(v.f>>j&1):v.k[j-nx],z=remaining[j]-val;
     if(z<0||z>(r-1-d)*(j<nx?1:3)){ok=false;break;}}
    if(!ok)continue;
    selected[x]=ix;for(int j=0;j<nx+m;j++)remaining[j]-=j<nx?(v.f>>j&1):v.k[j-nx];
    self(self,d+1);
    for(int j=0;j<nx+m;j++)remaining[j]+=j<nx?(v.f>>j&1):v.k[j-nx];
   }
  };choose(choose,0);
 }
 void lift(){
  array<array<W,3>,8> rows{};
  auto visit=[&](auto&& self,int d)->bool{
   phase++;if(phase%8192==0&&expired()){timeout=true;return false;}
   if(timeout)return false;
   if(d==r){
    vector<W> all;for(int i=0;i<nf;i++){W v=F[i];for(int j=0;j<m;j++)if(U[i]>>j&1)v|=W(7)<<(nx+3*j);all.push_back(v);}
    for(int i=0;i<r;i++)for(W v:rows[i])all.push_back(v);for(int i=0;i<26;i++){if(bw(all[i])!=13)abort();for(int j=0;j<i;j++)if(bw(all[i]&all[j])>5)abort();}
    ofstream s("solution26-c3-all.txt");for(W w:all)s<<w<<"\n";return true;
   }
   auto&p=opts[d][selected[d]];int n=1,first=-1;
   for(int j=0;j<m;j++)if(p.k[j]==1||p.k[j]==2){if(first<0)first=j;else n*=3;}
   if(!d)n=1;
   for(int sig=0;sig<n;sig++){int t=sig;array<W,3> rr;rr.fill(p.f);
    for(int j=0;j<m;j++){int k=p.k[j],shift=0;if(k==1||k==2){if(j!=first){shift=t%3;t/=3;}}
     for(int h=0;h<3;h++){int v=(k==0?0:k==3?7:1<<((shift+h)%3));if(k==2)v^=7;rr[h]|=W(v)<<(nx+3*j);}}
    bool ok=true;for(int j=0;j<d;j++)for(W x:rows[j])if(bw(x&rr[0])>5)ok=false;
    if(ok){rows[d]=rr;if(self(self,d+1))return true;}if(timeout)return false;
   }return false;
  };found=visit(visit,0);
 }
};
int main(int argc,char**argv){ifstream f(argv[1]);string key;while(f>>key){Solver s;f>>s.r>>s.a>>s.b;int n=26-2*s.r;
 for(int i=0;i<n;i++)f>>s.deg[i];for(int i=0;i<n;i++)for(int j=0;j<n;j++)f>>s.G[i][j];s.anchoronly=string(argv[2])=="anchors";s.limit=stod(argv[3]);s.doit();
 cout<<key<<" "<<s.fixedblocks<<" "<<s.anchors<<" "<<s.qq<<" "<<s.phase<<" "<<s.timeout<<" "<<s.found<<endl;if(s.found)return 0;}}

