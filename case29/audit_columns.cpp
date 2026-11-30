// Independent check: invert each full Gram matrix over F_p, then exhaust
// weight-11 columns containing the specified pair using three 9-bit chunks.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using ll=long long;using U=uint32_t;
constexpr int n=29;
constexpr ll prime=1000000007;
ll powmod(ll x,ll e){ll u=1;while(e){if(e&1)u=u*x%prime;x=x*x%prime;e>>=1;}return u;}
using Mat=array<array<ll,n>,n>;
Mat inverse(const vector<int>& lengths){
 array<array<ll,2*n>,n> a{};
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){a[i][j]=(i==j?11:4);a[i][n+j]=(i==j);}
 int b=0;for(int l:lengths){for(int i=0;i<l;i++){a[b+i][b+(i+1)%l]--;a[b+i][b+(i+l-1)%l]--;}b+=l;}
 if(b!=n)throw runtime_error("dimension");
 auto original=a;
 for(int i=0;i<n;i++){
  int j=i;while(j<n&&a[j][i]==0)j++;if(j==n)throw runtime_error("singular prime");swap(a[i],a[j]);
  ll t=powmod(a[i][i],prime-2);
  for(int k=0;k<2*n;k++)a[i][k]=a[i][k]*t%prime;
  for(j=0;j<n;j++)if(j!=i){ll coef=prime-a[j][i];for(int k=0;k<2*n;k++)a[j][k]=(a[j][k]+coef*a[i][k])%prime;}
 }
 Mat M{};for(int i=0;i<n;i++)for(int j=0;j<n;j++)M[i][j]=a[i][n+j];
 for(int i=0;i<n;i++)for(int j=0;j<n;j++){
  ll v=0;for(int k=0;k<n;k++)v+=original[i][k]*M[k][j];
  if(v%prime!=(i==j))throw runtime_error("inverse verification");
 }
 return M;
}
uint64_t audit(const vector<int>& lengths,int u,int v){
 if(u<0||u>=n||v<=u||v>=n)throw runtime_error("invalid obstructed pair");
 auto M=inverse(lengths);array<int,27> idx{};for(int i=0,j=0;i<n;i++)if(i!=u&&i!=v)idx[j++]=i;
 array<array<ll,512>,3> diag{};array<vector<ll>,3> cross;int pair=0;
 for(int a=0;a<3;a++){
  for(int x=1;x<512;x++){
   int i=idx[9*a+__builtin_ctz(x)],y=x&(x-1);
   ll h=diag[a][y]+M[i][i]+2*(M[i][u]+M[i][v]);
   for(int z=y;z;z&=z-1)h+=2*M[i][idx[9*a+__builtin_ctz(z)]];
   diag[a][x]=h%prime;
  }
  for(int b=a+1;b<3;b++){
   auto& T=cross[pair++];T.resize(512*512);
   for(int x=1;x<512;x++){
    int i=idx[9*a+__builtin_ctz(x)],y=x&(x-1);array<ll,512> arr{};
    for(int z=1;z<512;z++){
     arr[z]=arr[z&(z-1)]+2*M[i][idx[9*b+__builtin_ctz(z)]];
     T[512*x+z]=(arr[z]+T[512*y+z])%prime;
    }
   }
  }
 }
 ll start=M[u][u]+2*M[u][v]+M[v][v];
 uint64_t count=0;
 // Weight classes enumerate every 9-subset in the remaining 27 rows once.
 array<vector<int>,10> by;
 for(int x=0;x<512;x++)by[__builtin_popcount(x)].push_back(x);
 for(int wa=0;wa<=9;wa++)for(int wb=0;wb<=9-wa;wb++){
  int wc=9-wa-wb;
  for(int a:by[wa])for(int b:by[wb]){
   ll base=start+diag[0][a]+diag[1][b]+cross[0][512*a+b];
   for(int c:by[wc]){
    ll h=base+diag[2][c]+cross[1][512*a+c]+cross[2][512*b+c];
    if(h%prime==1)count++;
   }
  }
 }
 return count;
}
int main(int argc,char**argv){
 ifstream f(argc>1?argv[1]:"pair-separator.tsv");if(!f)throw runtime_error("missing pair certificates");
 string key;uint64_t N,mincount;int u,v,total=0;while(f>>key>>N>>mincount>>u>>v){
  string src=key;replace(src.begin(),src.end(),'_',' ');istringstream in(src);int h;vector<int> part;while(in>>h)part.push_back(h);
  auto k=audit(part,u,v);cout<<key<<' '<<u<<' '<<v<<' '<<k<<endl;if(k)throw runtime_error("mod p permits a counterexample");total++;
 }
 cerr<<"verified type count "<<total<<endl;
}
