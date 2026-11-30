// Exact one-word neighborhoods of balanced 25-word codes, used in a heuristic connected-component search.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>
#include <array>
#include <unordered_set>
#include "near25.hpp"
using namespace std;using W=uint32_t;using U=uint64_t;using Code=array<W,25>;
int pop(W x){return __builtin_popcount(x);}
U mix(U a){a=(a^(a>>30))*0xbf58476d1ce4e5b9ULL;a=(a^(a>>27))*0x94d049bb133111ebULL;return a^(a>>31);}
U shape(const Code&c){
 array<U,25> a{},z{};array<U,32>b{};int rows[25]{},cols[32]{};
 for(int i=0;i<25;i++){for(int j=0;j<i;j++){int d=5-pop(c[i]&c[j]);rows[i]+=d;rows[j]+=d;}
 for(W t=c[i];t;t&=t-1)cols[__builtin_ctz(t)]++;}
 for(int i=0;i<25;i++)a[i]=mix(rows[i]+41);for(int j=0;j<32;j++)b[j]=mix(cols[j]+71);
 for(int h=0;h<3;h++){
  array<U,32>x{};for(int i=0;i<25;i++){U v=43*a[i];for(W t=c[i];t;t&=t-1){int j=__builtin_ctz(t);v+=b[j];x[j]+=a[i];}z[i]=mix(v);}
  a=z;for(int j=0;j<32;j++)b[j]=mix(x[j]+47*b[j]);}
 return accumulate(a.begin(),a.end(),U(0))+23*accumulate(b.begin(),b.end(),U(0));
}
struct Walk{
 mt19937 pr;vector<Code> seed,bag;unordered_set<U> seen;long long scans=0,changed=0,probes=0,words=0;
 Walk(unsigned s):pr(s){}
 void read(string fn){ifstream f(fn);string line;while(getline(f,line)){istringstream s(line);int x;s>>x;Code c;for(auto&w:c)s>>w;if(s&&seen.insert(shape(c)).second)seed.push_back(c);}bag=seed;}
 vector<W> sub(W mask,int n){vector<W> o;visit_sub(mask,n,[&](W z){o.push_back(z);return false;});return o;}
 bool neighborhood(Code base,int rm){
  array<int,24> order{};int k=0;int e=0;W cat[33]{};int counts[32]{};
  for(int i=0;i<25;i++)if(i!=rm){order[k++]=i;for(W t=base[i];t;t&=t-1)counts[__builtin_ctz(t)]++;
    for(int j=0;j<i;j++)if(j!=rm)e+=5-pop(base[i]&base[j]);}
  for(int j=0;j<32;j++){if(counts[j]<8||counts[j]>11)abort();cat[counts[j]]|=W(1)<<j;}
  shuffle(order.begin(),order.end(),pr);int f=pop(cat[8]);bool original=false;
  for(int goal=e;goal<=5;goal++){
   int n9=goal-e+10-2*f,n10=13-f-n9;if(n9<0||n9>pop(cat[9])||n10<0||n10>pop(cat[10]))continue;
   auto a=sub(cat[9],n9),b=sub(cat[10],n10);if(a.size()>b.size())swap(a,b);
   for(W aa:a){W fixed=aa|cat[8];for(W bb:b){W x=fixed|bb;words++;
    if(x==base[rm]){original=true;continue;}bool ok=true;for(int i:order)if(pop(base[i]&x)>5){ok=false;break;}
    if(!ok)continue;changed++;auto y=base;y[rm]=x;U z=shape(y);if(!seen.insert(z).second)continue;
    probes++;int l=-1;if(extend25(y,&l))return true;if(l<5||l>10)abort();bag.push_back(y);
    if(probes<=200||probes%100==0){ofstream ff("walk-seeds25.txt",ios::app);ff<<l;for(auto w:y)ff<<" "<<w;ff<<"\n";}
   }}}
  if(!original)abort();scans++;return false;
 }
 bool run(int num){
  if(bag.empty())return false;for(int it=0;it<num;it++){
    int idx=pr()%bag.size();if(it%5>1&&bag.size()>30)idx=bag.size()-1-(pr()%min<size_t>(30,bag.size()));
    Code c=bag[idx];int i=pr()%25;if(neighborhood(c,i))return true;
    if(it%500==0)cout<<it<<" seed "<<seed.size()<<" unique "<<bag.size()<<" replacements "<<changed<<" words "<<words<<endl;
  }return false;}
};
int main(int argc,char**argv){Walk w(stoul(argv[2]));w.read(argv[1]);return w.run(stoi(argv[3]))?0:1;}

