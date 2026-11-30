// Direct constructive search. Every move preserves all row and column totals.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <random>
#include <string>
#include <vector>
using namespace std;
using W=uint32_t;
int wt(W x){return __builtin_popcount(x);}
struct Search{
 mt19937_64 r;array<W,26>a{},keeper{};int p[26][26]{},energy=0,best=9999;
 Search(int s):r(s){} int pick(int n){return r()%n;} int bit(W x){int k=pick(wt(x));while(k--)x&=x-1;return __builtin_ctz(x);}
 int score(int n){int t=max(0,n-5);return 3*t*t+t;}
 void measure(){energy=0;for(int i=0;i<26;i++)for(int j=0;j<i;j++)energy+=score(p[i][j]=p[j][i]=wt(a[i]&a[j]));}
 void init(const vector<W>&s){
  if(pick(3)){copy(s.begin(),s.end(),a.begin());a[25]=s[pick(25)];for(int z=0;z<8;z++){int x=bit(a[25]),y=bit(~a[25]);a[25]^=W(1)<<x|W(1)<<y;}}
  else for(auto &x:a){x=0;while(wt(x)<13)x|=W(1)<<pick(32);}
  int c[32]={};for(auto x:a)for(int j=0;j<32;j++)c[j]+=x>>j&1;
  for(;;){int hi=max_element(c,c+32)-c,lo=min_element(c,c+32)-c;if(c[hi]-c[lo]<=1)break;
   int q;do q=pick(26);while(!(a[q]>>hi&1)||(a[q]>>lo&1));a[q]^=W(1)<<hi|W(1)<<lo;c[hi]--;c[lo]++;}
  measure();
 }
 int delta(int i,int j,W s,W t,bool apply){
  int cost=0;for(int k=0;k<26;k++)if(k!=i&&k!=j){
   int d=(bool)(a[k]&t)-(bool)(a[k]&s);if(!d)continue;
   cost+=score(p[i][k]+d)-score(p[i][k])+score(p[j][k]-d)-score(p[j][k]);
   if(apply){p[i][k]+=d;p[k][i]+=d;p[j][k]-=d;p[k][j]-=d;}}
  if(apply){a[i]^=s|t;a[j]^=s|t;energy+=cost;}return cost;
 }
 void run(const vector<W>&s,int runs,const char*path){
  for(int z=0;z<runs;z++){init(s);int local=energy;keeper=a;
   for(int it=0;it<280000;it++){
    if(energy<best){best=energy;FILE*f=fopen(path,"w");fprintf(f,"%d %d %d\n",energy,z,it);for(auto x:a)fprintf(f,"%u\n",x);fclose(f);if(!energy)return;}
    if(energy<local){local=energy;keeper=a;}
    if(it&&it%35000==0){a=keeper;measure();}
    int i=pick(26),j=pick(25);if(j>=i)j++;
    W l=a[i]&~a[j],h=a[j]&~a[i];if(!l||!h)continue;
    if(pick(3)){int k;for(int v=0;v<9;v++){k=pick(26);if(k!=i&&k!=j&&p[i][k]>5&&(l&a[k])&&(h&~a[k])){l&=a[k];h&=~a[k];break;}}}
    int dc=9999;W b=0,e=0;for(int n=0;n<3;n++){W x=W(1)<<bit(l),y=W(1)<<bit(h);int d=delta(i,j,x,y,false);if(d<dc){dc=d;b=x;e=y;}}
    double T=0.25+(3.0+(z%4))*pow(1.-(it%35000)/35000.,2);
    if(dc<=0||double(r())/double(UINT64_MAX)<exp(-dc/T))delta(i,j,b,e,true);
   }
  }
 }
};
int main(int argc,char**v){if(argc!=5)return 1;ifstream f(v[3]);vector<W>s;string a;
 while(f>>a)if(a.size()==32){W x=0;for(int i=0;i<32;i++)if(a[i]=='1')x|=W(1)<<i;s.push_back(x);}
 if(s.size()!=25)return 2;Search p(stoi(v[1]));p.run(s,stoi(v[2]),v[4]);}

