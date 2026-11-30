// Exact integer moment tests for linear combinations of exceptional incidence rows,
// their class indicators and Gram row observables. No optimization library is used.
#include <algorithm>
#include <array>
#include <cstdint>
#include <numeric>
#include <vector>
using namespace std;using I=int64_t;using U=uint64_t;
struct Axis{
 int n,d,nr,jp,threshold,cap;const int *X,*G,*cl,*pos;int* pick,*valid;vector<int> idx,sg,z,stamp,counts;int tick=0,best;
 bool feasible(U levels,int b,int s,int q){
    if(!b)return s==0&&q==0;if(!levels)return false;
    int lo=__builtin_ctzll(levels)-30,hi=63-__builtin_clzll(levels)-30;
    if(s<b*lo||s>b*hi||q>(lo+hi)*s-b*lo*hi)return false;
    int p=lo,r=hi;for(U u=levels;u;u&=u-1){int h=__builtin_ctzll(u)-30;if(b*h<=s)p=h;if(b*h>=s){r=h;break;}}
    if(q<(p+r)*s-b*p*r)return false;
    // The first and second moments lie in the integral lattice spanned by level differences.
    int g1=0,g2=0;for(U u=levels;u;u&=u-1){int h=__builtin_ctzll(u)-30;g1=gcd(g1,h-lo);g2=gcd(g2,h*h-lo*lo);}
    return (!g1||(s-b*lo)%g1==0)&&(!g2||(q-b*lo*lo)%g2==0);
 }
 void consider(U lev){
    if(!lev)return;int load=0;for(U u=lev;u;u&=u-1)load+=counts[__builtin_ctzll(u)];
    if(load>=best*cap)return;
    tick++;int num=0;
    for(int j=0;j<n;j++)if(valid[j]&&(lev&(U(1)<<(z[j]+30)))){int a=cl[j];if(!pos[j])return;if(stamp[a]!=tick){stamp[a]=tick;if(++num>=best)return;}}
    if(!num)return;best=num;for(int j=0;j<n;j++)pick[j]=stamp[cl[j]]==tick;
 }
 void eval(){
    int b=G[0],sum=0,ss=0;
    for(int i=0;i<(int)idx.size();i++){sum+=sg[i]*G[idx[i]];for(int j=0;j<(int)idx.size();j++)ss+=sg[i]*sg[j]*G[idx[i]*d+idx[j]];}
    U levels=0;fill(counts.begin(),counts.end(),0);for(int a=0;a<n;a++)if(valid[a]){
        int y=0;for(int i=0;i<(int)idx.size();i++)y+=sg[i]*X[a*d+idx[i]];
        z[a]=y;levels|=U(1)<<(30+y);counts[30+y]++;}
    if(!feasible(levels,b,sum,ss)){fill(valid,valid+n,0);return;}
    U impossible=0,must=0;for(U u=levels;u;u&=u-1){
       int v=__builtin_ctzll(u),h=v-30;
       if(!feasible(levels,b-1,sum-h,ss-h*h))impossible|=U(1)<<v;
       if(best>1&&!feasible(levels^(U(1)<<v),b,sum,ss))must|=U(1)<<v;
    }
    if(impossible){for(int i=0;i<n;i++)if(valid[i]&&(impossible&(U(1)<<(30+z[i]))))valid[i]=0;levels&=~impossible;}
    for(U u=must&levels;u;u&=u-1)consider(u&-u);
    if(best<=1)return;
    // For each adjacent gap in the small alphabet, one of the two signed sides
    // of the quadratic has positive total as prescribed by the Gram matrix.
    for(U u=levels;u;u&=u-1){int p=__builtin_ctzll(u);
        for(U v=levels&(~U(0)<<(p+1));v;v&=v-1){int q=__builtin_ctzll(v),a=p-30,c=q-30,t=ss-(a+c)*sum+b*a*c;
            U between=((U(1)<<q)-1)&(~U(0)<<(p+1));if(t<0)consider(levels&between);
            if(t>0)consider(levels&~(between|(U(1)<<p)|(U(1)<<q)));}}
 }
 void rec(int i,int target){if(!target){eval();return;}for(int a=i;a+target<=d;a++){idx.push_back(a);sg.push_back(1);rec(a+1,target-1);
    if(idx.size()>1){sg.back()=-1;rec(a+1,target-1);}sg.pop_back();idx.pop_back();}}
 void run(){best=threshold;z.resize(n);stamp.assign(nr,0);counts.resize(64);
    cap=max(1,(n+nr-1)/nr)*4;
    for(int k=1;k<=jp;k++)rec(1,k);}
};
extern "C" int axis(int n,int d,int nr,int depth,int threshold,const int*X,const int*G,const int*cl,const int*positive,int*chosen,int*valid){
 Axis a{n,d,nr,depth,threshold,0,X,G,cl,positive,chosen,valid};a.run();return a.best;
}

