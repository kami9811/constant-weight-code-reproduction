// Fourteen fixed words and six moving pairs in the minimum-support (8 transpositions) branch.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <unordered_set>
#include <vector>
using namespace std;using W=uint32_t;int pc(W x){return __builtin_popcount(x);}
struct Row{W y;int d,delta[6];};
struct S{
 int id,typ,a,A,k[6],E,F[6],tar[24],cap[24][24],low[24][24],full[24]{},co[24][24]{},used[6]{},want,remdeg[14]{};
 vector<Row> rows;vector<int> take;vector<array<int,16>> group;long long nodes=0,limit;bool time=false;int depth=0;
 bool input(){if(!(cin>>id>>typ>>a>>A))return false;for(int&i:k)cin>>i;cin>>E;for(int&i:F)cin>>i;for(int j=0;j<16;j++)cin>>tar[j];return true;}
 void build(){
  for(int j=16;j<24;j++)tar[j]=(j-16<a?4:5);want=2*E;int am=(1<<a)-1;
  for(int Y=0;Y<65536;Y++){int t=(13-pc(Y));if(t<0||t%2)continue;t/=2;if(t>5)continue;Row z{};int s=0;
   for(int i=0;i<6;i++){z.delta[i]=5-pc(Y&F[i])-t;if(z.delta[i]<0||z.delta[i]>k[i]){s=100;break;}s+=z.delta[i];}
   if(s>2)continue;
   for(unsigned u=0;u<256;u++)if(pc(u)==t){int d=pc(Y&A)+2*pc(u&am)-5-2*s;if(d<0||d>E)continue;z.y=Y|(u<<16);z.d=d;rows.push_back(z);}
  }
  int pat[16]={};for(int j=0;j<16;j++)for(int i=0;i<6;i++)pat[j]|=((F[i]>>j)&1)<<i;
  array<int,6> p{0,1,2,3,4,5};do{array<int,16> a{};bool good=true;for(int j=0;j<16;j++){int sm=0;
    for(int i=0;i<6;i++)sm|=((pat[j]>>i)&1)<<p[i];int k=find(pat,pat+16,sm)-pat;
    if(k==16||((A>>j^A>>k)&1)){good=false;break;}a[j]=k;}
    if(good)group.push_back(a);
  }while(next_permutation(p.begin(),p.end()));
  for(int i=0;i<24;i++)for(int j=0;j<i;j++){
   bool aa=(i<16?(A>>i&1):(i-16<a))&&(j<16?(A>>j&1):(j-16<a));
   if(i<16){int h=2*pc(pat[i]&pat[j]);low[i][j]=(aa?2:3)-h;cap[i][j]=5-h;}
   else if(j<16){int h=pc(pat[j]);low[i][j]=(aa?2:3)-h;cap[i][j]=5-h;}
   else{low[i][j]=0;cap[i][j]=2;}
  }
 }
 int overlap(W x,W y){W z=x&y;return pc(z)+pc(z>>16);}
 int image(int m,const array<int,16>&p){int v=0;for(W b=m;b;b&=b-1)v|=1<<p[__builtin_ctz(b)];return v;}
 void output(){
  ofstream out("solution26-eight.txt");
  auto maskfix=[](W y){W z=y&65535;for(int j=0;j<8;j++)if(y>>(16+j)&1)z|=W(3)<<(16+2*j);return z;};
  for(int v:take)out<<maskfix(rows[v].y)<<"\n";
  for(int i=0;i<6;i++)for(int s=0;s<2;s++){W x=F[i];for(int j=0;j<8;j++)x|=W(1)<<(16+2*j+((pc(i&j)+s)%2));out<<x<<"\n";}
 }
 bool go(const vector<int>&input,const vector<int>&gr,const vector<int>&cells){
  if(++nodes>limit){time=true;return false;}int h=take.size(),left=14-h;depth=max(depth,h);
  if(!left){if(want||!equal(tar,tar+24,full)||!equal(k,k+6,used))return false;
   for(int t=0;t<h;t++)if(remdeg[t])return false;output();return true;}
  if((int)input.size()<left||want<0)return false;
  W forced=0,no=0;for(int i=0;i<24;i++){int r=tar[i]-full[i];if(r<0||r>left)return false;if(!r)no|=1u<<i;if(r==left)forced|=1u<<i;}
  W ban[24]{};for(int i=0;i<24;i++)for(int j=0;j<i;j++){int u=co[i][j];if(u>cap[i][j]||u+left<low[i][j])return false;
    if(u==cap[i][j])ban[i]|=1u<<j;if(u+left==low[i][j])forced|=(1u<<i)|(1u<<j);}
  if(forced&no)return false;vector<int>v;int cs[24]{},pos[14]{},dp=0,ks[6]{};
  for(int z:input){auto&q=rows[z];W x=q.y;if((x&no)||((x&forced)!=forced)||q.d>want)continue;bool ok=true;int spent=0;
   for(int i=0;i<6;i++)if(used[i]+q.delta[i]>k[i])ok=false;
   for(W b=x;b&&ok;b&=b-1)if(ban[__builtin_ctz(b)]&x)ok=false;
   if(!ok)continue;int dd[14]{};for(int i=0;i<h;i++){dd[i]=5-overlap(x,rows[take[i]].y);if(dd[i]<0||dd[i]>remdeg[i]){ok=false;break;}spent+=dd[i];}
   if(!ok||spent>q.d||(left==1&&spent!=q.d))continue;
   for(int i=0;i<h;i++)pos[i]+=(dd[i]>0);for(int i=0;i<6;i++)ks[i]+=(q.delta[i]>0);if(q.d)dp++;
   for(W b=x;b;b&=b-1)cs[__builtin_ctz(b)]++;v.push_back(z);
  }
  int N=v.size();if(N<left)return false;int best=N+1,mode=-1,idx=0,bval=0;
  auto update=[&](int num,int mo,int ix,int val){if(num<best){best=num;mode=mo;idx=ix;bval=val;}};
  for(int i=0;i<24;i++){int r=tar[i]-full[i];if(cs[i]<r||N-cs[i]<left-r)return false;if(r)update(cs[i],0,i,1);if(left-r)update(N-cs[i],0,i,0);}
  for(int i=0;i<h;i++)if(remdeg[i])update(pos[i],1,i,0);for(int i=0;i<6;i++)if(k[i]>used[i])update(ks[i],2,i,0);if(want)update(dp,3,0,0);
  if(!best)return false;unordered_set<W>seen;for(int z:v){auto&q=rows[z];W x=q.y;
   if((mode==0&&int(x>>idx&1)!=bval)||(mode==1&&overlap(x,rows[take[idx]].y)==5)||(mode==2&&!q.delta[idx])||(mode==3&&!q.d))continue;
   W fi=x&65535,mi=x>>16;int canon=fi;for(int ix:gr)canon=min(canon,image(fi,group[ix]));
   int cm=0;for(int c:cells){int s=pc(mi&c);for(int mask=c;s--;mask&=mask-1)cm|=mask&-mask;}
   if(!seen.insert(canon|(W(cm)<<16)).second)continue;
   vector<int>ng,nc;for(int id:gr)if(image(fi,group[id])==int(fi))ng.push_back(id);for(int m:cells){if(m&mi)nc.push_back(m&mi);if(m&~mi)nc.push_back(m&~mi);}
   int ds[14]{};int delta=0;for(int i=0;i<h;i++){ds[i]=5-overlap(x,rows[take[i]].y);remdeg[i]-=ds[i];delta+=ds[i];}remdeg[h]=q.d-delta;
   take.push_back(z);want-=q.d;for(int i=0;i<6;i++)used[i]+=q.delta[i];for(W b=x;b;b&=b-1){int i=__builtin_ctz(b);full[i]++;for(W e=x&((1u<<i)-1);e;e&=e-1)co[i][__builtin_ctz(e)]++;}
   if(go(v,ng,nc))return true;
   for(W b=x;b;b&=b-1){int i=__builtin_ctz(b);full[i]--;for(W e=x&((1u<<i)-1);e;e&=e-1)co[i][__builtin_ctz(e)]--;}
   for(int i=0;i<6;i++)used[i]-=q.delta[i];want+=q.d;take.pop_back();for(int i=0;i<h;i++)remdeg[i]+=ds[i];if(time)return false;
  }return false;
 }
 bool run(){vector<int>v(rows.size()),g(group.size()),c; iota(v.begin(),v.end(),0);iota(g.begin(),g.end(),0);if(a)c.push_back((1<<a)-1);if(a<8)c.push_back(255^((1<<a)-1));return go(v,g,c);}
};
int main(int argc,char**argv){long long limit=stoll(argv[1]);while(true){S s;if(!s.input())break;s.limit=limit;s.build();bool ans=s.run();cout<<s.id<<" "<<s.typ<<" "<<s.rows.size()<<" "<<s.nodes<<" "<<s.depth<<" "<<s.time<<" "<<ans<<endl;if(ans)return 0;}}

