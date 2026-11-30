// Two-row replacements of balanced 25-word seeds; all final 26-word witnesses tested directly.
#define main old_walk_main
#include "walk25.cpp"
#undef main
struct Candidate{W x;int e;};
struct PairWalk:Walk{
 vector<W> masks[12][14]; long long pairs=0,trials=0;
 PairWalk(unsigned seed):Walk(seed){}
 bool step(const Code&c,int u,int v){
  vector<W> b;for(int i=0;i<25;i++)if(i!=u&&i!=v)b.push_back(c[i]);
  int e=0,col[32]{};W cls[12]{};for(int i=0;i<23;i++){
   for(int j=0;j<i;j++)e+=5-pop(b[i]&b[j]);for(W t=b[i];t;t&=t-1)col[__builtin_ctz(t)]++;}
  if(e>8)abort();for(int j=0;j<32;j++){if(col[j]<7||col[j]>11)abort();cls[col[j]]|=W(1)<<j;}
  shuffle(b.begin(),b.end(),pr);vector<Candidate> cand;
  int a=pop(cls[7]),maxd=8-e;if(a>13)return false;
  for(int q=8;q<=10;q++)for(int s=0;s<=min(13,pop(cls[q]));s++)masks[q][s]=sub(cls[q],s);
  for(int h=0;h<=maxd;h++)for(int i=0;i<=min(13-a,pop(cls[8]));i++){
    // A final word has weight 13 and contributes additional defect h against the 23 rows.
    int b9=15+h-3*a-2*i,b10=13-a-i-b9;
    if(b9<0||b10<0||b9>pop(cls[9])||b10>pop(cls[10]))continue;
    for(W xx:masks[8][i])for(W y:masks[9][b9]){W xy=cls[7]|xx|y;
     for(W z:masks[10][b10]){W q=xy|z;words++;bool ok=true;
      for(W old:b)if(pop(q&old)>5){ok=false;break;}
      if(ok)cand.push_back({q,h});}}
  }
  bool orig=false;for(size_t i=0;i<cand.size();i++)for(size_t j=0;j<i;j++){
   auto [x,ex]=cand[i];auto [y,ey]=cand[j];int d=5-pop(x&y);
   if(d<0||e+ex+ey+d>8||(cls[8]&~(x|y))||(cls[10]&x&y))continue;
   if((x==c[u]&&y==c[v])||(x==c[v]&&y==c[u])){orig=true;continue;}
   pairs++;Code out=c;out[u]=x;out[v]=y;auto key=shape(out);
   if(!seen.insert(key).second)continue;int l=-1;
   if(extend25(out,&l))return true;if(l<2||l>10)abort();
   bag.push_back(out);if(l>=5 && bag.size()%20==0){ofstream f("bridge-seeds25.txt",ios::app);f<<l;for(auto w:out)f<<" "<<w;f<<"\n";}
  }
  if(!orig)abort();return false;
 }
 bool iterate(int limit){
  for(int t=0;t<limit;t++){int i=pr()%25,j=pr()%24;if(j>=i)j++;
   size_t k=pr()%bag.size();if(t%4&&bag.size()>100)k=bag.size()-1-pr()%100;
   Code c=bag[k];if(step(c,i,j))return true;
   if(t%50==0)cout<<t<<" signatures "<<bag.size()<<" replacements "<<pairs<<" candidates "<<words<<endl;
  }return false;
 }
};
int main(int argc,char**argv){PairWalk w(stoul(argv[2]));w.read(argv[1]);return w.iterate(stoi(argv[3]))?0:1;}

