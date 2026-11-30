// Complete one-word extension of a balanced 25-word seed; all coordinates of load 9 are forced.
#include <set>
#include <string>
template<class F> inline bool visit_sub(uint32_t bits,int need,F&& callback){
 if(need<0||need>__builtin_popcount(bits))return false;
 if(!need)return callback(uint32_t(0));
 if(need==__builtin_popcount(bits))return callback(bits);
 uint32_t a=bits&-bits;bits^=a;
 auto walk=[&](auto&& self,uint32_t b,int k,uint32_t x)->bool{
  if(!k)return callback(x);
  while(__builtin_popcount(b)>=k){uint32_t t=b&-b;b^=t;if(self(self,b,k-1,x|t))return true;}return false;};
 return walk(walk,bits|a,need,0);
}
template<class V> inline bool extend25(const V& words,int* loout=nullptr){
 uint32_t masks[33]={};int c[32]={};for(uint32_t x:words)for(int j=0;j<32;j++)c[j]+=x>>j&1;
 for(int j=0;j<32;j++){if(c[j]<9||c[j]>11)return false;masks[c[j]]|=uint32_t(1)<<j;}
 int low=__builtin_popcount(masks[9]);if(loout)*loout=low;
 if(low<5||low>10)return false;
 return visit_sub(masks[10],13-low,[&](uint32_t z){uint32_t w=z|masks[9];
  for(uint32_t a:words)if(__builtin_popcount(a&w)>5)return false;
  std::ofstream f("solution26-near25.txt");for(uint32_t a:words)f<<a<<"\n";f<<w<<"\n";return true;});
}
