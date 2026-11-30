"""Orbit/character obstruction for elementary abelian permutation groups.
Usage: python elem_profiles.py 32 > elem32.in; accepts 16 as well.
"""
import itertools,math,sys
from cyclic32 import partitions,templates
def fixed_possible(orbits,limit,M):
 f=orbits.count(1)
 if f>limit:return False
 best={1:f}
 for v in orbits:
  if v==1:continue
  for p,z in list(best.items()):
   if p*v<M:best[p*v]=max(best.get(p*v,0),z+v)
 return max(best.values())<=limit
def binmin(s,t):
 if t==0:return 0 if s==0 else 10**9
 a,b=divmod(s,t);return t*a*(a-1)//2+a*b
def capacity(vs,M):
 n=32-len(vs)
 return (560//M-n*n+47*n-560)//2
def needed(vs,M,o,k):
 h=[v//math.gcd(v,x)for v,x in zip(vs,k)]
 overlap=sum(max(1,vs[i]*vs[j]//M,h[i]*h[j]//o)-1 for i in range(len(h)) for j in range(i))
 return max(overlap,binmin(sum(v-1 for v in h),o-1))
def cases(M):
 div=[v for v in (1,2,4,8,16,32)if v<=M]
 for A in partitions(14,div):
  for B in partitions(18,div):
   vs=A+B;b=capacity(vs,M)
   if b<0 or not fixed_possible(vs,12,M):continue
   if needed(vs,M,1,[0]*len(vs))>b:continue
   yield A,B
def emit(M):
 div=[v for v in (1,2,4,8,16)if v<=M]
 for i,(A,B)in enumerate(cases(M)):
  vs=A+B;b=capacity(vs,M);ms=max(v for v in div if fixed_possible((v,),14,M))
  pool,P=templates(A,B,ms);p=[row for row in pool if row[0]*(row[1]-row[2])<=5 and needed(vs,M,row[0],row[3])<=b]
  available={row[0] for row in p};seq=[tuple(reversed(rs))for rs in partitions(26,div)if len(rs)+1<=len(vs) and set(rs)<=available and fixed_possible(rs,14,M)]
  print(i,len(A),len(B),P,len(p),len(seq),*vs)
  for o,d,di,k,_,_ in p:print(o,d,di,*k)
  for rs in seq:print(len(rs),*rs)
if __name__=='__main__':emit(int(sys.argv[1]))
