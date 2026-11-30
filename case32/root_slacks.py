from cp32 import *
from itertools import product
def slack(S,deg,E):
 t=len(S);da=sum(deg[i] for i in S);h=sum(i in S and j in S for i,j in E);sA=5*t+da;sB=8*t-da
 return 5*comb(t,2)-h-minpair(14,sA)-minpair(18,sB)
def check(g):
 n=nbad(g);deg=Counter(x for e in g for x in e);J=[]
 for bits in product((0,1),repeat=n):
  for k in range(27-n):
   S={i for i,b in enumerate(bits) if b}|set(range(n,n+k));t=len(S)
   if t<2 or t>24:continue
   h=slack(S,deg,g);J.append((h,t,sum(bits),bits,k))
 return min(J),Counter(v[0] for v in J).most_common()[-4:]
if __name__=='__main__':
 for i,g in enumerate(all_graphs(5)):
  if i in [0,4,13,26,37,47,63,65]:print(i,g,check(g))

