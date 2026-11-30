"""Compare the factored projection with the inverse of the full augmented Gram.
Every surviving exceptional incidence and every feasible coordinate-pair overlap is checked."""
from pathlib import Path
import sys,os
from collections import Counter
import numpy as np
from flint import fmpz_mat
HERE=Path(__file__).resolve().parent
def run(j,location):
 os.chdir(location);sys.path[:0]=[str(location),str(location.parent)]
 from quickscreen import Frame
 f=Frame(j);n=f.n
 d=[[0]*26 for _ in range(26)]
 for a,b in f.g:d[a][b]+=1;d[b][a]+=1
 K=[[32]+[13]*26]+[[13]+[8*(a==b)+5-d[a][b] for b in range(26)] for a in range(26)]
 G=fmpz_mat(K);Z,den=G.inv().numer_denom();den=int(den)
 assert int(G.det())==f.d and den!=0
 q=26-n
 assert q>1 and 8*int(Z[n+1,n+1]-Z[n+1,n+2])==den
 # The full coordinate vectors use the first h ordinary positions. Changing the
 # overlap of their ordinary supports by one changes the inverse-Gram dot by 1/8.
 actual=[];masks=[];weight=[]
 for a,(c,m)in enumerate(f.types):
  bits=[m>>i&1 for i in range(n)];h=10+c-sum(bits);assert 0<=h<=q
  actual.append([1]+bits+[int(i<h)for i in range(q)])
  masks.append(m);weight.append(h)
 X=fmpz_mat(actual);C=X*Z*X.transpose()
 total=0
 for a,(c,x)in enumerate(f.types):
  assert (den-int(C[a,a]))*f.L==den*f.rad[a]
  baseline=list(map(int,-f.G.gcoef@f.G.V[a]+f.G.goodcoef@f.U[a]))
  for b,(e,y)in enumerate(f.types[:a+1]):
   common=(x&y).bit_count();base=common+min(weight[a],weight[b])
   lower=max(2 if (c,e)==(0,0)else 3, common+max(0,weight[a]+weight[b]-q))
   upper=min(5,base)
   if lower>upper:continue
   expect=-int(C[a,b])*8+den*base
   # 8den P_ab = expect - den*ell for distinct coordinates of intersection ell.
   assert expect*f.L==baseline[b]*8*den,(j,a,b)
   total+=upper-lower+1
 print('graph',j,'types',len(f.types),'pair overlaps verified',total,'Gram determinant',f.d,flush=True)
if __name__=='__main__':
 location=Path(sys.argv[1]).resolve()
 for j in (2,7,10):run(j,location)
