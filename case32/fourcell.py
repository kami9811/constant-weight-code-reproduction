"""Enumerate restrictions to the 14 lighter coordinates through an anchored codeword."""
from cp32 import *
from flint import fmpz_mat
from fractions import Fraction as F
from operator import itemgetter
def ivals(i,j,G,h):
 q=G[i,j];l=(13-h)
 return list(range(max(0,q-min(l[i],l[j]),h[i]+h[j]-14),1+min(q,h[i],h[j],q-max(0,l[i]+l[j]-18))))
@lru_cache(None)
def hist(n,s,k,hi2):
 if n==0:return [(0,)*(k+1)] if s==0 and hi2>=0 else []
 if k<0 or s<0 or s>k*n or hi2*n<s*s:return []
 if k==0:return [(n,)] if s==0 else []
 out=[]
 for x in range(min(n,s//k)+1):
    for tail in hist(n-x,s-k*x,k-1,hi2-k*k*x):out.append(tail+(x,))
 return out
def rootlist(g,anchor=None):
 nb=nbad(g);G=codegram(g);deg=np.array([sum(i in e for e in g)for i in range(26)]);h=5+deg
 i=int(deg.argmax()) if anchor is None else anchor
 bad=list(range(nb))
 if i not in bad:bad.append(i)
 bad.sort(key=lambda j:(j!=i,-deg[j],j));rr=[j for j in range(26)if j not in bad];r=len(rr)
 M=np.empty((27,27),dtype=int);M[0,0]=32;M[0,1:]=M[1:,0]=13;M[1:,1:]=G
 T=np.zeros((len(bad)+2,27),dtype=int);T[0,0]=1
 for j,z in enumerate(bad):T[1+j,z+1]=1
 T[-1,1+np.array(rr)]=1
 B=T@M@T.T
 Q,D=fmpz_mat(B.tolist()).inv().numer_denom();D=int(D)
 Q=[[int(Q[j,k])for k in range(len(B))]for j in range(len(B))]
 hi=int(h[i]);cap=10*hi
 ranges=[ivals(i,j,G,h) if j!=i else [hi] for j in bad];hv=ivals(i,rr[0],G,h)
 small=min(hv);large=max(hv);count=0;V=[]
 for tup in itertools.product(*ranges):
    SUM=cap-sum(tup)
    if not r*small<=SUM<=r*large:continue
    b=[hi,*tup,SUM]
    N=sum(int(b[j])*int(b[k])*Q[j][k]for j in range(len(b))for k in range(len(b)))
    residual=F(hi*D-N,D)
    bound=int((8*residual+F(SUM*SUM,r)).__floor__())
    for freq in hist(r,SUM,large,bound):
        if any(freq[:small]):continue
        aj=[None]*26
        for z,x in zip(bad,tup):aj[z]=int(x)
        for z,x in zip(rr,(a for a,v in enumerate(freq)for _ in range(v))):aj[z]=x
        V.append(tuple(aj))
 return i,V
if __name__=='__main__':
 gs=list(all_graphs(5));import sys
 for ix in map(int,sys.argv[1:]):
    i,p=rootlist(gs[ix]);print(ix,i,len(p),flush=True)

