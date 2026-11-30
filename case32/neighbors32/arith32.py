"""Exact rational form obstructions for 27 binary indicator rows on at most 32 positions."""
from functools import lru_cache
from math import isqrt, prod, lcm
import numpy as np
from flint import fmpz_mat
from exact_adaptive import Exact
from exact_math import pivots_if_psd

# Any subset of primes supplies a sound filter. Zero Gram determinants are retained.
PRIMES=(2,3,5,7,11,13,17,19,23,29,31,37,41,43,47)
@lru_cache(200000)
def unit(a,p):
    t=0
    while a%p==0:
        a//=p;t+=1
    return t%2,a%(8 if p==2 else p)
def hil(a,b,p):
    av,u=unit(a,p);bv,v=unit(b,p)
    if p==2:
        return (((u-1)//2)*((v-1)//2)+av*((v*v-1)//8)+bv*((u*u-1)//8))%2
    return (av*bv*((p-1)//2)+bv*(pow(u,(p-1)//2,p)!=1)+av*(pow(v,(p-1)//2,p)!=1))%2
def locally_square(x,p):
    v,u=unit(x,p)
    return not v and (u==1 if p==2 else pow(u,(p-1)//2,p)==1)
def hasse_from_minors(ms,p):
    # kth rational diagonal is ms[k]/ms[k-1], symbol (ms[k-1], -ms[k])
    return sum(hil(a,-b,p)for a,b in zip(ms,ms[1:]))%2
def gram(st):
    K=np.empty((27,27),int);K[0,0]=32-st.p;K[1:,1:]=st.G
    K[1:,0]=K[0,1:]=np.diag(st.G)
    return K
def minors(st):
    K=gram(st).tolist()
    return [1]+[int(fmpz_mat([row[:i] for row in K[:i]]).det())for i in range(1,28)]
class Arithmetic(Exact):
 def leverage(self,U):
    if self.p<2:return super().leverage(U)
    if not len(U):return U
    B=self.B.tolist(); F=fmpz_mat(B);det_b=int(F.det())
    if det_b<=0 or pivots_if_psd(B)!=list(range(len(B))):return super().leverage(U)
    d=det_b*8**(26-len(self.counts))//prod(self.counts)
    Z,D=F.inv().numer_denom();D=int(D);T=[[int(Z[i,j])for j in range(len(B))]for i in range(len(B))]
    C=lcm(*self.counts)
    guard=8*C*144*max(abs(x) for row in T for x in row)+D*26*11*C+8*C*D
    kind=np.int64 if guard<2**62 else object
    V=np.column_stack((np.ones(len(U),dtype=np.int64),U)).astype(kind)
    extra=sum(v*(n-v)*(C//n)for v,n in zip(V[:,1:].T,self.counts))
    den=8*C*D
    nums=den-8*C*((V@np.asarray(T,dtype=kind))*V).sum(axis=1)-D*extra
    if self.p>=5:return U[nums>=0] # singular prefixes may still have a realization
    cache={};ms=None
    for z0 in np.unique(nums):
        z=int(z0)
        if z<=0: cache[z]=z==0;continue
        a,rem=divmod(d*z,den);assert rem==0
        if self.p==4:cache[z]=isqrt(a)**2==a;continue
        if ms is None:
            ms=minors(self);assert ms[-1]==d
            hs={p:hasse_from_minors(ms,p) for p in PRIMES}
        for p in PRIMES:
            if self.p==2 and not locally_square(-a,p):continue
            h=hs[p]^hil(d,z*den,p)^hil(a,-1,p)
            # For codimension two the possible complement has determinant a;
            # its Hasse sign equals (x,-a), forced positive if -a is a square.
            if h:cache[z]=False;break
        else:cache[z]=True
    return U[np.fromiter((cache[int(z)] for z in nums),bool,len(nums))]

