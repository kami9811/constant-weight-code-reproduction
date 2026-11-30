"""Exact complement dimension, Gram dot products and arithmetic screens at any rank."""
import functools,math
import numpy as np
from flint import fmpz_mat,fmpz
from arith32 import gram,PRIMES,locally_square,hil,hasse_from_minors
from exact_math import pivots_if_psd
def squarefree(x):return math.prod(int(p) for p,t in fmpz(x).factor()if t%2)
def diagmin(K,J):
    K=K[np.ix_(J,J)].tolist()
    return [1]+[int(fmpz_mat([r[:i]for r in K[:i]]).det())for i in range(1,len(K)+1)]
class Geometry:
 def __init__(self,st,U):
    self.st=st;self.U=U;B=st.B.tolist();J=pivots_if_psd(B)
    self.J=J;self.valid=np.zeros(len(U),bool)
    if J is None or not len(U):return
    self.rank=26-len(st.rows)+len(J);self.codim=32-st.p-self.rank
    if self.codim<0:return
    BB=fmpz_mat([[B[i][j]for j in J]for i in J]);Z,D=BB.inv().numer_denom();D=int(D)
    C=math.lcm(*st.counts);L=math.lcm(D,8*C);self.den=L
    Y=np.column_stack((np.ones(len(U),np.int64),U))
    T=np.array([[int(Z[i,j])for j in range(len(J))]for i in range(len(J))],object)
    lim=max(abs(t)for t in T.ravel())*(L//D)*144+26*L*11*max(st.counts)
    kind=np.int64 if lim<2**62 else object;V=Y[:,J].astype(kind);self.V=V
    Z=T.astype(kind);self.gcoef=(V@Z)*(L//D);self.goodcoef=U.astype(kind)*np.array([L//(8*n)for n in st.counts],dtype=kind)
    valid=np.ones(len(U),bool)
    for j in set(range(len(B)))-set(J):
        valid&=(V@Z)@np.array([B[i][j]for i in J],dtype=kind)==D*Y[:,j]
    self.rad=L-(self.gcoef*V).sum(axis=1)+(self.goodcoef*U).sum(axis=1)-(L//8)*U.sum(axis=1)
    valid&=self.rad>=0
    if self.codim==0:valid&=self.rad==0
    self.valid=valid;self.fullgram=gram(st);self._ms=None
 def basismin(self):
    if self._ms is None:
        if self.rank==27:ids=list(range(27))
        else:ids=pivots_if_psd(self.fullgram.tolist())
        self._ms=diagmin(self.fullgram,ids)
    return self._ms
 @functools.cached_property
 def d(self):return self.basismin()[-1]
 @functools.cached_property
 def hs(self):return {p:hasse_from_minors(self.basismin(),p)for p in PRIMES}
 @functools.cached_property
 def sf(self):return squarefree(self.d)
 def ok_one(self,z):
    if z==0:return True
    if self.codim==1:
        a,r=divmod(self.d*z,self.den);assert not r
        return math.isqrt(a)**2==a
    if self.codim in (2,3):
        a,r=divmod(self.d*z,self.den);assert not r
        for p in PRIMES:
            if self.codim==3 and not locally_square(-a,p):continue
            if self.hs[p]^hil(self.d,z*self.den,p)^hil(a,-1,p):return False
    return True
 def screen(self):
    if not self.valid.any():return self.valid
    if self.codim in(1,2,3):
        good={int(z):self.ok_one(int(z))for z in np.unique(self.rad[self.valid])}
        self.valid&=np.fromiter((good.get(int(z),False)for z in self.rad),bool,len(self.rad))
    return self.valid
 def relations(self,i):
    # Candidate partner patterns can realize an intersection only within the class bounds.
    a=self.U[i];c=a.sum();cs=self.U.sum(axis=1);A=c==10;B=cs==10
    low=np.maximum(0,self.U+a-self.st.counts).sum(axis=1);high=np.minimum(self.U,a).sum(axis=1)
    base=self.gcoef@self.V[i]-self.goodcoef@a
    ra=int(self.rad[i]);D=self.den;G=self.codim;rs=self.rad
    small=max((abs(int(b))for b in base),default=0)+D
    big=small**2+abs(ra)*max(map(abs,map(int,rs)),default=0)>=2**62
    if big:base=base.astype(object);rs=rs.astype(object)
    out=np.zeros(len(self.U),bool)
    for l in range(1,7):
        t=l-4+(A&B);valid=self.valid&(low<=l)&(l<=high)&~out
        valid&=~((not A)&(~B)&(t==2))
        ids=np.flatnonzero(valid)
        if not len(ids):continue
        h=base[ids]+D//8*l;v=ra*rs[ids]-h*h
        if G<=1:out[ids[v==0]]=True;continue
        if G==2:
            out[ids[v==0]]=True
            pos=v>0;ix=ids[pos];vv=v[pos]
            if not len(ix):continue
            sf=self.sf
            for mod in (64,63,65,11,17,19):
                if not len(ix):break
                sq=np.zeros(mod,bool);sq[(np.arange(mod)**2)%mod]=True
                take=sq[np.asarray((vv%mod)*(sf%mod)%mod,dtype=int)];ix=ix[take];vv=vv[take]
            for k,z in zip(ix,vv):
                a=int(z)*sf
                if math.isqrt(a)**2==a:out[k]=True
        else:out[ids[v>=0]]=True
    return out

