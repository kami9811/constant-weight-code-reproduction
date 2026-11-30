"""An exact rank-five complement test from a labelled distribution of exceptional-row incidences."""
from deepmask import Masks,Lift,all_graphs,nbad
from geometry32 import Geometry
from trade32 import Trades
from flint import fmpz_mat
from itertools import product
from collections import Counter
from functools import lru_cache
import sys,math,json,time
from pathlib import Path
import numpy as np
def flatten(x):return tuple(z for r in x for z in r)
def gramdet(h):return int(fmpz_mat(h).det()) if h else 1
class Project:
 def __init__(self,j,layout,seconds,mode='normal'):
    self.g=g=list(all_graphs(5))[j];self.n=n=nbad(g);st=Lift(g);self.ids=ks=[(c,m)for c,m,k in layout]
    self.count=tuple(k for c,m,k in layout);self.concise=mode;self.deadline=time.monotonic()+seconds
    U=np.asarray([[m>>i&1 for i in range(n)]+[10+c-m.bit_count()]for c,m in ks],dtype=int)
    z=Geometry(st,U);assert z.codim==5;self.L=z.den;self.det=z.d;self.rad=list(map(int,z.rad))
    self.base=ba=np.asarray(-z.gcoef@z.V.T+z.goodcoef@U.T,object)
    t=template(j);self.options={};self.ells={};self.hfeature=[[1,1-c]+[m>>i&1 for i in range(n)]for c,m in ks]
    for i,(c,m) in enumerate(ks):
        for a,(d,h) in enumerate(ks):
            low=max(2 if c==d==0 else 3,(m&h).bit_count()+max(0,20+c+d-m.bit_count()-h.bit_count()-(26-n)))
            hi=min(5,(m&h).bit_count()+min(10+c-m.bit_count(),10+d-h.bit_count()))
            el=[l for l in range(low,hi+1)if t[0].compatible(c,m,d,h,l-4+int(c==d==0))and t[1].ok(c,m,d,h,l-4+int(c==d==0))]
            self.ells[i,a]=el;self.options[i,a]=tuple(int(ba[i,a])-self.L//8*l for l in el)
    self.stats=Counter()
 def check(self,anchor=True):
    # The class of each pivot is selected adaptively. Given a hypothetical completion,
    # every requested occurrence has exactly one extension in its enumerated domain.
    def go(basis,H,inverse,den,D,groups,allp):
        self.stats[len(basis)]+=1
        if sum(self.stats.values())%127==0 and time.monotonic()>self.deadline:raise TimeoutError
        k=len(basis);counts=[self.count[i]-basis.count(i)for i in range(len(self.count))]
        # Retain only real-compatible vectors. At rank five every vector is forced by
        # its dot products with the pivot set. A zero-complement vector fits at any rank.
        pools=[]
        for a,num in enumerate(counts):
            if not num:pools.append([]);continue
            v=groups[a];live=[]
            for x in v:
                val=self.rad[a]*den-sum(z*w for z,w in zip(x,matvec(inverse,x)))
                if val<0 or k==5 and val!=0:continue
                if k==4 and val>0 and not issq(self.det*val*self.L):continue
                live.append((x,val))
            if not live:return False
            pools.append(live)
        # Entries in the pivot rows of P must sum to zero separately on A/B,
        # and on each known exceptional row. P^2=P gives the second moments.
        for j,a in enumerate(basis):
            for t in range(len(self.hfeature[0])):
                b=-sum(H[j][i]*self.hfeature[s][t]for i,s in enumerate(basis))
                if not bound(pools,counts,lambda s,x:self.hfeature[s][t]*x[j],b):return False
            for i in range(j+1):
                b=self.L*H[i][j]-sum(H[i][l]*H[j][l]for l in range(k))
                if not bound(pools,counts,lambda s,x:x[i]*x[j],b):return False
        # Identify an atom whose remaining realizations are all in the pivot span.
        # Candidate multiplicities of exact directions are themselves bounded by
        # the allowed self-angle (a repeated residual needs offdot = radius).
        forced={}
        for a,v in enumerate(pools):
            if not v:continue
            zero=[x for x,sq in v if not sq]
            if len(zero)==len(v):
                if self.rad[a] not in self.options[a,a] and counts[a]>len(zero):return False
                forced[a]=zero
        if forced:
            # Iterative arc-consistency on vectors already in the span, including
            # multiplicity; no heuristic deletion here.
            sig={a:set(v)for a,v in forced.items()};anychange=True
            while anychange:
                anychange=False
                for a in sig:
                    for x in list(sig[a]):
                        vx=matvec(inverse,x)
                        for b,ys in sig.items():
                            req=counts[b]-int(a==b);lim=1 if self.rad[b] not in self.options[b,b]else counts[b]
                            support=sum(lim for y in ys if sum(z*w for z,w in zip(vx,y))in tuple(den*q for q in self.options[a,b]))
                            if support<req:
                                sig[a].remove(x);anychange=True;break
                    if not sig[a] or (self.rad[a]not in self.options[a,a]and len(sig[a])<counts[a]):return False
        if len(forced)==sum(bool(q)for q in counts):
            self.stats['compatible']+=1;return True
        # A class may consist entirely of already-spanned vectors or contain an
        # independent pivot. Do not force the latter unless it cannot be avoided.
        must=[]
        for a,v in enumerate(pools):
            if not v or a in forced:continue
            zero=sum(d==0 for x,d in v);repeat=self.rad[a]in self.options[a,a]
            if not zero or (not repeat and zero<counts[a]):must.append(a)
        if must:
            a=min(must,key=lambda s:(sum(d>0 for x,d in pools[s]),-counts[s],self.rad[s]))
            cands=[(a,x,d)for x,d in pools[a] if d]
        else:
            # A completion of full residual rank has at least one such pivot.
            cands=[(a,x,d)for a,v in enumerate(pools)for x,d in v if d]
        for a,x,sq in cands:
            V=matvec(inverse,x);newH=[list(r)+[t]for r,t in zip(H,x)]+[list(x)+[self.rad[a]]]
            assert sq==gramdet(newH)
            top=[[((sq*inverse[i][j]+V[i]*V[j])//den)for j in range(k)]+[-V[i]]for i in range(k)]
            newinv=top+[[-v for v in V]+[den]]
            gs=[[(vec+(q,))for vec,d in pv for q in self.options[a,t]]for t,pv in enumerate(pools)]
            if go(basis+[a],newH,newinv,sq,D,gs,allp):return True
        return False
    return go([],[],[],1,None,[[()]for _ in self.ids],[])
def matvec(A,x):return [sum(v*w for v,w in zip(row,x))for row in A]
def bound(pools,cs,func,b):
    lo=hi=0;g=0
    for s,p in enumerate(pools):
        if not p:continue
        v=[func(s,x)for x,_ in p];l,h=min(v),max(v);lo+=l*cs[s];hi+=h*cs[s]
        for t in v:g=math.gcd(g,t-l)
    return lo<=b<=hi and (not g or not (b-lo)%g)
def issq(z):return z>=0 and math.isqrt(z)**2==z
@lru_cache(None)
def template(j):
    g=list(all_graphs(5))[j];return Masks(g,j),Trades(g)
if __name__=='__main__':
 j=int(sys.argv[1]);lim=float(sys.argv[2]);src=Path(f'labeled-{j}.jsonl')
 for ln in src.open():
    i,arr=json.loads(ln)
    if arr is None:continue
    for t,layout in enumerate(arr):
        p=Project(j,layout,lim);ts=time.monotonic()
        try:ans=p.check()
        except TimeoutError:ans='TIME'
        print(j,i,t,ans,dict(p.stats),round(time.monotonic()-ts,1),flush=True)

