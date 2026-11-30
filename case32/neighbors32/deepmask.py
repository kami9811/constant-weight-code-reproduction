"""Root spectrum consistency and square-class compatibility of column pairs in codimension three."""
from arccert32 import run as arc_run
from pairproof import *
from arith32 import PRIMES,unit,hil
from spectrum32 import dotrange,profiles
from functools import lru_cache
class Masks:
 def __init__(self,g,j):
    ar,_=arc_run(j,'use');self.g=g;self.n=nbad(g);self.rep=ar.rep;self.z=ar.zof;self.e=ar.eof;self.domain={}
    for c in (0,1):
        for m in range(1<<self.n):
            self.domain[c,m]=tuple(ar.types.get((c,int(self.rep[m])),()))
 @lru_cache(maxsize=200000)
 def compatible(self,c,m,d,n,t):
    y=m if c else (1<<self.n)-1-m;z=n if d else (1<<self.n)-1-n
    f=sum(((y>>i&1)*(z>>j&1)+(y>>j&1)*(z>>i&1))for i,j in self.g)
    target=(1 if c==d else -1)*((8 if c==d==0 else 5 if c==d else -1)-f)-6*t
    from spectrum32 import supports
    return any(supports(c,h,d,k,t,target)for h in self.domain[c,m]for k in self.domain[d,n])
 @lru_cache(maxsize=20000)
 def pool(self,c,m,known):
    out=[]
    for spec in self.domain[c,m]:
        pts=[list(z)for z in spec]
        for d,t in known:
            if t not in pts[d]:break
            pts[d].remove(t)
        else:out.append(tuple(map(tuple,pts)))
    return tuple(out)
 def local(self,c,m,fixed,tt):
    labels=fixed+[(c,m)];r=len(labels);edges=[[0]*r for _ in labels]
    for i in range(r):
        for j in range(i):edges[i][j]=edges[j][i]=tt[i][j]
    dom=[list(self.pool(c,m,tuple(sorted((labels[j][0],edges[i][j])for j in range(r)if j!=i))))for i,(c,m)in enumerate(labels)]
    if not all(dom):return False
    for i,(c,m)in enumerate(labels):
        s=m if c else (1<<self.n)-1-m
        for j,(d,n)in enumerate(labels[:i]):
            z=n if d else (1<<self.n)-1-n
            f=sum(((s>>a&1)*(z>>b&1)+(s>>b&1)*(z>>a&1))for a,b in self.g)
            target=(1 if c==d else -1)*((8 if c==d==0 else 5 if c==d else -1)-f)-6*edges[i][j]-sum(x*y for x,y in zip(edges[i],edges[j]))
            ok=[False]*len(dom[j]);v=[]
            for u in dom[i]:
                good=False
                for z,t in enumerate(dom[j]):
                    lo,hi=dotrange(u,t)
                    if lo<=target<=hi:good=True;ok[z]=True
                if good:v.append(u)
            dom[i]=v;dom[j]=[t for z,t in zip(ok,dom[j])if z]
            if not v or not dom[j]:return False
    return True
 def apply(self,st,U):
    B=U[:,:self.n]@(1<<np.arange(self.n));cs=U.sum(axis=1)-10;c0=cs.tolist();b0=B.tolist()
    valid=np.fromiter((bool(self.domain[c,m])for c,m in zip(c0,b0)),bool,len(U))
    fx=[];tt=[];over=[]
    for i,x in enumerate(st.prefix):
        c=sum(x)-10;m=sum(t<<j for j,t in enumerate(x[:self.n]))
        tv=U@np.array([s[i]for s in st.types])-4+((cs==0)&(c==0))
        tt.append([sum(b*a for b,a in zip(x,s))-4+int(c==0 and sum(s)==10)for s in st.prefix[:i]]);fx.append((c,m));over.append(tv)
        # Replace large scalar caches by a dense lookup site covering the realized row mask/column values.
        pairs=set(zip(cs[valid].tolist(),B[valid].tolist(),tv[valid].tolist()))
        allow={p for p in pairs if self.compatible(c,m,*p)}
        valid&=np.fromiter((p in allow for p in zip(c0,b0,tv.tolist())),bool,len(U))
    if not fx or not valid.any():return valid
    idx=np.flatnonzero(valid);S=np.column_stack((cs[idx],B[idx],*[v[idx]for v in over]))
    types,rev=np.unique(S,axis=0,return_inverse=True)
    mask=[self.local(int(z[0]),int(z[1]),fx,tt+[list(map(int,z[2:]))]) for z in types]
    valid[idx]=np.asarray(mask,dtype=bool)[rev];return valid
def relation3(geo,i):
    if geo.codim<=2:return geo.relations(i)
    if geo.codim!=3:return geo.valid.copy()
    a=geo.U[i];ca=sum(a)==10;B=geo.U.sum(axis=1)==10;L=geo.den
    lo=np.maximum(0,geo.U+a-geo.st.counts).sum(axis=1);hi=np.minimum(geo.U,a).sum(axis=1)
    base=geo.gcoef@geo.V[i]-geo.goodcoef@a;ra=int(geo.rad[i]);rs=geo.rad
    if ra==0:return geo.relations(i)
    A=-geo.sf*ra*L;filters=[]
    for p in PRIMES:
        b,u=unit(A,p);target=geo.hs[p]^hil(-A,-1,p)
        if p==2 or b or pow(u,(p-1)//2,p)!=1 or target:filters.append((p,b,u,target))
    big=(max(map(abs,map(int,base)),default=0)+L)**2+ra*max(map(abs,map(int,rs)),default=0)>=2**62
    if big:base=base.astype(object);rs=rs.astype(object)
    out=np.zeros(len(a)*0+len(rs),bool)
    for l in range(1,7):
        ids=np.flatnonzero(geo.valid&~out&(lo<=l)&(hi>=l)&~((not ca)&(~B)&(l==6)))
        if not len(ids):continue
        h=base[ids]+L//8*l;v=ra*rs[ids]-h*h;out[ids[v==0]]=True
        pos=v>0;ids=ids[pos];v=v[pos]
        for p,b,u,target in filters:
            if not len(ids):break
            vals=v.copy();par=np.zeros(len(vals),dtype=int)
            still=vals%p==0
            while still.any():
                vals[still]//=p;par[still]^=1;still=vals%p==0
            units=np.asarray(vals%(8 if p==2 else p),int)
            if p==2:sign=(((u-1)//2)*((units-1)//2)+b*((units*units-1)//8)+par*((u*u-1)//8))&1
            else:
                lu=int(pow(u,(p-1)//2,p)!=1);lq=np.ones(p,int);lq[(np.arange(1,p)**2)%p]=0
                sign=(b*par*((p-1)//2)+par*lu+b*lq[units])&1
            good=sign==target;ids=ids[good];v=v[good]
        out[ids]=True
    return out

