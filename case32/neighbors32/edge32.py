from deepmask import *
import ctypes as ct
P=ct.c_void_p
lib=ct.CDLL(str(Path(__file__).with_name('native_edges.dylib').resolve()));lib.edge_masks.argtypes=[ct.c_int,ct.c_int,ct.c_int64,ct.c_int64,ct.c_int64]+[P]*5+[ct.c_int,P,P];lib.edge_masks.restype=None
class Edges:
 def __init__(self,geo,masker):
    self.gg=geo;self.st=st=geo.st;self.U=U=geo.U;self.masker=masker;self.znum=U[:,:st.nb]@(1<<np.arange(st.nb));self.cs=U.sum(axis=1)-10
    self.kind=self.cs*(1<<st.nb)+self.znum;self.lu={};self.ds=np.array([sum(k in e for e in st.edges)for k in range(26)])
    self.pref=[]
    for col in st.prefix:
        self.pref.append((sum(col)-10,sum(x<<i for i,x in enumerate(col[:st.nb])),col))
 def gettab(self,c,m):
    if (c,m)in self.lu:return self.lu[c,m]
    n=self.st.nb;tab=np.zeros(2<<n,np.uint8)
    for ty in np.unique(self.kind):
        d=int(ty)>>n;z=int(ty)% (1<<n);bits=0
        for l in range(1,7):
            t=l-4+int(c==d==0)
            if self.masker.compatible(c,m,d,z,t):bits|=1<<l
        tab[int(ty)]=bits
    self.lu[c,m]=tab;return tab
 def pairs(self,i,active):
    g=self.gg;a=self.U[i];c=int(self.cs[i]);m=int(self.znum[i]);idx=np.flatnonzero(active)
    if not len(idx):return idx,np.empty(0,np.uint8)
    lo=np.asarray(np.maximum(0,self.U[idx]+a-self.st.counts).sum(axis=1),np.int32);hi=np.asarray(np.minimum(self.U[idx],a).sum(axis=1),np.int32)
    base=np.asarray(g.gcoef[idx]@g.V[i]-g.goodcoef[idx]@a,np.int64);den=g.den;ra=int(g.rad[i]);dim=g.codim;sf=g.sf if dim in (2,3,4) else 1
    allows=self.gettab(c,m)[self.kind[idx]];rad=np.asarray(g.rad[idx],np.int64);out=np.zeros(len(idx),np.uint8)
    F=[]
    if dim in(3,4)and ra:
        B=-sf*ra*den
        for p in PRIMES:
            av,au=unit(B,p);tar=g.hs[p]^hil(-B,-1,p);dv,du=unit(-sf,p)
            lu=0 if p==2 else int(pow(au,(p-1)//2,p)!=1)
            if p>2 and not av and not lu and not tar:continue
            v=[p,av,au,tar,dv,du,lu]+[0]*49
            if p>2:
                for u in range(1,p):v[7+u]=int(pow(u,(p-1)//2,p)!=1)
            F.append(v)
    FF=np.asarray(F,np.int32);ptr=lambda x:x.ctypes.data
    assert max(abs(den),abs(ra),abs(sf))<2**63
    lib.edge_masks(len(idx),dim,den,ra,sf,ptr(base),ptr(rad),ptr(lo),ptr(hi),ptr(allows),len(F),ptr(FF),ptr(out))
    return idx,out
 def conditional(self,i,ids,masks,A,b):
    st=self.st;U=self.U;c=int(self.cs[i]);m=int(self.znum[i]);col=np.array(st.column(U[i]),int);a=1-c
    jj=[];ts=[]
    for l in range(1,7):
        j=ids[masks&(1<<l)!=0]
        if len(j):
            jj.append(j);ts.append(l-4+a*(self.cs[j]==0))
    if not jj:return A[:,:0],b-A[:,i]
    sel=np.concatenate(jj);t=np.concatenate(ts).astype(int);tk=[]
    for d,z,p in self.pref:tk.append(int(col@p)-4+int(c==d==0))
    deg=self.ds;e=sum((col[k]if c else 1-col[k])*(col[l]if c else 1-col[l])for k,l in st.edges)
    xo=col.copy()
    for k,l in st.edges:xo[k]-=col[l];xo[l]-=col[k]
    xx=xo+3+a*deg
    for d,z,p,y in zip([v[0]for v in self.pref],[v[1]for v in self.pref],st.prefix,tk):xx-=y*np.asarray(p)
    h=np.array([xx[cl].sum()for cl in st.rows],int)
    sumA=-1+2*a+int(col@deg)-sum(q for (d,z,p),q in zip(self.pref,tk)if d==0)
    budget=(3,2)[c]-e-sum(v*(v-1)//2 for v in tk)
    Q=np.vstack([A[:,sel],t*(self.cs[sel]==0),t*(t-1)//2,t*U[sel].T])
    bb=np.r_[b-A[:,i],sumA,budget,h]
    return Q,bb

