"""Two-block Johnson harmonic moment test for the balanced column branch."""
import sys, functools, itertools, math
from fractions import Fraction as F
from collections import Counter,defaultdict
import numpy as np
from scipy.optimize import linprog
from cp32 import all_graphs,nbad
from math import comb as C
def choose(n,k):
    return C(n,k) if n>=k>=0 else 0
@functools.lru_cache(None)
def harmonics(n,k,l,a,degree):
    out=[]
    for h in range(degree+1):
        x=F(choose(a,h))
        for r,p in enumerate(out):
            x-=F(choose(k-r,h-r)*choose(l-r,h-r),choose(n-2*r,h-r))*p
        out.append(x)
    return out
def auts(g,n):
    A=np.zeros((n,n),int)
    for i,j in g:A[i,j]+=1;A[j,i]+=1
    rings=list(map(sorted,A.tolist()))
    def visit(p):
        i=len(p)
        if i==n:yield p;return
        for j in range(n):
            if j not in p and rings[j]==rings[i] and all(A[i,k]==A[j,l]for k,l in enumerate(p)):
                yield from visit(p+[j])
    return list(visit([]))
class Model:
 def __init__(self,g,degree):
    n=self.n=nbad(g);r=self.r=26-n;self.degree=degree
    D=Counter(g);self.d=D;deg=Counter(v for b in g for v in b)
    k=[5+deg[i]for i in range(n+1)];l=[13-v for v in k]
    aut=auts(g,n);groups=defaultdict(list)
    pairs=list(itertools.combinations(range(n+1),2))+[(n,n)]
    for i,j in pairs:
        tags=[tuple(sorted((p[i] if i<n else n,p[j]if j<n else n)))for p in aut]
        groups[min(tags)].append((i,j))
    self.types=[];self.cols=[];eq=[];rhs=[]
    for t,ps in groups.items():
        i,j=t;v=5-D[t];vs=list(range(max(0,k[i]+k[j]-14,v-min(l[i],l[j])),min(k[i],k[j],v-max(0,l[i]+l[j]-18))+1))
        mult=len(ps)*(C(r,2)if t==(n,n)else r if j==n else 1)
        inds=list(range(len(self.cols),len(self.cols)+len(vs)))
        self.types.append((ps,mult,inds));self.cols.extend((i,j,a,v-a)for a in vs)
    m=len(self.cols); roweq=np.zeros((n+1,m))
    for ps,mult,inds in self.types:
        row=np.zeros(m);row[inds]=1;eq.append(row);rhs.append(1)
        for i,j in ps:
            u=np.array([self.cols[z][2]for z in inds],float)
            if i==j==n:roweq[n,inds]+=(r-1)*u
            else:
                roweq[i,inds]+=(r if j==n else 1)*u
                roweq[j,inds]+=u
    self.eq=np.vstack(eq+list(roweq));self.b=np.array(rhs+[9*t for t in k])
    self.k=k;self.l=l;self.m=m
    S=[(a,b)for a in range(degree+1)for b in range(degree+1-a)if a+b]
    # Normalize for numerical discovery; rational kernels are defined above.
    self.K={}; self.diag={}; self.S=S
    for h,t in S:
        def val(i,j,a,b):
            return harmonics(14,k[i],k[j],a,degree)[h]*harmonics(18,l[i],l[j],b,degree)[t]
        ds=np.array([float(val(i,i,k[i],l[i])) for i in range(n+1)]);scale=max(ds.max(),1)
        self.diag[h,t]=ds/scale
        self.K[h,t]=np.array([float(val(i,j,a,b))/scale for i,j,a,b in self.cols])
 def reduced(self,key,x):
    M=np.diag(self.diag[key]).copy();n=self.n;r=self.r;ac=0
    for ps,m,ix in self.types:
        y=float(self.K[key][ix]@x[ix])
        for i,j in ps:
            if i==j:ac=y;M[n,n]+=(r-1)*y
            else:M[i,j]=M[j,i]=y*(math.sqrt(r)if j==n else 1)
    return M,self.diag[key][-1]-ac
 def cut(self,key,z):
    n=self.n;r=self.r;coef=np.zeros(self.m)
    for ps,m,ix in self.types:
        if z is None:weight=-1 if ps==[(n,n)] else 0
        else:
            weight=sum((r-1)*z[n]**2 if i==j else 2*z[i]*z[j]*(math.sqrt(r)if j==n else 1) for i,j in ps)
        coef[ix]=self.K[key][ix]*weight
    const=self.diag[key][-1]if z is None else self.diag[key]@(z*z)
    return -coef,float(const)
 def test(self,maxiter=120):
    rows=[];rhs=[];trace=[]
    for it in range(maxiter):
        sol=linprog(np.zeros(self.m),A_eq=self.eq,b_eq=self.b,A_ub=np.array(rows)if rows else None,b_ub=rhs if rows else None,bounds=(0,1),method='highs')
        if not sol.success:return sol.status,it,len(rows),trace[-1:] 
        vio=0
        for key in self.S:
            M,other=self.reduced(key,sol.x);v,V=np.linalg.eigh(M)
            if other< -1e-6:
                a,b=self.cut(key,None);rows.append(a);rhs.append(b);vio+=1
            for c in np.flatnonzero(v< -1e-5):
                a,b=self.cut(key,V[:,c]);rows.append(a);rhs.append(b);vio+=1
        trace.append(vio)
        if not vio:return 0,it,len(rows),[]
    return 4,maxiter,len(rows),trace[-5:]
if __name__=='__main__':
 g=list(all_graphs(5))
 for j in map(int,sys.argv[2:]):
    m=Model(g[j],int(sys.argv[1]));print(j,len(m.cols),m.test(),flush=True)

