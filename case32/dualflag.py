"""Necessary triangle counts from the dual near-regular graph of a balanced 26-code."""
import sys,itertools,math,functools,collections
import numpy as np
from cp32 import all_graphs,nbad
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
Csz=(14,18);beta=(3,2)
def ec(t):return t*(t-1)//2
def vals(c,d):return (-2,-1,0,1,2,3)if c==d==0 else (-1,0,1,2)
def sg(c,d):return 1 if c==d else -1
def base(c,d):return 8 if c==d==0 else 5 if c==d else -1
def perms(c,d,t):return (min(c,d),max(c,d),t)
class LP:
 def __init__(self):self.names=[];self.rows={};self.R=[];self.C=[];self.V=[];self.b={};self.last=-1
 def var(self,name):
    self.last+=1;self.names.append(name);return self.last
 def set(self,key,val):
    if key not in self.rows:self.rows[key]=len(self.rows)
    self.b[key]=val
 def add(self,k,v):
    if not v:return
    if k not in self.rows:self.rows[k]=len(self.rows)
    self.R.append(self.rows[k]);self.C.append(self.last);self.V.append(v)
 def mat(self):
    return coo_matrix((self.V,(self.R,self.C)),shape=(len(self.rows),self.last+1)).tocsr(),np.array([self.b.get(k,0)for k in self.rows])
@functools.lru_cache(None)
def spectra(c,z,e):
 u=beta[c]-e
 if u<0:return []
 sums=(11-z if c==0 else z-1, (9 if c==0 else 8)-(11-z if c==0 else z-1))
 pool=[(d,t)for d in range(2)for t in vals(c,d)if t not in(0,1)]
 def exc(start,left,a):
    if left==0:yield a;return
    for j in range(start,len(pool)):
        d,t=pool[j]
        if ec(t)<=left:yield from exc(j,left-ec(t),a+[pool[j]])
 out=[]
 for X in exc(0,u,[]):
    V=collections.Counter(X)
    for d in range(2):
        V[d,1]=sums[d]-sum(t*v for (b,t),v in V.items()if b==d and t!=1)
        V[d,0]=Csz[d]-(c==d)-sum(v for (b,t),v in V.items()if b==d and t!=0)
    if min(V.values())>=0:out.append({k:v for k,v in V.items()if v})
 return out
def setup(g):
 n=nbad(g);deg=np.array([sum(v in p for p in g)for v in range(26)]);dx=np.array(deg[:n],int)
 Q=LP();quads=[];masks=[];stype=set();vfeatures={}
 # Exact row Gram identities for the exceptional-point cells.
 for c,size in enumerate(Csz):
    Q.set(('vtotal',c),size)
    for m in range(1<<n):
        bits=np.array([m>>i&1 for i in range(n)])
        z=int(bits@dx);e=sum(bits[i]*bits[j]for i,j in g)
        if not spectra(c,z,e):continue
        xx=1-bits if c==0 else bits
        if not 0<=10+c-sum(xx)<=26-n:continue
        Q.var(('mask',c,m));Q.add(('vtotal',c),1);Q.add(('type',c,z,e),-1);stype.add((c,z,e))
        for i in range(n):
            Q.add(('single',c,i),xx[i]);Q.set(('single',c,i),5+deg[i] if c==0 else 8-deg[i])
            for j in range(i):
                Q.add(('pair',i,j),xx[i]*xx[j]);Q.set(('pair',i,j),5-g.count((j,i)))
 # Spectrum variables, and the star of two colored labelled edges.
 for c,z,e in sorted(stype):
    for Ve in spectra(c,z,e):
        Q.var(('spec',c,z,e,tuple(Ve.items())));Q.add(('type',c,z,e),1)
        for k,(p,n1)in enumerate(Ve.items()):
            d,t=p;Q.add(('edges',c,d,t),n1)
            for r,n2 in list(Ve.items())[k:]:
                w=n1*n2 if r!=p else n1*(n1-1)//2
                Q.add(('star',c,*sorted([p,r])),w)
        Q.add(('tr4',),(7+base(c,c)-2*e)**2)
        Q.add(('Fsum',c,c),2*e)
 # unordered edge variables labelled with F=oriented defect cross-sum.
 for c in range(2):
  for d in range(c,2):
   sa=9-deg if c==0 else 8-deg;sb=9-deg if d==0 else 8-deg
   Q.set(('Fsum',c,d),sum(sa[i]*sb[j]+sa[j]*sb[i]for i,j in g))
   for t in vals(c,d):
    for f in range(11):
        val=base(c,d)-6*sg(c,d)*t-f
        # Guaranteed bound by the two remaining abnormality budgets.
        def lmin(u1,u2):
            # Safe minimum: at most u negatives, positive values <=1+u.
            return -(u1*(1+u2)+u2*(1+u1))
        # Work on original T where off-diagonal cross type changes sign.
        if sg(c,d)*val<lmin(beta[c]-ec(t),beta[d]-ec(t)):continue
        Q.var(('e',c,d,t,f));Q.add(('edges',c,d,t),-2 if c==d else -1)
        if c!=d:Q.add(('edges',d,c,t),-1)
        Q.add(('Fsum',c,d),f*(2 if c==d else 1))
        Q.add(('pair2',c,d,t),-val);Q.add(('tr4',),2*val*val)
 # Triangle of 3 vertices and all 3 edge values. Count up to isomorphism.
 seen=set()
 for cs in itertools.combinations_with_replacement(range(2),3):
  ij=((0,1),(0,2),(1,2))
  for ts in itertools.product(*(vals(cs[i],cs[j])for i,j in ij)):
    T=[[0]*3 for _ in range(3)]
    for (i,j),t in zip(ij,ts):T[i][j]=T[j][i]=t
    if any(sum(ec(v)for v in T[i])>beta[cs[i]]for i in range(3)):continue
    key=min(tuple(cs[p[i]]for i in range(3))+tuple(T[p[i]][p[j]]for i,j in ij)for p in itertools.permutations(range(3)))
    if key in seen:continue
    seen.add(key);Q.var(('tri',*key))
    for i in range(3):
        j=(i+1)%3;k=(i+2)%3;c,d,b=cs[i],cs[j],cs[k]
        Q.add(('star',c,*sorted([(d,T[i][j]),(b,T[i][k])])),-1)
        Q.add(('pair2',*perms(d,b,T[j][k])),sg(c,d)*sg(c,b)*T[i][j]*T[i][k])
    Q.add(('tr3',),6*math.prod(ts))
 G=np.eye(26,dtype=np.int64)*8+5
 for i,j in g:G[i,j]-=1;G[j,i]-=1
 h=5+deg;M=np.block([[G,np.full((26,1),13),h[:,None]],[np.full((1,26),13),np.array([[32,14]])],[h[None,:],np.array([[14,14]])]]);M[26,:]*=-4
 T=M-7*np.eye(28,dtype=np.int64)
 for k in (3,4):Q.set((f'tr{k}',),int(np.trace(np.linalg.matrix_power(T,k)))+4*(-7)**k)
 return Q
if __name__=='__main__':
 for j in map(int,sys.argv[1:]):
    g=list(all_graphs(5))[j];Q=setup(g);A,b=Q.mat()
    res=linprog(np.zeros(A.shape[1]),A_eq=A,b_eq=b,bounds=(0,None),method='highs')
    print(j,A.shape,A.nnz,res.status,res.message,flush=True)

