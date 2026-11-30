"""Compressed necessary local moments for the four cells of an anchored row."""
from fourcell import *
from scipy.optimize import linprog
import sys,time
class Filter:
 def __init__(self,g,i):
    self.g=g;self.i=i;self.G=G=codegram(g);deg=np.array([sum(v in e for e in g)for v in range(26)]);self.h=h=5+deg
    bad=list(range(nbad(g)))
    if i not in bad:bad.append(i)
    self.bad=bad;self.good=[j for j in range(26)if j not in bad];self.r=r=len(self.good);self.ib=bad.index(i)
    M=np.empty((27,27),dtype=int);M[0,0]=32;M[0,1:]=M[1:,0]=13;M[1:,1:]=G
    T=np.zeros((len(bad)+2,27),dtype=int);T[0,0]=1
    for j,z in enumerate(bad):T[1+j,z+1]=1
    T[-1,1+np.array(self.good)]=1
    B=T@M@T.T;self.B=B;self.inv=np.linalg.inv(B)
    vs=[];cc=[]
    for c in (10,11):
        for bits in itertools.product((0,1),repeat=len(bad)):
            k=c-sum(bits)
            if 0<=k<=r:
                v=[1,*bits,k];rad=1-np.asarray(v)@self.inv@v-(k-k*k/r)/8
                if rad>=-1e-8:vs.append(v);cc.append((c,bits[self.ib],max(0,rad)))
    self.V=np.array(vs);self.cc=np.array(cc);self.k=self.V[:,-1]
 def test(self,aj,full=False):
    G=self.G;r=self.r;h=self.h;i=self.i
    a=np.asarray(aj,dtype=int);aa=a[self.good];s=aa.sum();ss=aa@aa;ad=h[i]
    rhs=np.array([ad,*a[self.bad],s]);proj=self.inv@rhs
    eps=max(0,ad-rhs@proj-(ss-s*s/r)/8)
    cent=self.V@proj
    # u = A times x_i. Given its projection, integral z is within an interval.
    z0=8*(self.cc[:,1]*(self.cc[:,0]==10)-cent)+self.k*s/r
    gap=8*np.sqrt(eps*self.cc[:,2])+1e-7
    lsort=np.r_[0,np.cumsum(np.sort(aa))];usort=np.r_[0,np.cumsum(np.sort(aa)[::-1])]
    lo=np.maximum(np.ceil(z0-gap).astype(int),lsort[self.k]);up=np.minimum(np.floor(z0+gap).astype(int),usort[self.k])
    ids=np.repeat(np.arange(len(lo)),np.maximum(0,up-lo+1))
    if not len(ids):return False,0
    z=np.concatenate([np.arange(lo[h],up[h]+1) for h in np.flatnonzero(lo<=up)]);V=self.V[ids];cc=self.cc[ids];cover=V[:,1:-1]
    # Sum, point moments, and the exact first moments in each of the four cells.
    a0=self.h[i];vparts=[a0,14-a0,13-a0,5+a0]
    rowparts=[a,h-a,G[i]-a,13-h-G[i]+a]
    eq=[];b=[]
    for (c,x),num,part in zip([(10,1),(10,0),(11,1),(11,0)],vparts,rowparts):
        mask=(cc[:,0]==c)&(cc[:,1]==x)
        eq.append(mask);b.append(num)
        for j,t in enumerate(self.bad):
            if t==i:continue
            eq.append(mask*cover[:,j]);b.append(part[t])
        eq.append(mask*z);b.append(aa@part[self.good])
    for j,t in enumerate(self.bad):
        for k,u in enumerate(self.bad[:j]):
            eq.append(cover[:,j]*cover[:,k]);b.append(G[t,u])
        eq.append(cover[:,j]*z);b.append(G[t,self.good]@aa)
    eq.append(z*z);b.append(8*ss+5*s*s)
    eq.append(z*V[:,-1]);b.append(s*(8+5*r))
    eq=np.array(eq,int);b=np.array(b,int)
    # z*k and row-size conditional first moments imply the regular sum cross-moments.
    if full:return eq,b
    res=linprog(np.zeros(len(ids)),A_eq=eq,b_eq=b,bounds=(0,None),method='highs')
    return res.success,len(ids)
def run(ix,stop=0):
 g=list(all_graphs(5))[ix];i,ps=rootlist(g);m=Filter(g,i);nu=0
 from collections import Counter
 by=Counter()
 for l,a in enumerate(ps[:stop or None]):
    ok,n=m.test(a);nu+=ok;by[n//100,ok]+=1
 print(ix,i,len(ps),min(len(ps),stop or len(ps)),nu,dict(by),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

