"""Odd-prime divisibility of Gram factorizations, using projective kernel lines and moment-cone checks."""
from geometry32 import *
from arith32 import gram
from localrank import fspace
from flint import nmod_mat
from fastlocal import Cuts
import itertools
def schemes(st,geo,ceiling=1500):
    if geo.rank!=27:return
    K=gram(st);N=32-st.p;k=geo.codim
    for prime,power in fmpz(geo.d).factor():
        p=int(prime)
        if p==2 or p>1000000 or power<k:continue
        F=nmod_mat(K.tolist(),p);S,r=F.nullspace()
        if r<k or not r or (p**r-1)//(p-1)>ceiling:continue
        w=(k+r)//2
        if (k+r)%2==0 and r<=w:
            _,w=fspace(K,N,p)
        u=r-w
        if u<=0:continue
        R=np.array([[int(S[j,i])for j in range(27)]for i in range(r)],np.int64)
        # z^T K z divisible by p² for a relation among the remaining actual columns.
        C=((R@K)@R.T//p)%p;vv=[];zz=[]
        for i in range(r):
            for tail in itertools.product(range(p),repeat=r-i-1):
                v=np.array([0]*i+[1,*tail],np.int64)
                if int(v@C@v)%p:continue
                z=(v@R)%p;gr=[int(z[1+cl[0]]) for cl in st.rows]
                assert all(all(z[j+1]==g for j in cl)for cl,g in zip(st.rows,gr))
                vv.append(v);zz.append([int(z[0]),*gr])
        yield p,r,u,vv,zz
def rank_p(v,r,p):
    return nmod_mat([list(map(int,y))for y in v],p).rank() if len(v)else 0
def filter_columns(st,geo,U,A,b,expensive=False):
    keep=np.ones(len(U),bool);stats=[];cut=Cuts(A,b);O=np.column_stack((np.ones(len(U),int),U))
    for p,r,u,vv,zz in schemes(st,geo):
        bef=int(keep.sum())
        if not len(vv):return keep&False,stats+[(p,r,u,0,0,bef)]
        V=np.array(vv,int);Z=np.array(zz,int);cond=(Z@O.T)%p==0
        ls=[]
        for i,m in enumerate(cond):
            mr=m&keep
            if not mr.any():continue
            # Only exact certificates remove a relation. Unresolved LPs preserve it.
            q=cut.prepare(mr,b)
            if q is not False and q is not None:continue
            if expensive and len(cond)<=32 and (q:=cut.local(mr,b))is not None:continue
            ls.append(i)
        if len(ls)<u or rank_p(V[ls],r,p)<u:return keep&False,stats+[(p,r,u,len(vv),len(ls),bef)]
        cm=cond[ls];keep&=cm.any(axis=0)
        if u>1:
            pat,ix=np.unique(cm[:,keep].T,axis=0,return_inverse=True)
            suff=np.array([rank_p(V[np.asarray(ls)[m]],r,p)>=u for m in pat],bool)
            keep[np.flatnonzero(keep)]=suff[ix]
        stats.append((p,r,u,len(vv),len(ls),bef-int(keep.sum())))
        if not keep.any():return keep,stats
    return keep,stats
if __name__=='__main__':
 from deepmask import *
 from native_patterns import patterns
 import ast
 for line in Path(sys.argv[1]).read_text().splitlines():
    if 'FRONTIER 'not in line:continue
    j=int(line.split('FRONTIER ')[1].split()[0]);pref=ast.literal_eval(line[line.index('(('):line.index('))')+2]);g=list(all_graphs(5))[j]
    for i in range(len(pref)+1):
        st=Lift(g,pref[:i]);U=patterns(st);ge=Geometry(st,U);U=U[ge.screen()]
        if not len(U):continue
        ge=Geometry(st,U);A,b,_=st.system(U);t=time.monotonic();v,stats=filter_columns(st,ge,U,A,b,True)
        print(j,i,len(U),v.sum(),stats,round(time.monotonic()-t,2),flush=True)

