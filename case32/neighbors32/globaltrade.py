"""Joint symmetric pair and neighborhood moment feasibility for a fixed five-edge defect graph."""
import sys,itertools,collections,time,json,math
from pathlib import Path
from tradecert import run
from pair_lp import autos
from spectrum32 import supports
from cp32 import np,all_graphs,codegram
from scipy.sparse import coo_matrix,csr_matrix
import highspy
from functools import lru_cache
class Joint:
 def __init__(self,j):
    a,stats=run(j,'use');self.arc=a;g=a.g;n=a.n;self.d={};self.bt=[];self.R=[];self.C=[];self.V=[];self.vars={};self.bounds=[]
    def row(key,b=0):
        if key not in self.d:self.d[key]=len(self.bt);self.bt.append(int(b))
        return self.d[key]
    def var(key,hi=992):
        if key not in self.vars:self.vars[key]=len(self.bounds);self.bounds.append(hi)
        return self.vars[key]
    def add(i,j,v):
        if v:self.R.append(i);self.C.append(j);self.V.append(int(v))
    grp=autos(g,n);rep=a.rep;fix=grp.argmin(axis=0);stabs={m:grp[grp[:,m]==m].min(axis=0)for m in set(map(int,rep))}
    @lru_cache(None)
    def rel(m,z):return int(stabs[int(rep[m])][grp[fix[m],z]])
    # Exact total and exceptional row incidences. Variables are expectations per labelled mask.
    deg=[sum(i in e for e in g)for i in range(26)];G=codegram(g);N={}
    bins={m:np.flatnonzero(rep==m).tolist()for m in stabs}
    for (c,m),pool in a.types.items():
        for si,sp in enumerate(pool):
            lab=(c,m,si);w=var(('v',lab),32);N[lab]=w
            L=bins[m];add(row(('size',c),(14,18)[c]),w,len(L))
            for i in range(n):
                add(row(('row',c,i),8-deg[i]if c else 5+deg[i]),w,sum(z>>i&1 for z in L))
                for k in range(i):add(row(('pair',i,k),G[i,k]),w,sum((z>>i&1)*(z>>k&1)for z in L))
    M=np.block([[G,np.full((26,1),13),np.array([5+i for i in deg])[:,None]],[np.full((1,26),13),np.array([[32,14]])],[np.array([5+i for i in deg])[None,:],np.array([[14,14]])]])
    M[26,:]*=-4;T=M-7*np.eye(28,dtype=np.int64);r3=row(('tr',3),np.trace(np.linalg.matrix_power(T,3))+4*(-7)**3);r4=row(('tr',4),np.trace(np.linalg.matrix_power(T,4))+4*(-7)**4)
    needed={}
    for (c,m),pool in a.types.items():
        E=a.U[c,m];raw=a.raw[c,m];M,b,kinds=a.mat[c,m];orb=len(bins[m])
        groups=collections.defaultdict(list)
        for it,((q,t,dot),z) in enumerate(zip(E,raw)):
            if q in a.types:groups[(q,rel(m,z),t,dot)].append(it)
        for si,sp in enumerate(pool):
            src=(c,m,si);rv=N[src];rhs=list(b)+[sp[d].count(t)for d,t in kinds]
            eq=[row(('local',src,k))for k in range(len(rhs))]
            for r,bb in zip(eq,rhs):add(r,rv,-bb)
            oriented=m if c else (1<<n)-1-m;dg=7+(5 if c else 8)-2*a.eof[oriented];add(r4,rv,orb*dg*dg)
            for (q,z,t,dot),idx in groups.items():
                ds=[j for j,v in enumerate(a.types[q])if supports(c,sp,q[0],v,t,dot)]
                if not ds:continue
                tag=(src,q,z,t);vx=var(('direct',tag));le=row(('transport',tag));add(le,vx,1)
                co=M[:,idx].sum(axis=1)
                for k in np.flatnonzero(co):add(eq[k],vx,co[k])
                add(r3,vx,orb*len(idx)*t*dot);add(r4,vx,orb*len(idx)*dot*dot)
                for sj in ds:
                    qsrc=(*q,sj);one=(src,qsrc,z);two=(qsrc,src,rel(z,m))
                    name=('edge',min(one,two),t);add(le,var(name),-1)
    self.A=coo_matrix((self.V,(self.R,self.C)),shape=(len(self.bt),len(self.bounds)),dtype=np.int64).tocsr();self.A.sum_duplicates();self.A.eliminate_zeros()
    self.b=np.array(self.bt,np.int64);self.hi=np.array(self.bounds,np.int64)
    self.N=N;self.orb={t:len(bins[t[1]])for t in N};self.des=list(N)
 def solve(self,seconds=90):
    A=self.A;b=self.b;hi=self.hi;H=highspy.Highs();H.setOptionValue('output_flag',False);H.setOptionValue('threads',1);H.setOptionValue('time_limit',seconds)
    H.addVars(len(hi),np.zeros(len(hi)),hi.astype(float));H.addRows(len(b),b.astype(float),b.astype(float),A.nnz,A.indptr,A.indices,A.data.astype(float))
    H.run();status=H.getModelStatus();cert=None
    if status==highspy.HighsModelStatus.kInfeasible:
        ok,yes,ray=H.getDualRay()
        if yes:
            for sign in (1,-1):
                for scale in (1000,100000,10**7,10**9,10**11):
                    w=np.rint(ray*sign*scale/max(np.abs(ray).max(),1.e-30)).astype(np.int64)
                    z=np.asarray(w@A).ravel();score=sum(int(x)*int(y)for x,y in zip(w,b))+sum(max(0,-int(x))*int(y)for x,y in zip(z,hi))
                    if score<0:
                        cert=['box',[[int(k),int(w[k])]for k in np.flatnonzero(w)],score];break
                if cert:break
    return H.modelStatusToString(status),cert
def runone(j):
 t=time.monotonic();q=Joint(j);print('model',j,q.A.shape,q.A.nnz,round(time.monotonic()-t,2),flush=True)
 st,co=q.solve();print('joint',j,st,'exact',co[-1]if co else None,'sec',round(time.monotonic()-t,2),flush=True)
 if co:Path(f'joint-cert-{j}.json').write_text(json.dumps(co,separators=(',',':')))
if __name__=='__main__':
 for j in map(int,sys.argv[1:]):runone(j)

