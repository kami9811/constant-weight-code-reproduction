"""Fast exact rejection of nonnegative moment cones, with verified HiGHS rays."""
from robust import *
from scipy.sparse import csr_matrix
import highspy
class Cuts:
 def __init__(self,A,b):
    self.A=A;self.b=b;self.pool=[];self.ncat=next(k for k in range(1,min(5,len(A)+1))if np.all(A[:k].sum(axis=0)==1))if A.shape[1]else 0
 def pack(self,w,mask,b):
    w=np.asarray(w);bound=int(max(map(abs,map(int,w)),default=0))*int(np.abs(self.A).sum(axis=0).max(initial=0))
    Q=np.asarray(w,dtype=np.int64 if bound<2**60 else object)
    dot=Q@self.A;err=max(0,-int(dot[mask].min()))
    Q=Q.copy();Q[:self.ncat]+=err;dot=dot+err
    if sum(int(x)*int(y)for x,y in zip(Q,b))>=0:return None
    d=math.gcd(*map(int,Q));cert=[[int(i),int(Q[i])//d]for i in np.flatnonzero(Q)]
    if len(self.pool)<512:self.pool.append((Q,np.flatnonzero(dot<0),cert))
    return cert
 def prepare(self,mask,b):
    if not mask.any():return 'empty'
    for w,neg,co in reversed(self.pool):
        if w@b<0 and not mask[neg].any():return co
    V=self.A[:,mask]
    # A signed row and one multiplier on each known column size suffice for many leaves.
    lo=np.zeros(len(b),int);hi=lo.copy();mm=[]
    for a in range(self.ncat):
        sel=V[a]>0
        if not sel.any():
            if b[a]>0:
                w=np.zeros(len(b),int);w[a]=-1;return self.pack(w,mask,b)
            mm.append((lo*0,lo*0));continue
        ma=V[:,sel].min(axis=1);mx=V[:,sel].max(axis=1);mm.append((ma,mx));lo+=b[a]*ma;hi+=b[a]*mx
    zs=np.flatnonzero((b<lo)|(b>hi))
    if len(zs):
        i=zs[0];w=np.zeros(len(b),int);s=1 if b[i]<lo[i] else -1;w[i]=s
        for a,mm0 in enumerate(mm):w[a]-=s*mm0[int(s<0)][i]
        return self.pack(w,mask,b)
    return False
 def local(self,mask,b):
    co=self.prepare(mask,b)
    if co is not False:return co
    U=csr_matrix(self.A[:,mask],dtype=float);m,n=U.shape
    h=highspy.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('time_limit',5.)
    h.addVars(n,np.zeros(n),np.full(n,highspy.kHighsInf));h.addRows(m,b.astype(float),b.astype(float),U.nnz,U.indptr,U.indices,U.data);h.run()
    if h.getModelStatus()==highspy.HighsModelStatus.kInfeasible:
        f,exists,ray=h.getDualRay()
        if exists:
            ray=-ray if ray@b>0 else ray
            for scale in (1,2,6,60,100000,10**8):
                ww=np.rint(scale*ray/max(np.max(np.abs(ray)),1.e-20)).astype(np.int64);co=self.pack(ww,mask,b)
                if co is not None:return co
        return witness(self.A[:,mask],b)
    return None

