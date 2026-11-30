"""Short characteristic vectors supply exact integral-realization obstructions and forced binary words."""
from geometry32 import *
from arith32 import gram
from pathlib import Path
import ctypes as ct,itertools
lib=ct.CDLL(str(Path(__file__).with_name('latticecuts.dylib')))
ptr=ct.c_void_p;lib.parity_vectors.argtypes=[ct.c_int,ptr,ptr,ct.c_int,ct.c_int,ct.c_int,ptr];lib.parity_vectors.restype=ct.c_int
def vectors(K,total,extra):
    J=pivots_if_psd(K.tolist())
    if not J or J[0]!=0:return []
    A=fmpz_mat(K[np.ix_(J,J)].tolist());M,T=A.lll(transform=True,rep='gram');nn=len(J)
    Tn=np.array(T.tolist(),np.int64);TT,D=T.inv().numer_denom();assert int(D)==1
    pp=np.array([int(TT[0,j])%2 for j in range(nn)],np.int32)
    R=np.ascontiguousarray(np.linalg.cholesky(np.array(M.tolist(),float)).T);Z=np.empty((6000,nn),np.int32)
    k=lib.parity_vectors(nn,R.ctypes.data,pp.ctypes.data,total+extra,len(Z),120000,Z.ctypes.data)
    if not k:return []
    out=np.zeros((k,27),np.int64);out[:,J]=Z[:k]@Tn
    assert np.all(out[:,0]%2==1) and np.all(out[:,1:]%2==0)
    out=out[np.flatnonzero(np.argmax(out!=0,axis=1)==0)] # first coefficient odd and nonzero
    out=out[out[:,0]>0]
    val=np.einsum('ij,ij->i',out@K,out)
    return [(v,int(s)) for v,s in zip(out,val)if s<=total+extra]
def neg(st,w,norm):
    K=gram(st);N=32-st.p
    if norm<N:return 'odd norm'
    if norm!=N:return None
    # The forced binary vector on remaining positions is (1-w M)/2 or its complement.
    P=np.array(st.prefix,int).reshape(-1,26)
    for sign in(-1,1):
        kv=K@(sign*w)
        rr=K[:,0]-kv;assert not (rr%2).any();rr//=2;need=13-int(rr[0])
        if not 0<=need<=st.p:continue
        for S in itertools.combinations(range(st.p),need):
            meet=rr[1:]+(P[list(S)].sum(axis=0)if S else 0)
            if (meet<=5).all():return ['27th',sign,list(S)]
    return None
def cut(st,U,extra=16):
    K=gram(st);N=32-st.p;vv=vectors(K,N,extra);canon={};nn=0
    for z,v in vv:
        h=neg(st,z,v)
        if h is not None:return np.zeros(len(U),bool),[v,z.tolist(),h],len(vv),0
        key=(int(z[0]),tuple(tuple(sorted(z[1+np.array(g)].tolist()))for g in st.rows))
        if key not in canon:canon[key]=v
    valid=np.ones(len(U),bool)
    for (k,cs),norm in canon.items():
        lim=math.isqrt(norm-N+1);lo=np.full(len(U),k,dtype=np.int64);hi=lo.copy()
        for j,a in enumerate(cs):
            if not min(a) and not max(a):continue
            s=np.array([0,*itertools.accumulate(a)],int);lo+=s[U[:,j]];hi+=s[-1]-s[len(a)-U[:,j]]
        mask=(lo>=-lim)&(hi<=lim);nn+=int((valid&~mask).sum());valid&=mask
    return valid,None,len(vv),nn
if __name__=='__main__':
 from deepmask import *
 import ast
 for line in Path(sys.argv[1]).read_text().splitlines():
    if 'FRONTIER 'not in line:continue
    j=int(line.split('FRONTIER ')[1].split()[0]);pref=ast.literal_eval(line[line.index('(('):line.index('))')+2]);g=list(all_graphs(5))[j]
    for i in range(len(pref)+1):
        st=Lift(g,pref[:i]);U=st.patterns();gg=Geometry(st,U);U=U[gg.screen()]
        for ex in (0,16):
            t=time.monotonic();v,h,n,k=cut(st,U,ex);print(j,i,ex,len(U),v.sum(),n,k,h,round(time.monotonic()-t,3),flush=True)

