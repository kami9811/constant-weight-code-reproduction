"""Multiplicity bounds and finite-field/box certificates for candidate type counts."""
from fastlocal import *
from flint import nmod_mat
def capacities(st,U):
    n=np.asarray(st.counts);s=U.sum(axis=1);cap=np.where(s==10,st.cols[10],st.cols[11]);card=np.ones(len(U),int)
    for j,q in enumerate(n):
        card=np.minimum(32,card*np.array([math.comb(q,int(a))for a in U[:,j]]))
    cap=np.minimum(cap,card)
    for m in range(2,1+int(cap.max(initial=0))):
        ids=np.flatnonzero(cap>=m)
        if not len(ids):break
        all=m*U[ids];t=all//n;v=all%n
        lower=(n*t*(t-1)//2+v*t).sum(axis=1)
        cap[ids[lower>5*math.comb(m,2)]]=m-1
    return cap
def pair_caps(st,U,cap,i,sel,ls):
    if not len(sel):return cap[sel]
    n=st.counts;C=math.lcm(*n);v=U[sel];a=U[i];scale=np.array([C//x for x in n],int)
    s=v.sum(axis=1);sa=int(sum(a));d=sa*C-int((a*a)@scale);vv=(v*v)@scale
    if d:
        den=C*d;num=vv*d+(ls*C-(v*a)@scale)**2
    else:den=C;num=vv
    excess=num-5*den;res=cap[sel].copy();ids=excess>0;res[ids]=np.minimum(res[ids],((s[ids]-5)*den)//excess[ids])
    # The selected column consumes one slot of its own root pattern.
    res[sel==i]=np.minimum(res[sel==i],max(0,int(cap[i])-1))
    return res
def parity(A,b):
    # Each packed bit labels one variable; row operations preserve the parity of its RHS.
    packed=np.packbits(A%2,axis=1,bitorder='little');basis={}
    for i,row in enumerate(packed):
        v=int.from_bytes(row.tobytes(),'little');rhs=int(b[i])&1;w=1<<i
        while v:
            k=v.bit_length()-1
            if k not in basis:basis[k]=(v,rhs,w);break
            z,h,p=basis[k];v^=z;rhs^=h;w^=p
        if not v and rhs:return [i for i in range(len(b))if w>>i&1]
    return None
def validatebox(A,b,upper,cert):
    typ,w=cert
    if typ=='p2':
        assert int(b[w].sum())%2 and np.all(A[w][:,upper>0].sum(axis=0)%2==0);return
    assert typ=='ub';vec=np.zeros(len(b),object)
    for j,t in w:vec[j]=int(t)
    v=vec@A;val=vec@b+sum(max(0,-int(x))*int(n)for x,n in zip(v,upper));assert val<0
def bounded(A,b,upper):
    V=A[:,upper>0];uc=upper[upper>0]
    odd=parity(V,b)
    if odd is not None:return ['p2',odd]
    M=csr_matrix(V,dtype=float);m,n=M.shape
    if not n:return None
    h=highspy.Highs();h.setOptionValue('output_flag',False);h.setOptionValue('threads',1);h.setOptionValue('time_limit',4.)
    h.addVars(n,np.zeros(n),uc.astype(float));h.addRows(m,b.astype(float),b.astype(float),M.nnz,M.indptr,M.indices,M.data);h.run()
    if h.getModelStatus()!=highspy.HighsModelStatus.kInfeasible:return None
    s,yes,ray=h.getDualRay()
    if not yes:return None
    for sign in (-1,1):
        for scale in (1,2,6,60,1000,100000,10**8):
            w=np.rint(ray*sign*scale/max(abs(ray).max(),1.e-20)).astype(np.int64);z=w@V
            val=int(w@b)+int(np.maximum(0,-z)@uc)
            if val<0:
                gd=math.gcd(*map(int,w));co=['ub',[[int(j),int(w[j])//gd]for j in np.flatnonzero(w)]]
                validatebox(A,b,upper,co);return co
    return None

