"""Force the existence of a small family of columns via two integer moments."""
from adaptive import split as base
import numpy as np,itertools
def split(st,U):
    P,rule=base(st,U)
    if len(P)<=1:return P,rule
    q=len(st.rows);L=32-st.p;W=st.B[1:,1:];sums=st.B[0,1:];n=st.nb
    active=np.ones(len(U),dtype=bool)
    coeffs=[]
    for special in itertools.product((-1,0,1),repeat=n):
        if not any(special) or next(x for x in special if x)<0:continue
        for mult in (-2,-1,0,1,2):
            v=np.full(q,mult,dtype=np.int64);v[:n]+=special;coeffs.append(v)
    for a in coeffs:
        s=int(a@sums);v=int(a@W@a);m=s//L;ex=v-(2*m+1)*s+m*(m+1)*L
        w=U@a;in2=(w==m)|(w==m+1)
        if ex==0:active&=in2
        elif ex<0:return U[:0],('negative',list(a),ex)
    for a in coeffs:
        s=int(a@sums);v=int(a@W@a);m=s//L;ex=v-(2*m+1)*s+m*(m+1)*L
        w=U@a;test=[]
        if ex==0:
            if s-m*L:test.append(w==m+1)
            if s-m*L<L:test.append(w==m)
        else:test.append((w!=m)&(w!=m+1))
        for val in (m-1,m,m+1,m+2):
            if v-2*val*s+val*val*L<L:test.append(w==val)
        for testset in test:
            ix=np.flatnonzero(active&testset)
            if len(ix)<len(P):P=U[ix];rule=('signed',list(a))
            if not len(P):return P,rule
    return P,rule
