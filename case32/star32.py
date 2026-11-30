"""Screen a star defect via Verheiden completion + exact Hadamard column sign patterns."""
import os,itertools
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
from scipy.optimize import linprog
from exact27_closure import partitions

def spectra(part):
    E=sum(part);W=64-sum(x*x for x in part)
    for h in range(-8,9):
        for v in itertools.combinations_with_replacement(range(-8,9),6):
            if sum(v)+5*h==24+3*E and h*h+sum(x*x for x in v)==W:yield h,v

def lp(part,spec):
    h,v=spec
    # We may orient the seven non-code H rows so each H-row sum is positive.
    basis=[(3,-x) for x in part]+[(5,h)]+[(1,x) for x in v]
    classes=sorted(set(basis)); mult=[basis.count(a) for a in classes]
    large=25-len(part);p=np.array([e[0] for e in classes]);q=np.array([e[1] for e in classes])
    U=np.array(list(itertools.product(*[range(-k,k+1,2) for k in mult])),np.int64)
    # Each entry of the outsider is ±1, and (p·H_col) is 16 on every column.
    rem=16-U@p
    valid=(np.abs(U@q)==8)&(rem%3==0)&((rem//3-large)%2==0)&(np.abs(rem//3)<=large)
    U=U[valid]
    if not len(U):return False,0,None
    A=[[1]*len(U)];b=[32]
    for i in range(len(classes)):
        A.append(U[:,i]);b.append(mult[i]*2*p[i])
        for j in range(i+1):
            A.append(U[:,i]*U[:,j]);b.append(32*mult[i] if i==j else 0)
    r=linprog(np.zeros(len(U)),A_eq=np.array(A),b_eq=b,bounds=(0,None))
    return r.success,len(U),r

if __name__=='__main__':
    for e in range(1,6):
        for part in partitions(e,e):
            candidates=list(spectra(part));passing=[]
            for v in candidates:
                success,n,_=lp(part,v)
                if success:passing.append((v,n))
            print(part,len(candidates),len(passing),passing[:2],flush=True)
