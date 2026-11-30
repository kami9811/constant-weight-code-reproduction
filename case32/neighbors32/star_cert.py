"""Exact Farkas certificates for every row-sum spectrum in the star branch."""
from itertools import product
from pathlib import Path
import os, sys, json, math
from fractions import Fraction
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
import numpy as np
from scipy.optimize import linprog
from star32 import spectra, partitions

def system(part,spec):
    h,v=spec
    basis=[(3,-x) for x in part]+[(5,h)]+[(1,x) for x in v]
    classes=sorted(set(basis)); mult=[basis.count(a)for a in classes]
    p=np.asarray([x for x,y in classes]);q=np.asarray([y for x,y in classes]);large=25-len(part)
    U=np.asarray(list(product(*[range(-k,k+1,2) for k in mult])),dtype=np.int64)
    rem=16-U@p
    U=U[(np.abs(U@q)==8)&(rem%3==0)&((rem//3-large)%2==0)&(np.abs(rem//3)<=large)]
    A=[[1]*len(U)]; b=[32]
    for i in range(len(classes)):
        A.append(U[:,i]);b.append(mult[i]*2*p[i])
        for j in range(i+1):
            A.append(U[:,i]*U[:,j]);b.append(32*mult[i] if i==j else 0)
    return np.asarray(A,dtype=np.int64),np.asarray(b,dtype=np.int64)

def certify(A,b):
    if not A.shape[1]:return []
    M=np.vstack([-A.T,b]);rhs=np.zeros(M.shape[0]);rhs[-1]=-1
    ans=linprog(np.ones(M.shape[1])*0,A_ub=M,b_ub=rhs,bounds=(None,None),method='highs');assert ans.success
    # Repair a short rounded dual using the category partition of unity.
    for num in range(1,min(4,len(A)+1)):
        if not np.all(A[:num].sum(axis=0)==1):continue
        scale=10**6;candidate=[round(float(x)*scale) for x in ans.x]
        bound=max((abs(x) for x in candidate),default=0)*int(np.abs(A).sum(axis=0).max())
        if bound>=2**60:continue
        w=np.asarray(candidate,dtype=np.int64)
        w[:num]+=max(0,-int((A.T@w).min()))
        if sum(int(x)*int(y) for x,y in zip(w,b))<0:
            result=[[i,int(x)] for i,x in enumerate(w) if x];check(A,b,result)
            return result
    for den in (30,1000,1000000,100000000,1000000000):
        w=[Fraction(float(y)).limit_denominator(den) for y in ans.x];d=math.lcm(*[x.denominator for x in w]);w=[int(x*d)for x in w]
        if all(val>=0 for val in A.T.astype(object)@w) and sum(x*int(y) for x,y in zip(w,b))<0:
            g=math.gcd(*w);return [[i,x//g] for i,x in enumerate(w) if x]
    # Raising a combination of category rows increases every column by the same amount.
    for num in range(1,min(4,len(A)+1)):
        if not np.all(A[:num].sum(axis=0)==1):continue
        for scale in (10**7,10**11,10**15):
            w=[round(float(x)*scale) for x in ans.x]; m=min(A.T.astype(object)@w)
            for i in range(num):w[i]+=max(0,-m)
            if sum(x*int(y) for x,y in zip(w,b))<0:
                assert min(A.T.astype(object)@w)>=0
                g=math.gcd(*w);return [[i,x//g] for i,x in enumerate(w) if x]
    raise ValueError('rounding')

def check(A,b,w):
    if not w:assert A.shape[1]==0;return
    vec=[0]*len(b)
    for i,x in w:vec[i]=x
    assert all(val>=0 for val in A.T.astype(object)@vec) and sum(x*int(y) for x,y in zip(vec,b))<0

def run(target,verify):
    rows=[json.loads(a)for a in target.open()] if verify else []
    counter=0
    for e in range(1,6):
        for part in partitions(e,e):
            for spec in spectra(part):
                A,b=system(part,spec)
                if verify:
                    p,h,v,w=rows[counter];assert (tuple(p),(h,tuple(v)))==(part,spec)
                else:
                    w=certify(A,b);rows.append([part,*spec,w]);
                check(A,b,w); counter+=1
        print(e,counter,flush=True)
    assert counter==len(rows)
    if not verify:target.write_text(''.join(json.dumps(r,separators=(',',':'))+'\n' for r in rows))
if __name__=='__main__':run(Path(__file__).resolve().with_name('star.jsonl'),len(sys.argv)>1)
