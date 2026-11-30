"""Independently recreate every root one-column neighborhood from a full 27-dimensional Gram."""
from pathlib import Path
import math
import os
import sys
from functools import lru_cache
from flint import fmpz_mat
from itertools import product

@lru_cache(None)
def necessary(size, common_bits, deficit):
    # The four subsets of words have identical first two bits within each subset.
    # Spread the remaining ones evenly over the other 30 coordinates.
    total=size*(13-common_bits)
    v,r=divmod(total,30)
    return (30-r)*(v*(v-1)//2)+r*(v*(v+1)//2) <= (5-common_bits)*(size*(size-1)//2)-deficit

def audit(case):
    from quickscreen import Frame
    from exact_adaptive import Exact
    from spectrum32 import profiles
    f=Frame(case)
    n=f.n
    edges=f.g
    D=[[0]*26 for k in range(26)]
    for u,v in edges:D[u][v]+=1;D[v][u]+=1
    K=[[32]+[13]*26]+[[13]+[8*(i==j)+5-D[i][j] for j in range(26)] for i in range(26)]
    Z,den=fmpz_mat(K).inv().numer_denom()
    den=int(den)
    assert den%8 == 0
    meta=[]
    for c in range(2):
        for mask in range(1<<n):
            bits=[(mask>>i)&1 for i in range(n)]
            a=10+c-sum(bits)
            if not 0<=a<=26-n:continue
            meta.append((c,mask,bits,a))
    Y=fmpz_mat([[1]+bits+[1]*a+[0]*(26-n-a) for c,m,bits,a in meta])
    C=Y*Z*Y.transpose()
    diag=[den-int(C[i,i]) for i in range(len(meta))]
    least=f.grp.min(axis=0)
    anchors=pairs=0
    for i,(c,m,bits,a) in enumerate(meta):
        if int(least[m])!=m:continue
        vbits=bits if c else [1-b for b in bits]
        if not profiles(c,sum(vbits[u]+vbits[v] for u,v in edges),sum(vbits[u]*vbits[v] for u,v in edges)):continue
        first=bits+[1]*a+[0]*(26-n-a)
        st=Exact(edges,[first])
        arr=st.leverage(st.patterns())
        observed=set()
        for row in arr.tolist():
            q=sum(t<<k for k,t in enumerate(row[:n]))
            r=sum(row[k] for k in range(n,len(row)) if st.types[k][0])
            observed.add((sum(row)-10,q,r))
        expected=set()
        for j,(d,z,zbits,b) in enumerate(meta):
            if diag[i]<0 or diag[j]<0:continue
            pop=(m&z).bit_count()
            profile=[2*x+y for x,y in zip(bits,zbits)]
            dcell=[0]*4
            for u,v in edges:
                if profile[u]==profile[v]:dcell[profile[u]]+=1
            for h in range(max(0,a+b-(26-n)),min(a,b)+1):
                ell=pop+h
                inner=int(C[i,j])+(h-min(a,b))*(den//8)
                if diag[i]*diag[j]<inner*inner:continue
                cells=(26-20-c-d+ell,10+d-ell,10+c-ell,ell)
                if all(necessary(s,k.bit_count(),e) for k,(s,e) in enumerate(zip(cells,dcell))):
                    expected.add((d,z,h))
        assert expected==observed,(case,c,m,list(expected-observed)[:2],list(observed-expected)[:2])
        anchors+=1;pairs+=len(expected)
    print(case,anchors,"anchor types;",pairs,"distinct extensions exactly matched",flush=True)

if __name__=="__main__":
    dst=Path(sys.argv[1]).resolve()
    os.chdir(dst);sys.path[:0]=[str(dst),str(dst.parent)]
    for j in (2,7,10):audit(j)
