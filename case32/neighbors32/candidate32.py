"""Generate all next columns after factoring the subcode bounds over good row classes."""
import itertools
from collections import Counter
from functools import lru_cache
from cp32 import np,subcode_ok
@lru_cache(None)
def ok(p,s,n,loss):return subcode_ok(p,s,n,loss)
def patterns(st):
    out=[];nb=st.nb;n=len(st.rows)
    cells=[]
    for t,ids in st.goodcells.items():
        bad=tuple(i for i in ids if i<nb);good=tuple(i for i in ids if i>=nb)
        assert len(good)<=1
        cells.append((t,bad,good[0]-nb if good else -1,sum(st.counts[i] for i in ids)))
    for b in itertools.product((0,1),repeat=nb):
        cuts=Counter((st.types[i],b[i]) for i,j in st.edges if st.types[i]==st.types[j] and b[i]==b[j])
        options=[None]*(n-nb)
        for t,bad,j,tot in cells:
            fixed=sum(b[i] for i in bad);lim=st.counts[j+nb]if j>=0 else 0
            vals=[x for x in range(lim+1)if ok(st.p+1,sum(t)+1,fixed+x,cuts[t,1]) and ok(st.p+1,sum(t),tot-fixed-x,cuts[t,0])]
            if not vals:break
            if j>=0:options[j]=vals
        else:
            lower=[0]*(n-nb+1);upper=lower.copy()
            for j in reversed(range(n-nb)):
                lower[j]=lower[j+1]+options[j][0];upper[j]=upper[j+1]+options[j][-1]
            def visit(j,need,prefix):
                if need<lower[j] or need>upper[j]:return
                if j==len(options):out.append(b+prefix);return
                for v in options[j]:
                    if need-v<lower[j+1]:break
                    visit(j+1,need-v,prefix+(v,))
            for c in st.cats:visit(0,c-sum(b),())
    return np.asarray(out,dtype=np.int64).reshape(-1,n)
