"""Column-pair feasibility using the exact Gram-square identity and neighborhood spectra."""
from dualflag import spectra,base,sg,vals
from collections import Counter,defaultdict
from functools import lru_cache
import numpy as np
@lru_cache(None)
def profiles(c,z,e):
    desc=[]
    for spec in spectra(c,z,e):
        seq=tuple(tuple(t for t in sorted(vals(c,d))for _ in range(spec.get((d,t),0)))for d in range(2))
        desc.append(seq)
    return tuple(desc)
@lru_cache(None)
def removed(seq,d,t):
    a=list(seq[d])
    if t not in a:return ()
    a.remove(t)
    return (tuple(a),seq[1])if not d else(seq[0],tuple(a))
@lru_cache(maxsize=800000)
def dotrange(left,right):
    low=sum(sum(x*y for x,y in zip(a,reversed(b))) for a,b in zip(left,right))
    high=sum(sum(x*y for x,y in zip(a,b))for a,b in zip(left,right))
    return low,high
@lru_cache(maxsize=1000000)
def supports(c,src,d,dst,t,dot):
    a=removed(src,d,t);b=removed(dst,c,t)
    if not a or not b:return False
    lo,hi=dotrange(a,b);return lo<=dot<=hi

