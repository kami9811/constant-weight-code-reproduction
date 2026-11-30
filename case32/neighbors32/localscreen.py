"""Batch necessary local form checks with exact p-adic square classes."""
from arith32 import hil,PRIMES
import ctypes as ct
from functools import lru_cache
from pathlib import Path
from math import gcd,isqrt
import numpy as np
lib=ct.CDLL(str(Path(__file__).with_name('localscreen.dylib')));P=ct.c_void_p
lib.allowed_local.argtypes=[ct.c_int,P,P,ct.c_int,P,P]
def classes(p):
 if p==2:return (1,3,5,7,2,6,10,14)
 z=next(t for t in range(2,p)if pow(t,(p-1)//2,p)!=1);return (1,z,p,p*z)
reps={p:classes(p)for p in PRIMES};hilts={p:[[hil(a,b,p) for b in reps[p]]for a in reps[p]]for p in PRIMES}
leg={p:[int(pow(u,(p-1)//2,p)!=1)for u in range(p)]for p in PRIMES if p!=2}
@lru_cache(500000)
def cl(a,p):
 if p==2:
    t=(abs(a)&-abs(a)).bit_length()-1;return 4*(t%2)+((a>>t)%8)//2
 t=0
 while a%p==0:a//=p;t^=1
 return 2*t+leg[p][a%p]
@lru_cache(None)
def mask(p,rem,fo,a,b,h):
    full=0;neg=cl(-1,p);table=hilts[p]
    for i in range(len(reps[p])):
        if rem==2 and (neg^b^i)!=0 or not (h^table[fo][a^i]^table[b^i][neg]):full|=1<<i
    return full
def allowed(f,k,den,F,hs,N):
 vals=set(N);vals.discard(0)
 if not vals:return {0:True}
 rem=4-k;sf=f.sf*(f.L if (k+1)%2 else 1);result={0:True}
 if rem==0:
    # Previous embedding leaves a rational line. Check the remaining Hasse
    # tests as well, even though the square test often suffices.
    good=[q for q in vals if isqrt(v:=sf*q)**2==v];result.update((q,False)for q in vals)
    vals=good
 if not vals:return result
 scale=gcd(*vals);orig=list(vals);rr=[q//scale for q in orig];ma=max(rr);A=f.L*den*scale;B=sf*scale;filters=[]
 for p,h in zip(PRIMES,hs):
    z=mask(p,rem,cl(F,p),cl(A,p),cl(B,p),h)
    if z==0:
        result.update((q,False)for q in orig);return result
    if z==(1<<len(reps[p]))-1:continue
    row=[p,z]+[0]*50
    if p>2:row[2:2+p]=leg[p]
    filters.append(row)
 if filters and ma.bit_length()<=128:
    lo=np.array([u%2**64 for u in rr],np.uint64);hi=np.array([u>>64 for u in rr],np.uint64)
    rules=np.array(filters,np.int32);out=np.zeros(len(rr),np.uint8)
    lib.allowed_local(len(rr),lo.ctypes.data,hi.ctypes.data,len(rules),rules.ctypes.data,out.ctypes.data)
    result.update((q,bool(t))for q,t in zip(orig,out))
 else:result.update((q,all((row[1]>>cl(u,row[0]))&1 for row in filters))for q,u in zip(orig,rr))
 return result

