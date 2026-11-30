"""Necessary integral constraints from the unique kernel line of a nearly square incidence matrix."""
import math
import numpy as np
from cap32 import parity
def kernel_system(ge,i,idx,bits,Q,h):
    # After choosing i, the complement has dimension one. All unsigned cofactor coordinates
    # have the form c times an integer; a common multiple is not needed to compute their ratios.
    U=ge.U;L=ge.den;ny=int(ge.rad[i]);sf=ge.sf
    base=ge.gcoef[idx]@ge.V[i]-ge.goodcoef[idx]@U[i];vals=[];sel=[];ell=[]
    for t in range(1,7):
        js=np.flatnonzero(bits&(1<<t)!=0)
        for k in js:
            j=int(idx[k]);v=ny*int(ge.rad[j])-(int(base[k])+L//8*t)**2
            assert v>=0 and v%sf==0
            z=math.isqrt(v//sf);assert z*z*sf==v
            vals.append(z);sel.append(j);ell.append(t)
    if not vals:return 'line',None,None
    g=math.gcd(*vals)
    if not g:return 'line',None,None
    H,rem=divmod(ny*L,sf*g*g)
    if rem or H%2:return 'line',None,None
    # Impossible values above the vector norm can be deleted without knowing the signs.
    # Signed sums on every row of the incidence matrix vanish. Mod 2 every sign is one.
    k=[x//g for x in vals];small=max([H]+k)<2**58 and max(k)**2<2**58
    if not small:return None,Q,h
    k=np.asarray(k,dtype=np.int64);jj=np.asarray(sel,int);ell=np.asarray(ell,int)
    ok=k*k<=H;Q=Q[:,ok];q=k[ok];jj=jj[ok];ell=ell[ok]
    Q=np.vstack((Q,q*q));h=np.r_[h,H]
    add=np.vstack((q%2,(q%2)*U[jj].T,(q%2)*ell))
    co=parity(np.vstack((Q,add)),np.r_[h,np.zeros(len(add),int)])
    if co is not None:return 'line',None,None
    return None,Q,h

