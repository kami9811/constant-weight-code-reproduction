"""Evaluate each candidate's local square class directly, using arbitrary-sized integers."""
from math import isqrt
from arith32 import PRIMES,hil,locally_square

def reference(f,k,den,F,hs,nums):
 out={0:True}
 for q in set(nums)-{0}:
  nxt=f.d*q*(f.L if (k+1)%2 else 1)
  diagonal=q*den*f.L
  dim=4-k
  if dim==0 and isqrt(nxt)**2!=nxt:
   out[q]=False;continue
  out[q]=all(h == (hil(F,diagonal,p)^hil(nxt,-1,p)) for p,h in zip(PRIMES,hs) if dim!=2 or locally_square(-nxt,p))
 return out
