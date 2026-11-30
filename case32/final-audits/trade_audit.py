"""Enumerate orbit-representative coordinate pairs and independently justify deletions by the signed trade."""
import sys,os,math,itertools
from pathlib import Path
from collections import Counter
import numpy as np
here=Path(__file__).resolve().parent
def ref(g,c,m,d,n,ell,nexc):
 vertices=26;degs=[0]*vertices
 for i,j in g:degs[i]+=1;degs[j]+=1
 x=[m>>i&1 for i in range(nexc)];y=[n>>i&1 for i in range(nexc)]
 common=ell-sum(i*j for i,j in zip(x,y));xx=10+c-sum(x)-common;yy=10+d-sum(y)-common;zz=vertices-nexc-xx-yy-common
 if min(common,xx,yy,zz)<0:return False
 x+=([1]*common+[1]*xx+[0]*yy+[0]*zz);y+=([1]*common+[0]*xx+[1]*yy+[0]*zz)
 a=int(c==0);b=int(d==0);S=[v-a for v in x];T=[v-b for v in y]
 def adj(r):
  o=[0]*vertices
  for i,j in g:o[i]+=r[j];o[j]+=r[i]
  return o
 def dot(r,s):return sum(i*j for i,j in zip(r,s))
 Ds,Dt=adj(S),adj(T)
 # E = X^t X -4J+aa^t-8I. These are its first moments and squared-column Gram.
 t=ell-4+a*b;hA=dot(x,degs)-c;kA=dot(y,degs)-d
 e11=8+(8 if a else 5)-dot(S,Ds);e22=8+(8 if b else 5)-dot(T,Dt)
 e12=(8 if a and b else 5 if not a and not b else 1)-dot(S,Dt)-8*t
 for u,v in [(1,-1),(1,1),(1,-2),(1,2),(2,-1),(2,1)]:
  A=u*hA+v*kA;B=u*(8-c-hA)+v*(8-d-kA);n0=u*u*e11+v*v*e22+2*u*v*e12
  for e,f in itertools.product(range(-2,3),repeat=2):
   norm=n0-2*(e*A+f*B)+14*e*e+18*f*f
   if norm<0:return False
   if norm>24:continue
   anchor=(-u+v*t-(e if a else f),-v+u*t-(e if b else f))
   zxy=[u*(3-p)+v*(3-q)-e*(5+r)-f*(8-r)for p,q,r in zip(Ds,Dt,degs)]
   rest=[z-h*anchor[0]-k*anchor[1]for z,h,k in zip(zxy,x,y)]
   remain=norm-sum(t*t for t in anchor)
   sums=(A-14*e-a*anchor[0]-b*anchor[1], B-18*f-(1-a)*anchor[0]-(1-b)*anchor[1])
   if remain<sum(map(abs,sums))or (remain-sum(sums))%2:return False
   plus=sum(max(0,z)for z in rest);negative=sum(max(0,-z)for z in rest)
   minz,maxz=min(rest),max(rest);target=[dot(rest,x),dot(rest,y)];normimage=dot(zxy,zxy)
   def feasible():
    for negA in range(max(0,-sums[0]),(remain-sum(sums))//2+1):
     for negB in range(max(0,-sums[1]),(remain-sum(sums))//2-negA+1):
      posA=sums[0]+negA;posB=sums[1]+negB;P=posA+posB;N=negA+negB
      if maxz>P or minz< -N or plus>10*posA+11*posB or negative>10*negA+11*negB:continue
      if any(not (3*P-role*posA-5*N<=val<=5*P-3*N+role*negA)for role,val in zip((a,b),target)):continue
      pa=posA;na=negA
      for role,z in zip((a,b),anchor):
       if z>=0:P+=z;pa+=role*z
       else:N-=z;na-=role*z
      lower=8*norm+3*(P*P+N*N)-pa*pa-na*na-10*P*N
      upper=6*norm+5*(P*P+N*N)-6*P*N+2*pa*na
      if lower<=normimage<=upper:return True
    return False
   if not feasible():return False
 return True
def audit(j):
 target=here.parent/'neighbors32';sys.path[:0]=[str(target),str(target.parent)];os.chdir(target)
 from quickscreen import Frame
 f=Frame(j);grp=f.grp;least=grp.min(axis=0);cnt=Counter()
 for c,m in f.types:
  if m!=least[m]:continue
  st=grp[grp[:,m]==m].min(axis=0);nex=f.n
  for d,n in f.types:
   if n!=st[n]:continue
   lo=max(2 if c==d==0 else 3,(m&n).bit_count()+max(0,20+c+d-m.bit_count()-n.bit_count()-(26-nex)))
   hi=min(5,(m&n).bit_count()+min(10+c-m.bit_count(),10+d-n.bit_count()))
   for ell in range(lo,hi+1):
    t=ell-4+int(c==d==0)
    if not f.mk.compatible(c,m,d,n,t):continue
    cnt['permitted by neighborhood']+=1
    if f.tr.ok(c,m,d,n,t):continue
    assert not ref(f.g,c,m,d,n,ell,nex),(j,c,m,d,n,ell)
    cnt['native deletions checked']+=1
 print(j,dict(cnt),flush=True)
if __name__=='__main__':
 for j in map(int,sys.argv[1:]):audit(j)
