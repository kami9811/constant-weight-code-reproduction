"""Arc consistency on indispensable signed-error support columns in a residual Gram space."""
from math import isqrt
def apply(f,bas,PT,K,adj,d,atoms,xs,ts,ns,features,needs):
 n=len(atoms);r=len(K);on=[True]*n
 if r<2 or r>5 or n>1400:return on
 V=[[sum(a*b for a,b in zip(row,x))for row in adj]for x in xs]
 sfc=f.sf*f.L*d
 def options(i,j):
    v=xs[j];off=sum(a*b for a,b in zip(V[i],v));z=ns[i]*ns[j];out=[]
    for t,h in f.edge(atoms[i],atoms[j]):
        det=z-(d*h-off)**2
        if det<0 or (r>=4 and det):continue
        if det and r==3:
            if isqrt(q:=sfc*det)**2!=q:continue
        out.append(t)
    return out
 cache={}
 def edge(i,j):
    k=(min(i,j),max(i,j))
    if k not in cache:cache[k]=options(i,j)
    return cache[k]
 for it in range(2):
    ordered=sorted((sum(bool(v)and x for v,x in zip(col,on)),j)for j,col in enumerate(features.T)if needs[j]>0)
    for sz,j in ordered:
        if sz>15:break
        candidates=[u for u in range(n)if on[u]and features[u,j]]
        if not candidates:return [False]*n
        for i in range(n):
            if on[i]and needs[j]>int(features[i,j])and not any(edge(i,u)for u in candidates):on[i]=False
    groups=[[i for i in range(n)if on[i]and features[i,j]]for j in [0,1]]
    if sum(map(len,groups))<=40:
        signfixed=[int(f.err[a,0])-int(f.err[a,1])for a in bas]
        for i in range(n):
            if not on[i]:continue
            sign=int(features[i,0])-int(features[i,1]);goal=2*sign-sum(t*s for t,s in zip(ts[i],signfixed));lo=hi=0
            for j,gp in enumerate(groups):
                rem=needs[j]-int(features[i,j]);sv=1 if j==0 else -1
                if not rem:continue
                vals=[sv*t for u in gp if on[u]for t in edge(i,u)]
                if not vals:on[i]=False;break
                lo+=rem*min(vals);hi+=rem*max(vals)
            if not lo<=goal<=hi:on[i]=False
 return on

