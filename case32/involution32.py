"""Orbit data for coordinate involutions of a hypothetical balanced 26-word code."""
from audit32 import automorphisms
from graph_defects import all_graphs
from collections import Counter
from itertools import chain
def schemes(m):
 for j,g in enumerate(all_graphs(5)):
    n=1+max(max(e)for e in g);D=[[0]*26 for _ in range(26)]
    for i,k in g:D[i][k]+=1;D[k][i]+=1
    group=automorphisms([a[:n]for a in D[:n]]);seen=set()
    for p in group:
        if p in seen or any(p[p[i]]!=i for i in range(n)):continue
        for s in group:
            t=[0]*n
            for i,v in enumerate(p):t[s[i]]=s[v]
            seen.add(tuple(t))
        f0=[(i,)for i,x in enumerate(p)if i==x];o0=[(i,x)for i,x in enumerate(p)if i<x]
        for a in range(8):
            b=m-a
            if not 0<=b<=9:continue
            for r in range(max(1,m-5,len(o0)),1+min(13,m)):
                gf=26-n-2*(r-len(o0));nF=32-2*m
                if gf<0:continue
                fixed=f0+[(i,)for i in range(n,n+gf)]
                moving=o0+[tuple(range(i,i+2))for i in range(n+gf,26,2)]
                os=fixed+moving;degree=[sum(D[o[0]])for o in os];ds=[D[o[0]][o[-1]] for o in moving]
                if any(8+x>m for x in ds):continue
                # Every pair of columns from the same cycle has intersection <=5.
                if 8*r+sum(ds)<5*a+6*b or 8*r+sum(ds)>8*a+8*b:continue
                # AA intersection >=2 and BB >=3 give these upper mixed totals.
                kp=13*r-8*r-sum(ds)
                cc=2*r
                # On a fixed word the A and B restrictions have known parities.
                if any((x%2 and 14-2*a==0)or(y%2 and 18-2*b==0) for x,y in [(5+sum(D[k[0]]),8-sum(D[k[0]])) for k in fixed]):continue
                G=[[13 if i==k else 5-D[i][k]for k in range(26)]for i in range(26)]
                mat=[[G[v[0]][u[0]] if min(len(v),len(u))==1 else sum(G[v[0]][k]for k in u) for u in os]for v in os]
                name=f'{j}-'+''.join(map(str,p))+f'-{r}-{a}-{b}'
                yield (name,r,a,b,len(f0),len(o0),degree,mat)
if __name__=='__main__':
 import sys
 for m in map(int,sys.argv[1:]):
    for name,r,a,b,nf,nm,d,M in schemes(m):print(name,r,a,b,nf,nm,*d,*chain.from_iterable(M))

