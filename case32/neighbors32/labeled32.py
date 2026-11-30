"""Lift fixed mask-orbit totals to individually labelled exceptional rows and exact mass per atom."""
from counttypes import *
from itertools import product
import json
from pathlib import Path
def label(j,dist,limit=1000000):
 a,kk,*_=setup(j);n=a.n;G=codegram(a.g);grp=autos(a.g,n);rep=grp.min(axis=0)
 features=[(c,i) for c in range(2)for i in range(n)]+[(2,i,t)for i in range(n)for t in range(i)]
 deg=[sum(i in e for e in a.g)for i in range(n)];b=np.array([((8-deg[i]if c else 5+deg[i])if c!=2 else G[i,rest[0]])for c,i,*rest in features])
 def obs(c,x):
    return tuple(int(x>>i&1)*int((k==c)if k!=2 else (x>>z[0]&1))for k,i,*z in features)
 blocks=[];universe=[]
 def alloc(n,r):
    if r==1:yield (n,);return
    for t in range(n+1):
        for v in alloc(n-t,r-1):yield (t,)+v
 for i,(c,m) in enumerate(kk):
    if not dist[i]:continue
    masks=np.flatnonzero(rep==m).tolist();k=dist[i];base=np.array([obs(c,x)for x in masks],int)
    if comb(k+len(masks)-1,k)>limit:return None
    pts=np.array(list(alloc(k,len(masks))),int);V=pts@base;sub=[(c,x)for x in masks]
    blocks.append((pts,V,sub));universe.extend(sub)
 blocks.sort(key=lambda t:len(t[0]));size=len(blocks);low=[0]*(size+1);hi=[0]*(size+1)
 for i in reversed(range(size)):
    V=blocks[i][1];low[i]=low[i+1]+V.min(axis=0);hi[i]=hi[i+1]+V.max(axis=0)
 out=[];seen=set();vis=0;full=sorted(universe)
 def go(i,t,sol):
    nonlocal vis
    vis+=1
    if vis>limit:raise OverflowError
    if i==size:
        if any(t):return
        D=dict(sol);tup=tuple(D[k]for k in full)
        if tup in seen:return
        for perm in grp:
            seen.add(tuple(D[c,int(perm[m])]for c,m in full))
        out.append(tuple((c,m,D[c,m])for c,m in full if D[c,m]));return
    ps,V,ss=blocks[i];lower=t-hi[i+1];upper=t-low[i+1];live=np.flatnonzero(((V>=lower)&(V<=upper)).all(axis=1))
    for k in live:go(i+1,t-V[k],sol+list(zip(ss,map(int,ps[k]))))
 try:go(0,b,[])
 except OverflowError:return None
 return out
if __name__=='__main__':
 j=int(sys.argv[1]);src=Path(f'distribution-{j}.jsonl');out=Path(f'labeled-{j}.jsonl')
 with out.open('w')as f:
    cc=Counter()
    for line in src.open():
        i,d,cert=json.loads(line)
        if cert is not None:continue
        arr=label(j,d);cc['processed']+=1
        if arr is None:cc['timeouts']+=1
        else:cc['lifted']+=len(arr)
        f.write(json.dumps([i,arr],separators=(',',':'))+'\n');f.flush()
 print(j,cc)

