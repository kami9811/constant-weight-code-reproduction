"""Label word and coordinate stabilizers in the elementary group of order eight."""
from itertools import permutations,product
from math import gcd
from pathlib import Path
from functools import lru_cache
from collections import Counter,defaultdict
import sys,json
F=(1,3,5,7)
nonzero=range(1,8)
spaces={1:[1],2:[1|(1<<x)for x in nonzero],4:sorted({1|(1<<x)|(1<<y)|(1<<(x^y))for x in nonzero for y in nonzero if x!=y}),8:[255]}
maps=[]
for x,y,z in permutations(nonzero,3):
 if x^y==z:continue
 row=[(x if a&1 else 0)^(y if a&2 else 0)^(z if a&4 else 0)for a in range(8)]
 maps.append({u:sum(1<<row[k]for k in range(8)if (u>>k)&1)for mask in spaces.values()for u in mask})
assert len(maps)==168
def records():
 hits=defaultdict(list)
 for l in Path('elem8-unsorted.hits').read_text().splitlines():
  t,*ids=map(int,l.split());hits[t].append(ids)
 it=iter(Path('elem8.in').open())
 for l in it:
  t,a,b,P,n,s,*vs=map(int,l.split());p=[list(map(int,next(it).split()))for _ in range(n)]
  for j in range(s):next(it)
  for h in hits[t]:yield t,vs,[p[k] for k in h]
def label(vs,rows,first=True):
 n=len(vs);o=[r[0]for r in rows];sizes=vs+o;N=len(sizes);pair={}
 for i,v in enumerate(vs):
  for j,r in enumerate(rows):
   h=v//gcd(v,r[3+i])
   if h>1:pair[i,n+j]=h
 for j,r in enumerate(rows):
  for l,s in enumerate(rows[:j]):
   total=-sum((v-2*x)*(v-2*y)*(8//v)for v,x,y in zip(vs,r[3:],s[3:]))*r[0]*s[0]//32
   h=r[0]*s[0]//gcd(r[0]*s[0],total)
   if h>1:pair[n+l,n+j]=h
 neigh=[{} for _ in sizes]
 for (i,j),h in pair.items():neigh[i][j]=h;neigh[j][i]=h
 H=[sum(1<<y for y in range(8)if (x&y).bit_count()%2==0)for x in nonzero]
 def possible(i,dom):
  for h in H:
   fixed=sum(v for v,us in zip(sizes[:n],dom[:n])if all(u&~h==0 for u in us))
   can=sum(v for v,us in zip(sizes[:n],dom[:n])if any(u&~h==0 for u in us))
   if fixed>12 or can<4:return False
   if sum(v for v,us in zip(sizes[n:],dom[n:])if all(u&~h==0 for u in us))>14:return False
  for j in nonzero:
   if sum(all((u>>j)&1 for u in us)for us in dom[n:])>sum(any((u>>j)&1 for u in us)for us in dom[:n]):return False
  return True
 def dfs(dom,perm):
  while True:
   changed=False
   for i,j in pair:
    a=[u for u in dom[i]if any((u&v).bit_count()>=pair[i,j]for v in dom[j])]
    if not a:return
    b=[v for v in dom[j]if any((u&v).bit_count()>=pair[i,j]for u in a)]
    if not b:return
    if len(a)<len(dom[i])or len(b)<len(dom[j]):changed=True;dom[i]=a;dom[j]=b
   if not changed:break
  if not possible(0,dom):return
  candidates=[j for j,s in enumerate(dom)if len(s)>1]
  if not candidates:yield [s[0]for s in dom];return
  i=min(candidates,key=lambda j:(len(dom[j]),-len(neigh[j])));seen=set()
  for u in dom[i]:
   if u in seen:continue
   seen.update(g[u]for g in perm);d=dom.copy();d[i]=[u]
   for sol in dfs(d,[g for g in perm if g[u]==u]):yield sol
 return dfs([spaces[v]for v in sizes],[maps[0]])
if __name__=='__main__':
 tally=Counter();out=Path('elem8-unsorted-labels.jsonl').open('w')
 for idx,(t,vs,rows)in enumerate(records()):
  for sol in label(vs,rows):
   out.write(json.dumps([idx,t,vs,rows,sol],separators=(',',':'))+'\n');tally[idx]+=1
  print(idx,t,tally[idx],flush=True)
 out.close()
