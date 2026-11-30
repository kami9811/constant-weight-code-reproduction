from orderpower import cases
from cyclic32 import templates
from itertools import permutations,product
from collections import defaultdict
from pathlib import Path
import sys,json,math
def orbits(order):
 shapes=list(cases(order));results=defaultdict(list);loc=Path(f'power{order}.hits');last=loc.read_text().splitlines()
 for l in last:
    z=list(map(int,l.split()));results[z[0]].append(tuple(sorted(z[1:])))
 for i,hits in sorted(results.items()):
    A,B=shapes[i];P=templates(A,B,order)[0];P=[x for x in P if x[0]*(x[1]-x[2])<=5];desc=[(o,d,tuple(k))for o,d,di,k,h,sc in P];lookup={p:j for j,p in enumerate(desc)};vs=A+B
    sets=defaultdict(list)
    for u,s in enumerate(vs):sets[u<len(A),s].append(u)
    G=[]
    for groups in product(*(permutations(ss)for ss in sets.values())):
        g=list(range(len(vs)))
        for src,dst in zip(sets.values(),groups):
            for a,b in zip(src,dst):g[a]=b
        G.append(g)
    leftover=set(hits);out=[]
    while leftover:
        rep=min(leftover);rows=[desc[j]for j in rep];out.append(rows)
        for g in G:
            idx=tuple(sorted(lookup[o,d,tuple(k[v]for v in g)]for o,d,k in rows));leftover.discard(idx)
    yield i,A,B,out,len(hits)
if __name__=='__main__':
 order=int(sys.argv[1]);dest=Path(f'power{order}-representatives.jsonl')
 with dest.open('w')as f:
    for i,A,B,out,n in orbits(order):
        print(i,len(out),n,flush=True)
        for j,p in enumerate(out):f.write(json.dumps([i,j,A,B,p],separators=(',',':'))+'\n')

