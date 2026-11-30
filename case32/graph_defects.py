"""Unlabelled loopless multigraphs with given total edge weight; isolated vertices omitted."""
import itertools
from functools import lru_cache

def canonical(n,edges):
    degree=[0]*n
    for i,j in edges:degree[i]+=1;degree[j]+=1
    levels=[[i for i,d in enumerate(degree) if d==k] for k in sorted(set(degree),reverse=True)]
    keys=[]
    for choice in itertools.product(*(itertools.permutations(level) for level in levels)):
        p=[u for group in choice for u in group]
        inv=[p.index(i) for i in range(n)]
        keys.append(tuple(sorted(tuple(sorted((inv[i],inv[j]))) for i,j in edges)))
    return min(keys)

def connected(budget):
    known={((0,1),)}
    for e in range(1,budget+1):
        yield e,sorted(known)
        nxt=set()
        for edges in known:
            n=max(max(p) for p in edges)+1
            for i,j in itertools.combinations(range(n+1),2):
                key=canonical(max(n,j+1),edges+((i,j),))
                nxt.add(key)
        known=nxt

def all_graphs(budget):
    blocks=[(e,s) for e,arr in connected(budget) for s in arr]
    def visit(rem,start,edges,n):
        if rem==0:yield tuple(edges);return
        for j in range(start,len(blocks)):
            k,block=blocks[j]
            if k>rem:break
            newn=1+max(max(p) for p in block)
            shifted=[(a+n,b+n) for a,b in block]
            yield from visit(rem-k,j,edges+shifted,n+newn)
    yield from visit(budget,0,[],0)
if __name__=='__main__':
 for e in range(6):print(e,len(list(all_graphs(e))))
