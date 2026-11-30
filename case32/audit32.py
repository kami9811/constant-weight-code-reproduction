"""Pure-Python audit of the 66 graphs, the order-three quotient input, and short binary dependencies."""
from graph_defects import all_graphs
from itertools import chain
from collections import Counter
from pathlib import Path
import sys
def automorphisms(adj):
    n=len(adj);colors=[sorted(row)for row in adj]
    def visit(p,unused):
        i=len(p)
        if i==n:yield tuple(p);return
        for j in sorted(unused):
            if colors[i]==colors[j] and all(adj[i][k]==adj[j][v]for k,v in enumerate(p)):
                yield from visit(p+[j],unused-{j})
    return list(visit([],set(range(n))))
def det(A):
    M=[list(row)for row in A];n=len(M);den=1;sg=1
    for i in range(n-1):
        if not M[i][i]:
            k=next((k for k in range(i+1,n)if M[k][i]),None)
            if k is None:return 0
            M[k],M[i]=M[i],M[k];sg=-sg
        a=M[i][i]
        for j in range(i+1,n):
            for k in range(i+1,n):
                u,r=divmod(a*M[j][k]-M[j][i]*M[i][k],den);assert not r;M[j][k]=u
        den=a
    return sg*M[-1][-1]
def binary_rank(rows):
    piv={}
    for z in rows:
        while z:
            i=z.bit_length()
            if i in piv:z^=piv[i]
            else:piv[i]=z;break
    return len(piv)
def build():
    records=[];stats=Counter();graphs=list(all_graphs(5));assert len(graphs)==66
    for idx,E in enumerate(graphs):
        n=1+max(max(a)for a in E);adj=[[0]*26 for _ in range(26)]
        for i,j in E:adj[i][j]+=1;adj[j][i]+=1
        G=[[5+8*(i==j)-z for j,z in enumerate(row)]for i,row in enumerate(adj)]
        K=[[32]+[13]*26]+[[13]+row for row in G]
        value=det(K);assert value!=0;stats['nonsingular augmented Grams']+=1
        if value<0:stats['negative determinant, already impossible']+=1
        rank=binary_rank([sum((v%2)<<i for i,v in enumerate(z))for z in adj])
        g=26-n;k=g-16+rank//2
        for h in range(2):
            assert sum((10+(1<<i)-1)//(1<<i) for i in range(k-h))>g-h
        stats['two independent short relations forced']+=1
        g0=[row[:n]for row in adj[:n]];group=automorphisms(g0);seen=set()
        for p in group:
            if p in seen or any(p[p[p[i]]]!=i for i in range(n)):continue
            for s in group:
                inv=[s.index(i)for i in range(n)];seen.add(tuple(s[p[inv[i]]]for i in range(n)))
            fixed=[(i,)for i in range(n)if p[i]==i];moving=[(i,p[i],p[p[i]])for i in range(n)if i<min(p[i],p[p[i]])]
            for a in range(5):
             for b in range(7):
              m=a+b
              if m<8:continue
              for r in range(m-2,min(8,m)+1):
                gm=r-len(moving);gf=g-3*gm
                if min(gm,gf)<0:continue
                os=fixed+[(i,) for i in range(n,n+gf)]+moving+[tuple(range(i,i+3))for i in range(n+gf,26,3)]
                deg=[sum(adj[z[0]])for z in os]
                M=[[G[v[0]][t[0]] if len(v)==1 or len(t)==1 else sum(G[v[0]][j]for j in t) for t in os]for v in os]
                name=f'{idx}-'+''.join(map(str,p))+f'-{r}-{a}-{b}'
                records.append(' '.join(map(str,[name,r,a,b,*deg,*chain.from_iterable(M)])))
    return records,stats
if __name__=='__main__':
    arr,stats=build();expected=Path(__file__).with_name('c3-raw-input.txt').read_text().splitlines()
    assert sorted(arr)==sorted(expected) and len(arr)==len(set(arr))==495
    print(stats);print('Independent generation reproduced all 495 cases and orbit Gram arrays.')
    witness=Path(__file__).with_name('brouwer-a32.16.13.25').read_text().split()
    W=[int(z,2)for z in witness if len(z)==32];assert len(W)==len(set(W))==25
    assert all(x.bit_count()==13 for x in W) and min((a^b).bit_count()for i,a in enumerate(W)for b in W[:i])==16
    print('The 25-word witness has weight 13 and minimum distance 16.')

