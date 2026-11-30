"""Independent enumeration for the one- and two-unit defect branches. No solver dependencies."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations,product
from math import comb
from exact_math import bounded_vectors, integer_quadratic, pivots_if_psd

def pop(x):return bin(x).count('1')

def canonical_images(words,special,bad_perms,maps):
    """Use precomputed point maps and all graph automorphisms on bad vertices."""
    return [(tuple(p[special[s]] for s in perm),tuple(sorted((p[s],k) for s,k in words if k))) for p in maps for perm in bad_perms]

def cases(e):
    m={1:5,2:3}[e];z={1:(1,1,1,1,-1),2:(1,1,1)}[e]
    pos=z.count(1)
    maps=[[sum(1<<p[i] for i in range(m) if w>>i&1) for w in range(1<<m)] for p in permutations(range(m)) if all(z[p[i]]==z[i] for i in range(m))]
    graphs=[((0,1,1),)] if e==1 else [((0,1,2),),((0,1,1),(0,2,1)),((0,1,1),(2,3,1))]
    for edges in graphs:
        bad=max(j for _,j,_ in edges)+1
        deg=[sum(k for i,j,k in edges if v in (i,j)) for v in range(bad)]
        B=[p for p in permutations(range(bad)) if set((min(p[i],p[j]),max(p[i],p[j]),k) for i,j,k in edges)==set(edges)]
        freq=[sum(z[j] for j in range(m) if w>>j&1) for w in range(1<<m)]
        bad_patterns=list(product(*[[w for w,x in enumerate(freq) if x==d+1] for d in deg]))
        bad_reps={min(tuple(p[special[v]] for v in perm) for p in maps for perm in B) for special in bad_patterns}
        for special in sorted(bad_reps):
            available=[9-z[i]-sum((s>>i)&1 for s in special) for i in range(m)]
            triples=[w for w,x in enumerate(freq) if x==1 and pop(w)==3]
            triple_counts=bounded_vectors(available[-1],[3]*len(triples)) if e==1 else [()]
            seen=set()
            for f in triple_counts:
                singles=[available[i]-sum(k for s,k in zip(triples,f) if s>>i&1) for i in range(pos)]
                if not all(0<=k<=(4 if e==1 else 6) for k in singles):continue
                count=tuple(zip([1<<i for i in range(pos)]+triples,(*singles,*f)))
                assert sum(k for _,k in count)+bad==20
                key=min(canonical_images(count,special,B,maps))
                if key in seen:continue
                seen.add(key)
                yield e,m,edges,key[0],key[1]

def aggregate(case):
    e,m,edges,special,words=case
    bits=list(special)+[s for s,_ in words]
    counts=[1]*len(special)+[k for _,k in words]
    D={(i,j):w for i,j,w in edges}
    M=[[counts[i]*counts[j]*(5-pop(s&t)-D.get((min(i,j),max(i,j)),0))+(7*counts[i] if i==j else 0)
        for j,t in enumerate(bits)] for i,s in enumerate(bits)]
    return M,counts,bits

def profile_norms(case):
    M,counts,bits=aggregate(case)
    q=integer_quadratic(M)
    for v in bounded_vectors(9,counts):
        a=q(v)
        if a is None:continue
        a+=sum(Fraction(k*(n-k),7*n) for n,k in zip(counts,v))
        if a<=1:yield v,a

def main():
    passed=[]
    for e in (1,2):
        n=0
        for c in cases(e):
            n+=1
            M,counts,bits=aggregate(c);J=pivots_if_psd(M)
            if J is None:continue
            r=len(J)+20-len(counts)
            passed.append((c,r))
        assert n=={1:839,2:6}[e]
        print('defect',e,'candidate prefixes',n)
    assert sorted(r for _,r in passed)==[18,19,20,20]
    last=[]
    for c,r in passed:
        e,m,edges,special,words=c
        norms=list(profile_norms(c)); vals=sorted(set(q for _,q in norms))
        print('edges',edges,'bad masks',special,'good frequencies',words,'rank',r,'profiles',len(norms),'leverage',list(map(str,vals)))
        n=27-m; avg=Fraction(r,n)
        if not vals or avg<vals[0] or avg>vals[-1]:continue
        if min(vals)==avg:
            minimum=[v for v,q in norms if q==avg]
            # Each selected coordinate has equal leverage. Some bad row has no support.
            assert any(all(v[i]==0 for v in minimum) for i in range(len(special)))
            continue
        last.append(c)
    assert len(last)==1 and last[0][2]==((0,1,2),) and last[0][3]==(7,7) and last[0][4]==((1,6),(2,6),(4,6))

if __name__=='__main__':main()
