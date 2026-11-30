"""Integer-only checks for the equidistant and final rank-four cases of A(27,14,12)."""
from collections import Counter
from itertools import combinations, permutations, product, combinations_with_replacement
from math import comb
from pathlib import Path
from exact_math import integer_quadratic,pivots_if_psd
from exact27_residual import main as one_and_two

def partitions(total,maximum):
    if total==0:
        yield ()
    for n in range(min(total,maximum),0,-1):
        for tail in partitions(total-n,n):yield(n,)+tail

def weighted_graphs(m,degree,allowed):
    """Choose all symmetric off-diagonals, checking each completed weighted row."""
    edges=list(combinations(range(len(m)),2));n=len(m);a=[[0]*n for _ in m]
    def visit(e,left):
        if e==len(edges):
            if not any(left):yield [row[:] for row in a]
            return
        i,j=edges[e]
        for t in allowed(i,j):
            li=left[i]-m[j]*t;lj=left[j]-m[i]*t
            if li<0 or lj<0 or j==n-1 and li:continue
            a[i][j]=a[j][i]=t
            rem=left[:];rem[i]=li;rem[j]=lj
            yield from visit(e+1,rem)
    yield from visit(0,list(degree))

def balanced_hits(n,total):
    a,b=divmod(total,n)
    return (n-b)*comb(a,2)+b*comb(a+1,2)

def known_code():
    raw=(Path(__file__).parent/'brouwer-i27.12').read_text().splitlines()
    lengths=list(map(int,raw[0].split()[2:]))
    assert lengths==[3]*8+[1]*3
    def rotate(w):
        start=0;out=''
        for k in lengths:
            chunk=w[start:start+k];out+=chunk[1:]+chunk[:1];start+=k
        return out
    words=set()
    for row in raw[1:]:
        seq=''.join(row.split())
        for _ in range(3):
            assert len(seq)==27 and seq.count('1')==12
            words.add(int(seq,2));seq=rotate(seq)
    distances=Counter(bin(a^b).count('1') for a,b in combinations(words,2))
    print('witness size',len(words),'distances',dict(sorted(distances.items())))
    assert len(words)==19 and min(distances)==14

def equidistant():
    # The other pattern has seven rows in a forbidden (23,14,10) subcode.
    assert balanced_hits(23,50)>3*comb(5,2)
    cnt=0
    for p,q in product(partitions(5,3),partitions(2,3)):
        m=(1,)+p+q
        def allowed(i,j):
            return (int(j>len(p)),) if i==0 else (0,1,2)
        for g in weighted_graphs(m,[k+1 for k in m],allowed):
            L=[[int(i==j)+1-x for j,x in enumerate(row)] for i,row in enumerate(g)]
            assert pivots_if_psd(L) is None
            cnt+=1
    print('defect zero: tested non-PSD integral root Grams',cnt)
    assert cnt==266

def rank_four():
    summary={}
    for m in partitions(6,2):
        k=len(m);perms=[p for p in permutations(range(k)) if all(m[i]==m[p[i]] for i in range(k))]
        keys=set()
        for g in weighted_graphs(m,[x+2 for x in m],lambda i,j:(0,1)):
            key=min(tuple(g[p[i]][p[j]] for i,j in combinations(range(k),2)) for p in perms)
            if key in keys:continue
            keys.add(key)
            R=[[3+9*int(i==j)-9*x for j,x in enumerate(row)] for i,row in enumerate(g)]
            j=pivots_if_psd(R)
            if j is None or len(j)>4:continue
            norm=integer_quadratic(R)
            cand=[norm(v) for v in product((-9,0,9),repeat=k)]
            norms=Counter(x for x in cand if x is not None and x<=10 and (len(j)<4 or x==10))
            h=(m,len(j))
            assert h not in summary
            summary[h]=dict(norms)
    print('rank-four R configurations and L projections',summary)
    assert summary=={((2,2,2),2):{0:1,9:6},((2,1,1,1,1),3):{0:1,9:4},((1,1,1,1,1,1),4):{}}
    # In dimension 2 three distinct signed L-vectors of norm sqrt(10) are impossible.
    for a,b,c in combinations_with_replacement((-8,1),3):
        assert 1000+2*a*b*c-10*(a*a+b*b+c*c)!=0
    assert 6*(10+1)>63 and 7*10>63

def main():
    known_code()
    assert balanced_hits(27,21*12)>5*comb(21,2)
    # Exhaustive nonzero z entries via a partition of sum z² and a sign assignment.
    profiles={}
    for E in range(3):
        a=set()
        for magnitudes in partitions(7-2*E,4):
            if any(k not in (1,4) for k in magnitudes):continue
            for signs in product((-1,1),repeat=len(magnitudes)):
                z=tuple(sorted((1 if k==1 else 2)*s for k,s in zip(magnitudes,signs)))
                if sum(z)==3:a.add(z)
        profiles[E]=a
    assert profiles=={0:{(-1,1,1,2),(-1,-1,1,1,1,1,1)},1:{(1,2),(-1,1,1,1,1)},2:{(1,1,1)}}
    assert balanced_hits(22,5*11)>4*comb(5,2)
    assert balanced_hits(22,4*9)>2*comb(4,2)
    assert balanced_hits(24,7*11)>4*comb(7,2)
    equidistant()
    one_and_two()
    rank_four()
    print('all three defect levels excluded; A(27,14,12) = 19')

if __name__=='__main__':main()
