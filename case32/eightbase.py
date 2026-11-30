"""All possible fixed-coordinate designs for an involution moving eight pairs of coordinates."""
from itertools import combinations,permutations
from collections import Counter
def mask(seq):return sum(1<<i for i in seq)
def layouts():
 pairs=[mask(e)for e in combinations(range(6),2)]
 designs=[pairs+[0],[p for p in pairs if p!=3]+[1,2],[p for p in pairs if p&7!=p]+[7,1,2,4]]
 for typ,cols in enumerate(designs):
    cols=sorted(cols);assert len(cols)==16;F=[mask(j for j,v in enumerate(cols)if v>>i&1)for i in range(6)];assert all(z.bit_count()==5 for z in F)
    miss=[sum(i!=j and not F[i]&F[j] for j in range(6))for i in range(6)];D=sum(miss)//2
    group=[]
    for p in permutations(range(6)):
        def move(m):return sum(1<<p[i]for i in range(6)if m>>i&1)
        img=[move(z)for z in cols]
        if set(img)==set(cols):group.append([cols.index(x)for x in img])
    seen=set()
    for a in range(8):
        b=8-a
        for fs in combinations(range(16),14-2*a):
            A=mask(fs);k=[a+(A&v).bit_count()-5-2*w for v,w in zip(F,miss)]
            E=5-4*D-2*sum(k)
            if min(k)<0 or E<0 or A in seen:continue
            for v in group:seen.add(mask(v[i]for i in fs))
            target=[11-(A>>j&1)-2*v.bit_count()for j,v in enumerate(cols)]
            C=lambda t:t*(t-1)//2
            assert 5*C(14)-sum(map(C,target))-2*(a*C(4)+b*C(5))==E
            yield typ,a,A,k,E,F,target
if __name__=='__main__':
 for i,(typ,a,A,k,E,F,tar) in enumerate(layouts()):print(i,typ,a,A,*k,E,*F,*tar)

