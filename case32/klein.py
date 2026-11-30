"""Klein-four orbit data for a code. Three coordinates in the size-two multiplicity
tuple index the three distinct nontrivial characters."""
from itertools import product,permutations
from collections import Counter,defaultdict
from functools import lru_cache
import math,sys
@lru_cache(None)
def actions(n):
    return [(n-4*q-2*(a+b+c),a,b,c,q)for q in range(n//4+1)for a in range((n-4*q)//2+1)for b in range((n-4*q-2*a)//2+1)for c in range((n-4*q-2*a-2*b)//2+1)]
def mov(v):return [2*(sum(v[1:4])-v[i]+2*v[4])for i in range(1,4)]
def chars(v):return [sum(v)]+[v[i]+v[4]for i in range(1,4)]
def dis(v):return [1]*v[0]+[2]*sum(v[1:4])+[4]*v[4]
def s2(v):return (v[0],sum(v[1:4]),v[4])
def cat(v):return [0]*v[0]+[i for i in range(1,4)for _ in range(v[i])]+[4]*v[4]
def targets():
 R=actions(26);rr=[(r,mov(r),chars(r))for r in R];perms=list(permutations(range(3)))
 for a in actions(14):
    if tuple(sorted(a[1:4]))!=a[1:4]:continue
    for b in actions(18):
        if any(a[1+i]==a[1+j]and b[1+i]>b[1+j]for j in range(3)for i in range(j)):continue
        am=mov(a);bm=mov(b);cm=[(x+y)//2 for x,y in zip(am,bm)]
        if min(cm)<10 or max(cm)>14:continue
        vs=[x+y for x,y in zip(a,b)];cc=chars(vs);aa=[]
        for r,zm,rc in rr:
            if any(u+(i==0)>v for i,(u,v)in enumerate(zip(rc,cc))):continue
            if any(8*(t//2)+5<(5*x+6*y)//2 or 8*(t//2)>8*m for t,x,y,m in zip(zm,am,bm,cm)):continue
            if r[0] and vs[0]==0:continue
            if (r[0] and (r[0]%2) and vs[0]==0):continue
            aa.append(r)
        if aa:yield a,b,aa
if __name__=='__main__':
 D=list(targets());S=Counter((s2(a),s2(b))for a,b,_ in D)
 print(len(D),'marked coordinate types',len(S),'unmarked coordinate types',sum(len(t) for a,b,t in D),'actions')
 for k,n in S.most_common(10):print(k,n)

