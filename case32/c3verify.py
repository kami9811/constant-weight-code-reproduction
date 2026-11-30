"""Independent integer replay. Build fixed words by grouped coordinate-orbit occupancies, then solve quotient rows by forward checking."""
from collections import Counter,defaultdict
from itertools import product,combinations
from functools import lru_cache
from pathlib import Path
import sys,time
@lru_cache(None)
def parts(k,total,bound):
 if not k:return [()]if not total else []
 return [(i,)+s for i in range(max(0,total-(k-1)*bound),min(bound,total)+1)for s in parts(k-1,total-i,bound)]
def possible(c,placed,remaining):
 return any(placed<=h<=placed+remaining and h<=c and (c-h)%3==0 for h in range(placed,placed+remaining+1))
def solve(label,r,a,b,deg,G):
 m=a+b;nf=26-3*r;nx=32-3*m;af=14-3*a;v=(1,)*nx+(3,)*m;A=(1,)*af+(0,)*(nx-af)+(1,)*a+(0,)*b
 c=tuple(11-w for w in A);N=len(c);rootall=(1<<N)-1
 maskA=sum(1<<j for j,z in enumerate(A)if z);fixed=(1<<nx)-1
 stats=Counter();cert=[]
 def close(old):
    stats['anchors']+=1
    focc=[sum(t>>j&1 for t in old)for j in range(N)]
    cap=tuple((c[j]-x)//3 if j<nx else c[j]-x for j,x in enumerate(focc))
    def domain(i):
        ans=[];h=5+deg[nf+i];mix=13-(G[nf+i][nf+i]-13)//2
        blockw=[13,*[G[nf+i][j]for j in range(nf)],h]
        col=[(1,*(z>>j&1 for z in old),A[j])for j in range(N)]
        # Use fixed row intersections as equalities throughout enumeration.
        order=sorted(range(N),key=lambda j:(j>=nx,-sum(col[j])))
        opts=[range(min(cap[j],1 if j<nx else 3)+1)for j in order]
        tail=[[0]*len(blockw)for _ in range(N+1)]
        for k in reversed(range(N)):
            tail[k]=[x+max(opts[k])*t for x,t in zip(tail[k+1],col[order[k]])]
        y=[0]*N
        def rec(k,h0,m0):
            if m0<0 or m0>sum(j>=nx for j in order[k:])or any(x<0 or x>z for x,z in zip(h0,tail[k])):return
            if k==N:
                ans.append(tuple(y));return
            j=order[k];cj=col[j]
            for z in opts[k]:
                y[j]=z;rec(k+1,tuple(x-z*t for x,t in zip(h0,cj)),m0-int(j>=nx and z in (1,2)))
        rec(0,tuple(blockw),mix);return ans
    domains={}
    for i in range(r):
        key=(deg[nf+i],tuple(G[nf+i][:nf]),G[nf+i][nf+i])
        if key not in domains:domains[key]=domain(i)
        if not domains[key]:return
    d={i:domains[(deg[nf+i],tuple(G[nf+i][:nf]),G[nf+i][nf+i])]for i in range(r)}
    def go(cap,d):
        if not d:return not any(cap)
        i=min(d,key=lambda t:len(d[t]));rest={k:vs for k,vs in d.items()if i!=k}
        for u in d[i]:
            rem=tuple(x-y for x,y in zip(cap,u))
            if min(rem)<0 or any(x>len(rest)*(1 if j<nx else 3)for j,x in enumerate(rem)):continue
            du=tuple((3 if j<nx else 1)*u[j]for j in range(N))
            nd={}
            for k,vs in rest.items():
                nd[k]=[z for z in vs if sum(p*q for p,q in zip(du,z))==G[nf+i][nf+k]and all(x<=y for x,y in zip(z,rem))]
                if not nd[k]:break
            else:
                if go(rem,nd):return True
        return False
    if go(cap,d):raise ValueError(('orbit quotient exists',label,old))
 def go(old):
    i=len(old)
    if i==nf:close(old);return
    groups=defaultdict(list)
    for j in range(N):groups[(A[j],v[j],tuple(z>>j&1 for z in old))].append(j)
    # For each colour separately, list distributions of the required row weight across its coordinate orbits.
    def half(color,total):
        classes=[(v[ls[0]],sum(1<<j for j in ls),ls)for k,ls in groups.items()if k[0]==color]
        def assign(k,left,ms):
            if not left:yield ms;return
            if k==len(classes):return
            length,whole,ls=classes[k];mask=0
            for cnt in range(min(len(ls),left//length)+1):
                yield from assign(k+1,left-cnt*length,ms|mask)
                if cnt<len(ls):mask|=1<<ls[cnt]
        return list(assign(0,total,0))
    for ua in half(1,5+deg[i]):
     for ub in half(0,8-deg[i]):
        w=ua|ub
        if any(((w&z&fixed).bit_count()+3*((w&z)&~fixed).bit_count())!=G[i][k] for k,z in enumerate(old)):continue
        no=old+(w,)
        if all(possible(c[j],sum(z>>j&1 for z in no),nf-i-1) for j in range(nx)):go(no)
 go(())
 return stats['anchors']
if __name__=='__main__':
 for line in Path(sys.argv[1]).read_text().splitlines():
    key,*data=line.split();row=list(map(int,data));r,a,b=row[:3];n=26-2*r;deg=row[3:3+n];zz=row[3+n:];G=[zz[i:i+n]for i in range(0,len(zz),n)]
    num=solve(key,r,a,b,deg,G);print(key,num,flush=True)

