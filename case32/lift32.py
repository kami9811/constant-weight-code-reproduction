"""Meet-in-the-middle lift of a cyclic orbit matrix; records actual 32-bit codewords."""
import itertools,functools,math,json,sys,time
from collections import defaultdict,Counter
from pathlib import Path
def rot(x,v,s):
 s%=v
 return ((x<<s)|(x>>(v-s)))&((1<<v)-1)
@functools.lru_cache(None)
def masks(v,k,o,step):
    # A fixed previously oriented block still admits its stabilizer rotations.
    return tuple(x for x in range(1<<v)if x.bit_count()==k and rot(x,v,o)==x and x==min(rot(x,v,s)for s in range(0,v,step)))
def profile_count(o,k,vs):return math.prod(len(masks(v,a,o,1))for v,a in zip(vs,k))
def options(row,old,vs,cap):
 o,d,ks=row
 steps=[next(j for j in range(1,v+1)if all(rot(w[vj],v,j)==w[vj]for _,w in old))for vj,v in enumerate(vs)]
 pieces=[masks(v,k,o,s)for v,k,s in zip(vs,ks,steps)]
 # Check every potential self shift and one side of each earlier orbit.
 checks=[(-1,s)for s in range(1,o//2+1)]
 for j,(prow,_) in enumerate(old):
    checks.extend((j,s)for s in range(prow[0]))
 def features(i,x):
    v=vs[i];return tuple((x&rot(x if j<0 else old[j][1][i],v,s)).bit_count()for j,s in checks)
 choices=[[(x,features(i,x))for x in cell] for i,cell in enumerate(pieces)]
 # Enumerate deficit amounts consistent with profile in each orbit.
 sums=[]
 for j in [-1]+list(range(len(old))):
    pj=row if j<0 else old[j][0];oj,dj,kj=pj
    norm=sum((v-2*a)*(v-2*b)*cap//v for v,a,b in zip(vs,ks,kj))
    deficit=((32*cap if j<0 else 0)-oj*norm)//(4*cap)
    weights=[(2 if 2*s!=o else 1) if j<0 else 1 for z,s in checks if z==j]
    def alloc(t,n):
        if t==len(weights):
            if not n:yield ()
            return
        for q in range(n//weights[t]+1):
            for tail in alloc(t+1,n-q*weights[t]):yield (5-q,)+tail
    sums.append(tuple(alloc(0,deficit)))
 if any(not t for t in sums):return
 targets=list(tuple(itertools.chain.from_iterable(q))for q in itertools.product(*sums))
 subs=[[],[]];sizes=[1,1]
 for i in sorted(range(len(vs)),key=lambda t:-len(choices[t])):
    j=int(sizes[0]>sizes[1]);subs[j].append(i);sizes[j]*=len(choices[i])
 if sizes[0]>sizes[1]:subs.reverse()
 def words(ix):
    for a in itertools.product(*(choices[i]for i in ix)):
        ys=tuple(sum(qq)for qq in zip(*(f for _,f in a))) if a else (0,)*len(checks)
        if max(ys,default=0)<=5:yield ys,tuple(x for x,_ in a)
 lookup=defaultdict(list)
 for y,x in words(subs[0]):lookup[y].append(x)
 for y,x in words(subs[1]):
    for tgt in targets:
        key=tuple(a-b for a,b in zip(tgt,y))
        for u in lookup.get(key,()):
            out=[0]*len(vs)
            for i,z in zip(subs[0],u):out[i]=z
            for i,z in zip(subs[1],x):out[i]=z
            if any(all(rot(z,v,h)==z for z,v in zip(out,vs))for h in range(1,o)):continue
            base=tuple(out)
            if old and base!=min(tuple(min(rot(rot(z,v,h),v,j)for j in range(0,v,step))for z,v,step in zip(out,vs,steps))for h in range(o)):continue
            yield base
def solve(A,B,rs,seconds):
 vs=A+B;P=math.lcm(*vs);t0=time.monotonic();counts=Counter()
 # Choose many-constraints row with low orbit-mask overhead as first; choose subsequent ord by raw masks count.
 rows=sorted(rs,key=lambda x:(profile_count(x[0],x[2],vs),-x[0]))
 def go(old):
    if time.monotonic()-t0>seconds:raise TimeoutError
    if len(old)==len(rows):
        code=[]
        for (o,d,ks),xs in old:
            for shift in range(o):
                code.append(sum(rot(z,v,shift)<<sum(vs[:j])for j,(z,v)in enumerate(zip(xs,vs))))
        assert len(set(code))==26 and all(x.bit_count()==13 for x in code) and all((a^b).bit_count()>=16 for a,b in itertools.combinations(code,2))
        Path('solution26.json').write_text(json.dumps(code));return True
    i=len(old);r=rows[i];counts[i]+=1
    for z in options(r,old,vs,P):
        if go(old+[(r,z)]):return True
    return False
 try:ans=go([])
 except TimeoutError:ans=None
 return ans,dict(counts)
if __name__=='__main__':
 for f in sys.argv[1:]:
    m,A,B,ts=json.loads(Path(f).read_text())
    for j,rows in enumerate(ts):
        q=solve(A,B,rows,45);print(f,j,q,flush=True)
        if q[0]:sys.exit(0)

