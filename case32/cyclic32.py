"""Enumerate cyclic orbit sums, then lift sum-compatible patterns to actual binary words."""
import itertools,math,sys,json,time,os,functools
from pathlib import Path
def partitions(n,divs,lo=0):
 if n==0:yield ();return
 for i in range(lo,len(divs)):
    a=divs[i]
    if a<=n:
        for p in partitions(n-a,divs,i):yield(a,)+p
def piece(k,v,o):return (o*k)%v==0
def weights(sz,goal,o,limit,P):
 def rec(i,left,acc):
    if i==len(sz):
        if left==0:yield tuple(acc)
        return
    v=sz[i];vv=v//math.gcd(v,o)
    for k in range(0,v+1,vv):
        if k<=left and left-k<=sum(sz[i+1:]):
            z=(v-2*k)**2*(P//v)
            if z<=limit:yield from rec2(i+1,left-k,acc+[k],z)
 def rec2(i,left,acc,budget):
    if i==len(sz):
        if not left:yield tuple(acc)
        return
    v=sz[i];vv=v//math.gcd(v,o)
    for k in range(0,v+1,vv):
        if k<=left and left-k<=sum(sz[i+1:]):
            z=budget+(v-2*k)**2*(P//v)
            if z<=limit:yield from rec2(i+1,left-k,acc+[k],z)
 yield from rec(0,goal,[])
def templates(A,B,m):
 P=math.lcm(*A,*B);vs=A+B;L=len(vs)
 pats=[]
 for o in reversed([i for i in range(1,m+1)if m%i==0]):
    for d in range(min(5,10//o)+1):
      lim=32*P//o
      As=list(weights(A,5+d,o,lim,P));Bs=list(weights(B,8-d,o,lim,P))
      for a in As:
       va=sum((v-2*k)**2*(P//v)for v,k in zip(A,a))
       for b in Bs:
        vb=sum((v-2*k)**2*(P//v)for v,k in zip(B,b));z=32*P-o*(va+vb)
        if z<0 or z%(4*P):continue
        din=z//(4*P)
        if din>d or din*o%2:continue
        ks=a+b;h=tuple(v-2*k for v,k in zip(vs,ks))
        pats.append((o,d,din,ks,h,tuple(q*(P//v)for q,v in zip(h,vs))))
 return pats,P
def templ_search(A,B,m,limit,budget):
 t0=time.monotonic();p,P=templates(A,B,m);n=len(p);left=(10,)*len(A)+(11,)*len(B);exhausted=True
 stats=[0,0];hit=[];vs=A+B
 def canon(x,old):
    ks=p[x][3]
    blocks={}
    for j,v in enumerate(vs):
      key=(j<len(A),v,*(p[i][3][j] for i in old))
      if blocks.get(key,-1)>ks[j]:return False
      blocks[key]=ks[j]
    return True
 def visit(pool,old,hist,cap,rem,deficit):
    stats[0]+=1
    if stats[0]%4096==0 and time.monotonic()-t0>budget:raise TimeoutError
    if rem==0:
        if not (deficit or any(cap) or any(hist)): 
            hit.append([(p[i][0],p[i][1],p[i][3])for i in old]);stats[1]+=1
            if limit and len(hit)>=limit:raise StopIteration
        return
    for pos,(i,owed) in enumerate(pool):
        o,d,di,k,h,scaled=p[i]
        if o>rem or d*o>deficit or not canon(i,old):continue
        cc=tuple(l-o*x//v for l,v,x in zip(cap,vs,k))
        if min(cc)<0 or max(cc)>rem-o:continue
        hh=[]
        for j,need in zip(old,hist):
            x=-sum(a*b for a,b in zip(scaled,p[j][4]))*o//(4*P)
            if x>need:break
            hh.append(need-x)
        else:
            nxt=[]
            if rem>o:
                for j,after in pool[pos+1:]:
                    oj,dj,_,_,hj,_=p[j]
                    q=-sum(a*b for a,b in zip(scaled,hj))
                    if q<0 or oj*q%(4*P) or o*q%(4*P):continue
                    if oj*q//(4*P)>owed or o*q//(4*P)>after:continue
                    nxt.append((j,after-o*q//(4*P)))
                if not nxt:continue
            visit(nxt,old+[i],hh+[owed],cc,rem-o,deficit-o*d)
 try:visit([(i,z[1]-z[2])for i,z in enumerate(p)],[],[],left,26,10)
 except (TimeoutError,StopIteration):exhausted=False
 return hit,stats,n,exhausted
def main():
 m,k0,k1=map(int,sys.argv[1:4]);budget=float(sys.argv[4]) if len(sys.argv)>4 else 3
 divs=[j for j in range(1,min(18,m)+1)if m%j==0];targ=Path('cyclic-templates');targ.mkdir(exist_ok=True)
 for A in partitions(14,divs):
  for B in partitions(18,divs):
   if not k0<=len(A)+len(B)<=k1 or math.lcm(*A,*B)!=m:continue
   hit,stats,n,ex=templ_search(A,B,m,20,budget)
   print(m,A,B,n,stats,ex,flush=True)
   if hit:
    name=f'{m}_'+'.'.join(map(str,A))+'_'+'.'.join(map(str,B))
    (targ/(name+'.json')).write_text(json.dumps([m,A,B,hit]))
if __name__=='__main__':main()

