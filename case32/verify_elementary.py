"""Independent exact orbit-profile obstruction to a 32-element automorphism group.
No optimizer, numerical algebra, cyclic-group assumptions or stored profile list.
"""
from itertools import combinations
from math import gcd,lcm
from collections import Counter
import sys
def parts(n,l=1):
 if not n:yield ();return
 while l<=min(16,n):
  for tail in parts(n-l,l):yield(l,)+tail
  l*=2
def fixed_ok(r,M,cap):
 # If an element fixes every orbit in a subcollection, it fixes their total size.
 # An intersection of kernels has index at most the product of orbit sizes.
 sums={1:0}
 for v in r:
  for d,s in sorted(sums.items(),reverse=True):
   if d*v<M:sums[d*v]=max(sums.get(d*v,0),s+v)
 return all(v<=cap for v in sums.values())
def moment(vs,M,orbit,counts):
 n=32-len(vs);s=sum(v-1 for v in vs);assert s==n
 # Each stabilizer annihilator overlaps the word annihilator in at least
 # v/gcd(k,v) points, including the trivial character.
 h=[v//gcd(v,k)for v,k in zip(vs,counts)]
 pair=sum(max(1,a*b//M,c*d//orbit)-1 for (a,c),(b,d) in combinations(zip(vs,h),2))
 k=sum(x-1 for x in h);slots=orbit-1
 if slots:
  q,r=divmod(k,slots);pair=max(pair,(slots-r)*q*(q-1)//2+r*q*(q+1)//2)
 elif k:return False
 return M*(n*n-47*n+560+2*pair)<=560
def solve(A,B,M):
 sizes=A+B;ab=len(A);P=lcm(*sizes);J=len(sizes);pool={};cnt=Counter()
 for o in (1,2,4,8,16):
  if o>M or not fixed_ok((o,),M,14):continue
  arr=[]
  def sing(i,k,r,a,sq):
   if r>13 or r+sum(sizes[i:])<13 or o*sq>32*P:return
   if i==J:
    d=a-5;v=32*P-o*sq
    if r!=13 or not 0<=d<=5 or v%(4*P):return
    internal=v//(4*P)
    if internal>d or internal*o%2 or o*d>10 or o*(d-internal)>5:return
    if moment(sizes,M,o,k):
     arr.append((o,d,internal,tuple(k),tuple(o*x//v for x,v in zip(k,sizes))))
    return
   v=sizes[i]
   for x in range(v+1):
    if (o*x)%v==0:sing(i+1,k+[x],r+x,a+(x if i<ab else 0),sq+(P//v)*(v-2*x)**2)
  sing(0,[],0,0,0)
  if arr:pool[o]=arr
 def extend(rs,prop,needs,loads,budget,lower=0):
  cnt['nodes']+=1
  if not rs:return budget==0 and all(t==0 for t in needs+loads)
  o=rs[0]
  for idx in range(lower,len(pool[o])):
   row=pool[o][idx];_,d,internal,ks,dl=row
   if o*d>budget:continue
   left=tuple(a-b for a,b in zip(loads,dl))
   if any(t<0 or t>sum(rs[1:]) for t in left):continue
   e=d-internal;rem=[]
   for old,req in zip(prop,needs):
    score=-sum((v-2*x)*(v-2*y)*(P//v)for v,x,y in zip(sizes,ks,old[3]))
    x,rx=divmod(o*score,4*P);y,ry=divmod(old[0]*score,4*P)
    if min(x,y)<0 or rx or ry or x>req or y>e:break
    e-=y;rem.append(req-x)
   else:
    if extend(rs[1:],prop+[row],tuple(rem+[e]),left,budget-o*d,idx+1 if len(rs)>1 and rs[1]==o else 0):return True
  return False
 for raw in parts(26):
  if len(raw)+1>J or not fixed_ok(raw,M,14)or any(v not in pool for v in raw):continue
  cnt['partitions']+=1
  if extend(raw[::-1],[],(),(10,)*len(A)+(11,)*len(B),10):return True,cnt
 return False,cnt
def main(M):
 total=Counter();passing=[]
 for A in parts(14):
  for B in parts(18):
   if max(A+B)>M or not fixed_ok(A+B,M,12)or not moment(A+B,M,1,[0]*len(A+B)):continue
   hit,counter=solve(A,B,M);total.update(counter);total['coordinate layouts']+=1
   if hit:passing.append((A,B))
 print('group',M,'counts',dict(total),'feasible quotients',len(passing),flush=True)
 if M==32:assert len(passing)==0 and total['coordinate layouts']==91
if __name__=='__main__':main(int(sys.argv[1])if len(sys.argv)>1 else 32)
