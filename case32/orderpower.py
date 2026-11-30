"""Cyclic quotient with integral row weights and pair intersections, enumerated without column symmetry pruning."""
from itertools import combinations
from cyclic32 import partitions,templates
from pathlib import Path
from collections import Counter
import sys,json,math,time
def cases(order):
    div=[1,2,4]if order==4 else [1,2,4,8]
    for A in partitions(14,div):
        for B in partitions(18,div):
            t=A.count(order)+B.count(order)
            if order*t not in (20,22,24,26,28):continue
            yield A,B
def solve(A,B,order,timeout):
    st=time.monotonic();vs=A+B;div=[q for q in (1,2,4,8)if order%q==0];n=len(vs);p,P=templates(A,B,order)
    # Each averaged row orbit has positive norm (its coordinate sum is six).
    # Therefore distinct row orbits cannot have identical profiles as their mutual averaged dot product is <=0.
    profiles=[(o,d,di,ks,h,sc)for o,d,di,ks,h,sc in p]
    rules={};pool={o:[]for o in div}
    for j,(o,d,di,ks,h,sc) in enumerate(profiles):
        if o*(d-di)>5:continue
        pool[o].append(j)
    def cross(i,j):
        if (i,j)in rules:return rules[i,j]
        o,*_=profiles[i];a,b,d,k,y,v=profiles[j];x=-sum(s*t for s,t in zip(profiles[i][5],y));den=4*P
        if x<0 or (x*a)%den or (x*o)%den or a*o*x>5*den:out=None
        else:out=(a*x//den,o*x//den)
        rules[i,j]=out
        return out
    seqs=[]
    for rs in partitions(26,div):
        if rs[-1]!=order:continue
        # Each primitive character of order 2^j appears once per orbit divisible by 2^j.
        if any(sum(q%s==0 for q in rs)>sum(q%s==0 for q in vs) for s in div if s>1)or len(rs)+1>n:continue
        seqs.append(tuple(reversed(rs)))
    nodes=0;hits=[];cap=[10]*len(A)+[11]*len(B)
    def go(rs,i,old,needs,remaining,total):
        nonlocal nodes
        nodes+=1
        if nodes%65536==0 and time.monotonic()-st>timeout:raise TimeoutError
        if i==len(rs):
            if total==0 and not any(remaining)and not any(needs):hits.append(tuple(old))
            return
        o=rs[i];prev=old[-1] if i and rs[i-1]==o else -1
        for j in pool[o]:
            if j<=prev:continue
            o,d,di,ks,h,sc=profiles[j];budget=total-o*d
            if budget<0:continue
            left=26-sum(rs[:i+1]);rest=[v-o*k//q for v,k,q in zip(remaining,ks,vs)]
            if any(v<0 or v>left for v in rest):continue
            rr=[];own=d-di
            for b,required in zip(old,needs):
                pair=cross(b,j)
                if pair is None:break
                u,v=pair
                if u>required or v>own:break
                rr.append(required-u);own-=v
            else:go(rs,i+1,old+[j],rr+[own],rest,budget)
    complete=True
    try:
        for rs in seqs:go(rs,0,[],[],cap,10)
    except TimeoutError:complete=False
    out=[[(profiles[i][0],profiles[i][1],profiles[i][3])for i in h]for h in hits]
    return complete,len(seqs),nodes,out,time.monotonic()-st
if __name__=='__main__':
 order=int(sys.argv[1]);budget=int(sys.argv[2]);output=Path(f'order{order}-quotients.jsonl')
 rr=list(cases(order))
 for i,(A,B) in enumerate(rr):
    if len(sys.argv)>3 and i not in list(map(int,sys.argv[3:])):continue
    done,n,vis,hit,t=solve(A,B,order,budget)
    with output.open('a')as f:f.write(json.dumps([i,A,B,done,hit],separators=(',',':'))+'\n')
    print(i,A,B,done,n,vis,len(hit),round(t,2),flush=True)

