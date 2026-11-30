"""Enumerate the invariant counts of bad-mask orbits, separately by column weight."""
from tradecert import run
from arc32 import autos
from cp32 import *
from collections import Counter,defaultdict
import time,sys
def setup(j):
    a,_=run(j,'use');n=a.n;grp=autos(a.g,n);rep=grp.min(axis=0);deg=[sum(i in e for e in a.g)for i in range(n)]
    single=sorted(set(map(int,rep[1<<np.arange(n)])))
    pairs=sorted(set(int(rep[(1<<i)+(1<<k)])for i in range(n)for k in range(i)))
    classes=[[z for z in range(1<<n)if rep[z]==w]for w in single+pairs];ns=len(single)
    kk=sorted(a.types);v=[[sum((m&z)==z for z in cl)for cl in classes]for c,m in kk]
    total=[sum(5+deg[z.bit_length()-1]for z in cl)for cl in classes[:ns]],[sum(8-deg[z.bit_length()-1]for z in cl)for cl in classes[:ns]]
    pp=[sum(5-a.g.count(tuple(i for i in range(n)if z>>i&1))for z in cl)for cl in classes[ns:]]
    return a,kk,np.array(v),np.asarray(total),np.asarray(pp),ns
def half(j,c,maxt=120,cap=4000000):
    a,kk,V,total,p,ns=setup(j);ids=[i for i,z in enumerate(kk)if z[0]==c];end=(14,18)[c]
    # Remove forced zeroes with exact linear programming in a separate stage if desired.
    W=V[ids];target=total[c].tolist();delta=p.tolist();nl=len(ids);npp=len(p)
    low=np.minimum.accumulate(W[::-1],axis=0)[::-1].tolist();high=np.maximum.accumulate(W[::-1],axis=0)[::-1].tolist();W=W.tolist()
    out=[];stop=time.monotonic()+maxt;vis=0
    def go(i,num,v,w,arr):
        nonlocal vis
        vis+=1
        if vis%4096==0 and (time.monotonic()>stop or len(out)>=cap):raise TimeoutError
        if i==nl:
            if not num and not any(v):out.append((tuple(arr),tuple(pp-ww for pp,ww in zip(delta,w))))
            return
        l,h=low[i],high[i]
        if any(x<num*y or x>num*z for x,y,z in zip(v,l,h))or any(x<num*y for x,y in zip(w,l[ns:])):return
        s=W[i];sn=s[:ns];sp=s[ns:]
        for k in range(num+1):
            if min(v+w,default=0)<0:break
            go(i+1,num-k,v,w,arr+[k]);v=[x-y for x,y in zip(v,sn)];w=[x-y for x,y in zip(w,sp)]
    try:go(0,end,target,delta,[])
    except TimeoutError:return out,False
    return out,True
if __name__=='__main__':
 for arg in sys.argv[1:]:
    j=int(arg);t=time.monotonic();a,ka=half(j,0,40);b,kb=half(j,1,40);_,_,_,_,p,_=setup(j)
    P=Counter(v for k,v in b);sz=sum(P[tuple(p-x)]for k,x in a)
    print(j,len(a),ka,len(b),kb,sz,round(time.monotonic()-t,1),flush=True)

