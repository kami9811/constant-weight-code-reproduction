"""Use fixed integral totals for every orbit of column masks in each local column-neighborhood system."""
from counttypes import *
from fastlocal import Cuts
from spectrum32 import supports
from star_cert import check
from functools import lru_cache
import json
from pathlib import Path
def distributions(j,tlim=100):
 a,ka=half(j,0,tlim);b,kb=half(j,1,tlim);_,_,_,_,p,_=setup(j)
 if not(ka and kb):raise OverflowError('complete list not available')
 D=defaultdict(list)
 for h,x in b:D[x].append(h)
 for h,x in a:
    for k in D[tuple(p-x)]:yield h+k
class Condition:
 def __init__(self,j):
    self.a,kk,*_=setup(j);self.kk=kk;self.records={}
    for a,sp in self.a.types.items():
        raw=self.a.U[a];eq,b,kinds=self.a.mat[a]
        nb=np.array([kk.index(q)if q in kk else -1 for q,t,v in raw],int)
        Q=np.vstack((eq,*[nb==i for i in range(len(kk))]))
        for si,s in enumerate(sp):
            ix=np.array([t in s[q[0]] and any(supports(a[0],s,q[0],z,t,w)for z in self.a.types.get(q,())) for q,t,w in raw],bool)
            idx=np.flatnonzero(ix);targ=np.r_[b,[s[d].count(t)for d,t in kinds]];A=Q[:,idx]
            self.records[a,si]=(A,np.asarray(nb[idx]),targ,self.a.U[a],idx,Cuts(A,np.r_[targ,np.zeros(len(kk),int)]))
 def checkcase(self,D,old=None):
    K=np.array(D);chosen=[i for i,x in enumerate(D)if x]
    if old is not None:chosen=[old[0]]
    else:chosen.sort(key=lambda i:(len(self.a.types[self.kk[i]]),D[i]))
    for i in chosen:
        a=self.kk[i];v=K.copy();v[i]-=1;co=[]
        for s,sp in enumerate(self.a.types[a]):
            A,nb,b,_,_,cut=self.records[a,s];mask=v[nb]>0;h=np.r_[b,v]
            if old is not None:
                cert=old[1][s]
                if cert=='empty':assert not mask.any()
                else:check(A[:,mask],h,cert)
            else:
                cert=cut.local(mask,h)
                if cert is None:break
            co.append(cert)
        else:return [i,co]
    return None
def runj(j,action,lim):
 start=time.monotonic();cc=Condition(j);D=list(distributions(j));print('distributions',j,len(D),flush=True)
 path=Path(f'distribution-{j}.jsonl');known={}
 if path.exists():
    for l in path.open():
        ix,d,x=json.loads(l);assert tuple(d)==D[ix];known[ix]=x
 done=surv=0
 with (path.open('a')if action=='build'else open('/dev/null','w'))as f:
    for i,d in enumerate(D):
        if time.monotonic()-start>lim:break
        if action=='verify':
            if i not in known:break
            cert=known[i]
            if cert is not None:cc.checkcase(d,cert)
        elif i in known:cert=known[i]
        else:
            cert=cc.checkcase(d);f.write(json.dumps([i,d,cert],separators=(',',':'))+'\n');f.flush()
        done+=1;surv+=cert is None
 print('counts',j,done,surv,len(D),round(time.monotonic()-start,1),flush=True)
if __name__=='__main__':
 for s in sys.argv[3:]:
    try:runj(int(s),sys.argv[1],int(sys.argv[2]))
    except OverflowError as e:print(s,e,flush=True)

