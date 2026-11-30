"""Proof search using integer dual pairs, exact rational quadratic obstructions and Farkas leaves."""
import os,sys,json,time,collections
from pathlib import Path
from robust import *
from arith32 import Arithmetic
def dualcols(st,U):
    if not len(U) or not st.prefix:return U
    c=U.sum(axis=1);nb=st.nb
    ec0=sum((1-U[:,i])*(1-U[:,j]) for i,j in st.edges)
    ec1=sum(U[:,i]*U[:,j] for i,j in st.edges)
    new_budget=np.where(c==10,3-ec0,2-ec1)
    old_budget=[]
    for col in st.prefix:
        a=sum(col)==10
        inc=sum((1-col[i])*(1-col[j]) if a else col[i]*col[j] for i,j in st.edges)
        old_budget.append((3 if a else 2)-inc)
    for i,col in enumerate(st.prefix):
        a=sum(col)==10
        for j,other in enumerate(st.prefix):
            if i==j:continue
            t=sum(x*y for x,y in zip(col,other))-4+int(a and sum(other)==10)
            old_budget[i]-=t*(t-1)//2
    valid=np.ones(len(U),bool)
    for i,col in enumerate(st.prefix):
        a=sum(col)==10;t=U@np.array([s[i]for s in st.types])-4+(a&(c==10))
        cost=t*(t-1)//2
        valid&=(cost<=old_budget[i])
        valid&=~((c==11)&(not a)&(t==2))
        new_budget-=cost
    return U[valid&(new_budget>=0)]
class Lift(Arithmetic):
 def admissible(self):
    U=self.patterns()
    if self.p:U=dualcols(self,U)
    else:
        s=U.sum(axis=1);ea=sum((1-U[:,i])*(1-U[:,j])for i,j in self.edges);eb=sum(U[:,i]*U[:,j]for i,j in self.edges)
        U=U[np.where(s==10,3-ea,2-eb)>=0]
    return self.leverage(U)
def keyreps(g,st,U,pref,group):
    nb=st.nb;stab=group
    for y in pref:
        a=sum(t<<i for i,t in enumerate(y[:nb]));stab=stab[stab[:,a]==a]
    mins=stab.min(axis=0);seen=set();pats,rule=split(st,U)
    for u in pats:
        m=sum(int(t)<<i for i,t in enumerate(u[:nb]));k=(int(mins[m]),*map(int,u[nb:]))
        if k not in seen:
            seen.add(k);yield st.column(u)
def run2(j,depth,maxt):
    g=list(all_graphs(5))[j];group=autos(g,nbad(g));fin=Path('lift-5-%s.jsonl'%j);start=time.monotonic()
    cache={};counts=Counter();stream=fin.open('a')
    for line in fin.read_text().splitlines():
        pref,w=json.loads(line);cache[tuple(map(tuple,pref))]=w
    def visit(pref):
        if pref in cache:return False
        if time.monotonic()-start>maxt:raise TimeoutError
        st=Lift(g,pref);U=st.admissible();counts[len(pref)]+=1
        if not len(U):cert='empty'
        else:
            A,b,_=st.system(U)
            sol=lp(np.zeros(len(U)),A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'time_limit':6})
            cert=None if sol.success else witness(A,b)
        if cert is None:
            if len(pref)>=depth:print('FRONTIER',j,pref,flush=True);return True
            for col in keyreps(g,st,U,pref,group):
                if visit(pref+(col,)):return True
            cert='children'
        stream.write(json.dumps([pref,cert],separators=(',',':'))+'\n');stream.flush()
        return False
    try:ans=visit(())
    except TimeoutError:ans='TIME'
    print('lift',j,ans,counts,round(time.monotonic()-start,1),flush=True)
if __name__=='__main__':
 for j in map(int,sys.argv[3:]):
    print('start',j,flush=True);run2(j,int(sys.argv[1]),int(sys.argv[2]))

