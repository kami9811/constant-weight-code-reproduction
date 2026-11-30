"""An unlabelled short binary dependency in the ordinary rows, using an explicitly marked subset."""
from linetree import *
from itertools import product
class Marked(Lift):
 def __init__(self,g,pref,s):
    super().__init__(g,pref);self.base=Lift(g,pref);self.s=s;nb=self.nb
    self.mark=set(range(nb,nb+s));rows=[]
    for cl in self.base.rows:
        for b in (False,True):
            h=[i for i in cl if (i in self.mark)==b]
            if h:rows.append(h)
    self.rows=rows;self.ind=np.array([[int(i in g) for g in rows]for i in range(26)])
    self.types=[tuple(z[cl[0]]for z in pref)for cl in rows];self.counts=[len(cl)for cl in rows]
    self.goodcells={}
    for i,t in enumerate(self.types):self.goodcells.setdefault(t,[]).append(i)
    self.B=np.empty((1+len(rows),1+len(rows)),np.int64);self.B[0,0]=32-len(pref)
    self.B[1:,1:]=self.ind.T@self.G@self.ind
    self.B[0,1:]=self.B[1:,0]=np.diag(self.G)@self.ind
    self.ins=np.array([cl[0]in self.mark for cl in rows],bool)
    self.part=[[j for j,t in enumerate(rows)if t[0]in cl]for cl in self.base.rows]
    self.sp=(4,)if s==4 else ((0,6)if s in (6,8)else ())
 def expanded(self):
    A=patterns(self.base);J=self.nb
    # Only ordinary row cells are split. Vectorize expansion across all bad masks with the same counts.
    tables={};ret=[]
    for tail in np.unique(A[:,J:],axis=0):
        m=(A[:,J:]==tail).all(axis=1);bad=A[m,:J]
        keys=[]
        for n,ids in zip(tail,self.part[J:]):
            if len(ids)==1:keys.append([(int(n),)])
            else:keys.append([(int(n-t),t)for t in range(max(0,n-self.counts[ids[0]]),min(n,self.counts[ids[1]])+1)])
        tt=np.array([sum(k,())for k in product(*keys)],np.int64)
        sw=tt[:,self.ins[J:]].sum(axis=1)
        tt=tt[(sw%2==0)&(sw<8)]
        if len(tt):
            ret.append(np.column_stack((np.repeat(bad,len(tt),axis=0),np.tile(tt,(len(bad),1)))))
    if not ret:return np.empty((0,len(self.rows)),int)
    return np.concatenate(ret)
 def system(self,U):
    A,b,t=super().system(U);z=U[:,self.ins].sum(axis=1);p=[sum(c[i]for i in self.mark)for c in self.prefix]
    rare=1 if self.s==4 else 2
    return np.vstack((A,np.isin(z,self.sp))),np.r_[b,rare-sum(x in self.sp for x in p)],t+['rare']
def run_short(j,s,limit,action):
 start=time.monotonic();g=list(all_graphs(5))[j];grp=autos(g,nbad(g));mk=Masks(g,j);tag=f'{j}-{s}'
 out=Path(f'short-{tag}.jsonl');lock=Path(f'short-{tag}.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
 cached={};cnt=Counter()
 if out.exists():
    for l in out.open():
        a,b=json.loads(l);cached[tuple(map(tuple,a))]=b
 if action=='build' and ()in cached:return
 f=out.open('a')if action=='build'else None
 def save(pref,co):
    if f:f.write(json.dumps([pref,co],separators=(',',':'))+'\n');f.flush()
    return False
 def go(pref):
    if action=='build' and pref in cached:return False
    if time.monotonic()-start>limit:raise TimeoutError
    st=Marked(g,pref,s);U=st.expanded()
    if pref:U=dualcols(st,U)
    gg=Geometry(st,U);U=U[gg.screen()];U=U[mk.apply(st,U)]
    geo=Geometry(st,U);v=geo.screen();A,b,_=st.system(U);cut=Cuts(A,b);cnt[len(pref)]+=1
    old=cached[pref]if action=='verify'else None
    if old and old[0]=='base':
        if old[1]=='empty':assert not len(U)
        else:check(A,b,old[1])
        return False
    if action=='build':
        co=cut.local(v,b)
        if co is not None:return save(pref,['base',co])
    if len(pref)>=7:print('short frontier',tag,pref,flush=True);return True
    # Select a guaranteed rare position until all one/two rare columns have been chosen.
    ed=Edges(geo,mk);sel=U[A[-1]>0]if b[-1] else split(st,U)[0]
    ids={tuple(x):i for i,x in enumerate(U.tolist())}
    saved=dict(old[1])if old else {};tags={};seen=set();stab=grp
    for x in pref:
        m=sum(z<<i for i,z in enumerate(x[:st.nb]));stab=stab[stab[:,m]==m]
    mins=stab.min(axis=0)
    for u in sel:
        key=(int(mins[sum(int(x)<<i for i,x in enumerate(u[:st.nb]))]),*map(int,u[st.nb:]))
        if key in seen:continue
        seen.add(key);i=ids[tuple(u)];col=st.column(u);label=''.join(map(str,col))
        if action=='verify' and label not in saved:
            if go(pref+(col,)):return True
            continue
        ii,rel=ed.pairs(i,v);Q,h=ed.conditional(i,ii,rel,A,b);valid=np.ones(Q.shape[1],bool)
        if action=='verify':
            co=saved[label];assert (co!='empty' or not len(valid))
            if co!='empty':check(Q,h,co)
            tags[label]=co;continue
        co=Cuts(Q,h).local(valid,h)
        if co is not None:tags[label]=co;continue
        if go(pref+(col,)):return True
    if old:assert set(tags)==set(saved)
    return save(pref,['children',list(tags.items())])
 try:res=go(())
 except TimeoutError:res='TIME'
 print('short',tag,action,res,dict(cnt),round(time.monotonic()-start,1),flush=True)
if __name__=='__main__':
 for el in sys.argv[3:]:
    j,s=map(int,el.split('-'))
    try:run_short(j,s,int(sys.argv[2]),sys.argv[1])
    except BlockingIOError:print('busy',el,flush=True)

