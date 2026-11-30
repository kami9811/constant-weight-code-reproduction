"""Disallow a labelled column neighborhood only if its necessary moment LP fails."""
import itertools,sys,time,collections,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from spectrum32 import *
from cp32 import all_graphs,codegram,nbad
from exact_adaptive import Exact
from pair_lp import autos
from scipy.optimize import linprog
from scipy.optimize import milp,LinearConstraint,Bounds
class Arc:
 from trade32 import Trades
 def __init__(self,g):
    self.raw={};self.trade=self.Trades(g);self.g=g;self.n=n=nbad(g);r=26-n;grp=autos(g,n);self.rep=rep=grp.min(axis=0)
    self.types={};self.U={};self.mat={};self.stats=collections.Counter()
    self.zof={};self.eof={}
    for m in range(1<<n):
        self.zof[m]=sum((m>>i&1)+(m>>j&1)for i,j in g)
        self.eof[m]=sum((m>>i&1)*(m>>j&1)for i,j in g)
    for c in (0,1):
        for mi in sorted(set(map(int,rep))):
            k=10+c-mi.bit_count()
            if not 0<=k<=r:continue
            u=mi if c else ((1<<n)-1)^mi
            P=profiles(c,self.zof[u],self.eof[u])
            if P:self.types[c,mi]=list(P)
    # Build compact row-Gram moment tables using the anchor column.
    for (c,mi),P in self.types.items():
        k=10+c-mi.bit_count();root=[mi>>j&1 for j in range(n)]+[1]*k+[0]*(r-k)
        st=Exact(g,[root]);U=st.leverage(st.patterns());rows=[];idx=[]
        for it,y in enumerate(U):
            mj=sum(int(y[a])<<a for a in range(n));d=int(sum(y))-10;jtype=(d,int(rep[mj]))
            if jtype not in self.types:continue
            meet=(mj&mi).bit_count()+sum(int(y[a])for a in range(n,len(y)) if st.types[a][0])
            t=meet-4+int(c==d==0)
            if t not in vals(c,d) or not self.trade.ok(c,mi,d,mj,t):continue
            x=mi if c else (1<<n)-1-mi;z=mj if d else (1<<n)-1-mj
            f=sum((x>>a&1)*(z>>b&1)+(x>>b&1)*(z>>a&1)for a,b in g)
            dot=sg(c,d)*(base(c,d)-f)-6*t
            rows.append((jtype,t,dot));idx.append(it)
        self.raw[c,mi]=[sum(int(U[it,a])<<a for a in range(n))for it in idx];U=U[idx];M,b,_=st.system(U)if len(U)else(np.empty((0,0)),np.array([]),[])
        self.U[c,mi]=rows
        tags=[(d,t)for d in range(2)for t in vals(c,d)];eqs=np.array([[int(q[0][0]==d and q[1]==t)for q in rows]for d,t in tags])
        self.mat[c,mi]=(np.vstack([M,eqs]),b,tags)
 def check(self,mip=0,rounds=8):
    for loop in range(rounds):
        new={};counts=collections.Counter()
        for (c,m),P in self.types.items():
            if not P:continue
            rows=self.U[c,m];M,b,tags=self.mat[c,m]
            alive=[]
            for sp in P:
                ix=[j for j,(q,t,v) in enumerate(rows)if any(supports(c,sp,q[0],sq,t,v)for sq in self.types.get(q,()))]
                if not ix:counts['empty']+=1;continue
                h=np.r_[b,[sp[d].count(t)for d,t in tags]];A=M[:,ix]
                ans=linprog(np.zeros(len(ix)),A_eq=A,b_eq=h,bounds=(0,None),method='highs')
                if ans.status==2:counts['LP']+=1;continue
                if mip:
                    q=milp(np.zeros(len(ix)),integrality=np.ones(len(ix)),bounds=Bounds(0,32),constraints=LinearConstraint(A,h,h),options={'time_limit':float(mip)})
                    if q.status==2:counts['MIP']+=1;continue
                    if q.status not in(0,1):counts['unknown']+=1
                alive.append(sp)
            if alive:new[c,m]=alive
        old=sum(map(len,self.types.values()));cur=sum(map(len,new.values()));self.types=new
        print('round',loop,old,cur,len(new),dict(counts),flush=True)
        if old==cur or cur==0:break
    return {f'{c}-{m}':len(p)for (c,m),p in self.types.items()}
if __name__=='__main__':
 g=list(all_graphs(5));mip=float(sys.argv[1]);dest=Path(f'arc-{mip}');dest.mkdir(exist_ok=True)
 for j in map(int,sys.argv[2:]):
    print('graph',j,flush=True);m=Arc(g[j]);x=m.check(mip);(dest/f'{j}.json').write_text(json.dumps(x));print('remaining',j,len(x),sum(x.values()),flush=True)

