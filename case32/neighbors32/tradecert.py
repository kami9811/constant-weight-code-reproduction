"""Per-column spectrum elimination by exact nonnegative integer dual functionals."""
from tradearc import *
from robust import witness
from star_cert import check
from functools import lru_cache
def run(j,mode):
 arc=Arc(list(all_graphs(5))[j]);output=Path(f'trade-exact-{j}.json')
 if mode=='use' and output.exists():mode='verify'
 certs=json.loads(output.read_text())if mode=='verify'else []
 old={k:list(v)for k,v in arc.types.items()};stats=[]
 for rno in range(15):
    new={};step=[];saved={tuple(x[:3]):x[3]for x in certs[rno]}if mode=='verify'else {}
    for (c,m),S in arc.types.items():
        rr=arc.U[c,m];M,b,tags=arc.mat[c,m];live=[]
        for sp in S:
            si=old[c,m].index(sp);key=(c,m,si);cert=None
            if mode=='verify' and key not in saved:live.append(sp);continue
            ix=[i for i,(q,t,z)in enumerate(rr)if any(supports(c,sp,q[0],other,t,z)for other in arc.types.get(q,()))]
            A=M[:,ix];rhs=np.r_[b,[sp[d].count(t)for d,t in tags]]
            if mode=='verify':
                cert=saved[key]
                if cert=='empty':assert not ix
                else:check(A,rhs,cert)
            elif not ix:cert='empty'
            else:
                lp0=linprog(np.zeros(len(ix)),A_eq=A,b_eq=rhs,bounds=(0,None),method='highs')
                if lp0.status==2:cert=witness(A,rhs)
            if cert is None:live.append(sp)
            else:step.append([*key,cert])
        if live:new[c,m]=live
    if mode=='verify':assert len(step)==len(saved)
    else:certs.append(step)
    arc.types=new;stats.append(len(step))
    if not step:break
 if mode=='verify':assert rno==len(certs)-1
 else:output.write_text(json.dumps(certs,separators=(',',':')))
 return arc,stats
if __name__=='__main__':
 for j in map(int,sys.argv[2:]):
    a,s=run(j,sys.argv[1]);print(j,s,len(a.types),flush=True)

