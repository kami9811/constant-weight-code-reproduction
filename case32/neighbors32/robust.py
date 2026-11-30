"""Certified leaves and resumable generation for integral column-prefix trees."""
from exact_adaptive import *
from star_cert import check
import time
from scipy.optimize import linprog as lp

def witness(A,b):
    ncat=next(k for k in range(1,4) if np.all(A[:k].sum(axis=0)==1))
    for method,pre in [('highs',True),('highs-ds',False),('highs-ipm',False)]:
        # Bound all dual coefficients, optimize violation; the zero dual is always feasible.
        r=lp(b.astype(float),A_ub=-A.T.astype(float),b_ub=np.zeros(A.shape[1]),bounds=(-1,1),method=method,options={'presolve':pre})
        if r.x is None or r.fun>=-1e-8:continue
        for scale in (10**5,10**8,10**11):
            w=[round(z*scale)for z in r.x];maxrow=max(map(abs,w))*max(np.abs(A).sum(axis=0,initial=0),default=0)
            prod=A.T@np.array(w,dtype=np.int64 if maxrow<2**61 else object)
            err=max(0,-int(prod.min()))
            for i in range(ncat):w[i]+=err
            if sum(x*int(y)for x,y in zip(w,b))<0:
                d=math.gcd(*w);cert=[[i,v//d]for i,v in enumerate(w)if v]
                check(A,b,cert);return cert

def run(e,j,depth):
    g=list(all_graphs(e))[j];group=autos(g,nbad(g));nb=nbad(g)
    out=Path(f'pass-{e}-{j}.jsonl');cache={};counts=Counter()
    if out.exists():
        for l in out.read_text().splitlines():
            p,cert=json.loads(l);cache[tuple(map(tuple,p))]=cert
    stream=out.open('a')
    def visit(pref):
        if pref in cache:return False
        st=Exact(g,pref);U=st.leverage(st.patterns());counts['visit']+=1
        if len(U):
            A,b,_=st.system(U)
            sol=lp(np.zeros(len(U)),A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'time_limit':10})
            cert=None if sol.success else witness(A,b)
        else:cert='empty'
        if cert is not None:
            cache[pref]=[1,cert];stream.write(json.dumps([pref,[1,cert]],separators=(',',':'))+'\n');stream.flush()
            return False
        if len(pref)>=depth:
            print('frontier',len(pref),flush=True);return True
        stab=group
        for y in pref:
            a=sum(t<<i for i,t in enumerate(y[:nb]));stab=stab[stab[:,a]==a]
        mins=stab.min(axis=0);seen=set();pats,rule=split(st,U)
        for u in pats:
            m=sum(int(t)<<i for i,t in enumerate(u[:nb]));k=(int(mins[m]),*map(int,u[nb:]))
            if k not in seen:
                seen.add(k)
                if visit(pref+(st.column(u),)):return True
        return False
    openbranch=visit(())
    if not openbranch:
        dest=Path(f'adaptive-cert-{e}-{j}.json');dest.write_text(json.dumps([g,list(cache.items())],separators=(',',':')))
        from check_adaptive import replay
        replay(dest)
    print('done',e,j,'open branch',openbranch,counts,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

