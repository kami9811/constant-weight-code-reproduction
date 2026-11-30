"""Rebuild a certified tree with rank-adaptive exact arithmetic and pair support checks."""
from liftproof import *
from geometry32 import Geometry
import argparse
def model(st):
    U=st.patterns()
    if st.p:U=dualcols(st,U)
    else:
        s=U.sum(axis=1);ea=sum((1-U[:,i])*(1-U[:,j]) for i,j in st.edges);eb=sum(U[:,i]*U[:,j]for i,j in st.edges)
        U=U[np.where(s==10,3-ea,2-eb)>=0]
    geo=Geometry(st,U);valid=geo.screen()
    return U,geo,valid
def branchset(g,st,U,valid,grp,pref):
    ids=np.flatnonzero(valid);d={tuple(p):int(j)for p,j in zip(U[ids].tolist(),ids)}
    for col in keyreps(g,st,U[ids],pref,grp):
        u=tuple(sum(col[j]for j in group)for group in st.rows)
        yield col,d[u]
def local(A,b):
    if not A.shape[1]:return 'empty'
    res=lp(np.zeros(A.shape[1]),A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'time_limit':3})
    return None if res.success else witness(A,b)
def run3(j,depth,maxt,mode='build'):
    g=list(all_graphs(5))[j];grp=autos(g,nbad(g));stats=Counter();begin=time.monotonic()
    fin=Path('pairtree-%s.jsonl'%j);cache={}
    if fin.exists():
        for line in fin.read_text().splitlines():
            pr,q=json.loads(line);cache[tuple(map(tuple,pr))]=q
    stream=fin.open('a')if mode=='build'else None
    def remember(pref,q):
        if mode=='build':
            stream.write(json.dumps([pref,q],separators=(',',':'))+'\n');stream.flush();cache[pref]=q
        return False
    def validate(A,b,q):
        if q=='empty':assert not A.shape[1]
        else:check(A,b,q)
    def visit(pref):
        if mode=='build' and pref in cache:return False
        if time.monotonic()-begin>=maxt:raise TimeoutError
        st=Lift(g,pref);U,geo,v=model(st);ids=np.flatnonzero(v);stats[len(pref)]+=1
        old=cache.get(pref);A,b,_=st.system(U)
        if mode=='verify':
            assert old is not None
            if old[0]=='base':validate(A[:,ids],b,old[1]);return False
        else:
            co=local(A[:,ids],b)
            if co is not None:return remember(pref,['base',co])
        if len(pref)>=depth:return True
        tags={};replay=dict(old[1])if old else {}
        for col,i in branchset(g,st,U,v,grp,pref):
            key=''.join(map(str,col))
            if geo.codim<=2:
                neighbors=geo.relations(i);bp=b-A[:,i]
                if mode=='verify' and key in replay:
                    validate(A[:,neighbors],bp,replay[key]);tags[key]=replay[key];continue
                if mode=='build':
                    co=local(A[:,neighbors],bp)
                    if co is not None:tags[key]=co;continue
            if visit(pref+(col,)):return True
        if mode=='verify':assert set(tags)==set(replay)
        return remember(pref,['children',list(tags.items())])
    try:ans=visit(())
    except TimeoutError:ans='TIME'
    print('pairtree',j,mode,ans,dict(stats),round(time.monotonic()-begin,1),flush=True)
if __name__=='__main__':
 for j in map(int,sys.argv[4:]):run3(j,int(sys.argv[2]),int(sys.argv[3]),sys.argv[1])

