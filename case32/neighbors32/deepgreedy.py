"""A full-rank prefix tree. Each next column maximizes its exact complementary squared radius."""
from pairproof import *
from fastlocal import Cuts
from deepmask import Masks,relation3
from geometry32 import Geometry
def active_hist(st,U,previous):
    ok=np.ones(len(U),bool)
    for ids,ceiling,table in previous:
        parts=np.zeros((len(U),len(ids)),dtype=int)
        for c,cl in enumerate(ids):
            # all rows of the current class lie in one former class
            which=set(cl)
            for j,g in enumerate(st.rows):
                if g[0] in which:parts[:,c]+=U[:,j]
        ok&=np.fromiter((table.get(tuple(row),ceiling+1)<=ceiling for row in parts.tolist()),bool,len(U))
    return ok
def candidates(st,U,geom,ok,grp,pref):
    n=st.nb;stab=grp
    for y in pref:
        b=sum(t<<i for i,t in enumerate(y[:n]));stab=stab[stab[:,b]==b]
    mins=stab.min(axis=0);seen=set()
    ids=np.flatnonzero(ok&((32-st.p)*geom.rad>=geom.codim*geom.den))
    for i in sorted(ids,key=lambda j:-int(geom.rad[j])):
        u=U[i];b=sum(int(t)<<j for j,t in enumerate(u[:n]));k=(int(mins[b]),*map(int,u[n:]))
        if k in seen:continue
        seen.add(k);yield i
def main(j,limit,action):
    start=time.monotonic();g=list(all_graphs(5))[j];grp=autos(g,nbad(g));out=Path(f'deep-{j}.jsonl');cached={};cnt=Counter();masker=Masks(g,j)
    if out.exists():
        for k in out.read_text().splitlines():
            pr,co=json.loads(k);cached[tuple(map(tuple,pr))]=co
    stream=out.open('a') if action=='build'else None
    def proven(A,b,c):
        if c=='empty':assert not A.shape[1]
        else:check(A,b,c)
    def visit(pref,hist):
        if action=='build' and pref in cached:return False
        if time.monotonic()-start>=limit:raise TimeoutError
        st=Lift(g,pref);U=st.patterns();U=U[masker.apply(st,U)];geom=Geometry(st,U);v=geom.screen();v&=active_hist(st,U,hist);A,b,_=st.system(U);cut=Cuts(A,b);cnt[len(pref)]+=1
        if action=='verify':
            saved=cached[pref]
            if saved[0]=='base':proven(A[:,v],b,saved[1]);return False
        elif (c:=cut.local(v,b))is not None:
            co=['base',c];stream.write(json.dumps([pref,co],separators=(',',':'))+'\n');stream.flush();return False
        if geom.codim==0:
            print('FULL-RANK FRONTIER',j,pref,'surviving',v.sum(),flush=True);return True
        tags={};old=dict(saved[1])if action=='verify'else {}
        table={tuple(u):int(z)for u,z in zip(U.tolist(),geom.rad)}
        for i in candidates(st,U,geom,v,grp,pref):
            col=st.column(U[i]);key=''.join(map(str,col));r=geom.rad[i]
            other=v&(geom.rad<=r)
            if geom.codim<=3:other&=relation3(geom,i)
            bb=b-A[:,i]
            if action=='verify' and key in old:
                proven(A[:,other],bb,old[key]);tags[key]=old[key];continue
            if action=='build' and (c:=cut.local(other,bb))is not None:
                tags[key]=c;continue
            if visit(pref+(col,),hist+[(st.rows,r,table)]):return True
        if action=='verify':assert set(old)==set(tags)
        else:
            co=['children',list(tags.items())];stream.write(json.dumps([pref,co],separators=(',',':'))+'\n');stream.flush()
        return False
    try:r=visit((),[])
    except TimeoutError:r='TIME'
    print('greedy',j,action,r,dict(cnt),round(time.monotonic()-start,1),flush=True)
if __name__=='__main__':
 for j in map(int,sys.argv[3:]):main(j,int(sys.argv[2]),sys.argv[1])

