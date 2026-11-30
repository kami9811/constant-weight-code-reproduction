"""Maximal pivot search with exact pair arithmetic and the conditional Gram equations."""
from deepgreedy import active_hist,candidates
from deepmask import *
from edge32 import Edges
from fastlocal import Cuts
from cap32 import bounded,validatebox,capacities,pair_caps
from native_patterns import patterns
import fcntl
def tree(j,seconds,action,special=-1):
    begin=time.monotonic();g=list(all_graphs(5))[j];grp=autos(g,nbad(g));masker=Masks(g,j);allowed=None;tag=str(j)
    if special>=0:
        assert j==0;case,_=json.loads(Path('matching-ternary.json').read_text())[special];tag=f'0m{special}';allowed=np.zeros(2048,bool);allowed[case]=True
        ar=np.asarray(case,int);image=grp[:,ar%1024]+1024*(ar//1024);grp=grp[np.all(allowed[image],axis=1)]
    loc=Path(f'box-{tag}.jsonl');lock=Path(f'box-{tag}.lock').open('a');fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    C={};cnt=Counter()
    if loc.exists():
        for l in loc.open():
            pref,q=json.loads(l);C[tuple(map(tuple,pref))]=q
    if action=='build' and ()in C:return 'ALREADY'
    stream=loc.open('a')if action=='build'else None
    def store0(pref,q):
        if stream:stream.write(json.dumps([pref,q],separators=(',',':'))+'\n');stream.flush()
        return False
    def verify(A,b,mask,q):
        if q=='empty':assert not mask.any()
        else:check(A[:,mask],b,q)
    def go(pref,hist):
        if action=='build' and pref in C:return False
        if time.monotonic()-begin>=seconds:raise TimeoutError
        st=Lift(g,pref);U=patterns(st)
        if allowed is not None:U=U[allowed[(U.sum(axis=1)-10)*1024+U[:,:10]@(1<<np.arange(10))]]
        if pref:U=dualcols(st,U)
        gx=Geometry(st,U);U=U[gx.screen()];U=U[active_hist(st,U,hist)];U=U[masker.apply(st,U)]
        ge=Geometry(st,U);v=ge.screen();A,b,_=st.system(U);cut=Cuts(A,b);cap=capacities(st,U);cnt[len(pref)]+=1
        if action=='verify':
            saved=C[pref]
            if saved[0]=='base':verify(A,b,v,saved[1]);return False
            if saved[0]=='box':validatebox(A[:,v],b,cap[v],saved[1]);return False
        elif (q:=cut.local(v,b))is not None:return store0(pref,['base',q])
        if action=='build' and (q:=bounded(A[:,v],b,cap[v]))is not None:return store0(pref,['box',q])
        if ge.codim==0:
            print('FRONTIER',tag,repr(pref),'size',len(U),flush=True);return True
        ed=Edges(ge,masker);tags={};old=dict(saved[1])if action=='verify'else {}
        table={tuple(u):int(z)for u,z in zip(U.tolist(),ge.rad)}
        def upper(i,ii,rel):
            idxs=[];ls=[]
            for ell in range(1,7):
                jj=ii[rel&(1<<ell)!=0];idxs.extend(jj);ls.extend([ell]*len(jj))
            return pair_caps(st,U,cap,i,np.asarray(idxs,int),np.asarray(ls,int))
        for i in candidates(st,U,ge,v,grp,pref):
            col=st.column(U[i]);key=''.join(map(str,col));r=ge.rad[i];other=v&(ge.rad<=r);ii,rel=ed.pairs(i,other);other=other.copy();other[ii]=rel!=0;bb=b-A[:,i]
            if action=='verify' and key in old:
                typ,cert=old[key]
                if typ=='b':verify(A,bb,other,cert)
                else:
                    Q,h=ed.conditional(i,ii,rel,A,b)
                    if typ=='ub':validatebox(Q,h,upper(i,ii,rel),cert)
                    else:verify(Q,h,np.ones(Q.shape[1],bool),cert)
                tags[key]=old[key];continue
            if action=='build':
                co=cut.prepare(other,bb)
                if co is not False and co is not None:tags[key]=('b',co);continue
                # A reusable base dual is inexpensive when many neighbors share masks.
                if ge.codim<=2:
                    co=cut.local(other,bb)
                    if co is not None:tags[key]=('b',co);continue
                Q,h=ed.conditional(i,ii,rel,A,b);cm=Cuts(Q,h);co=cm.local(np.ones(Q.shape[1],bool),h)
                if co is not None:tags[key]=('c',co);continue
                co=bounded(Q,h,upper(i,ii,rel))
                if co is not None:tags[key]=('ub',co);continue
            if go(pref+(col,),hist+[(st.rows,r,table)]):return True
        if action=='verify':assert set(old)==set(tags)
        return store0(pref,['children',list(tags.items())])
    try:ans=go((),[])
    except TimeoutError:ans='TIME'
    print('cone',tag,action,ans,dict(cnt),round(time.monotonic()-begin,1),flush=True);return ans
if __name__=='__main__':
 for js in sys.argv[3:]:
    v=js.split('m')
    try:tree(int(v[0]),int(sys.argv[2]),sys.argv[1],int(v[1])if len(v)>1 else -1)
    except BlockingIOError:print('busy',js,flush=True)

