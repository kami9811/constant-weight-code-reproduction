"""Enumerate mandatory ternary saturations for the five disjoint unit-defect pairs."""
from localrank import *
from deepmask import *
from arith32 import gram
from fastlocal import Cuts
def setup(action):
 proof=Path('matching-ternary-farkas.json');stored=json.loads(proof.read_text())if action=='verify'else {};used=set()
 g=list(all_graphs(5))[0];st=Lift(g);U=st.patterns();bits=U[:,:10]@(1<<np.arange(10));cs=U.sum(axis=1)-10;G=autos(g,10)
 Y=np.array([[1,*st.column(u)]for u in U],np.int64);A,b,_=st.system(U);M=Masks(g,0);live=M.apply(st,U)
 out={};stats=Counter();xp=cs*1024+bits;root=gram(st)
 def recurse(K,V,ok,path,grp):
    r,w=fspace(K,32,3)
    if len(r)<=w:
        key=tuple(sorted(map(int,xp[ok])));out[key]=path;stats['terminal']+=1;return
    seen=set()
    for ln in lines(r,3):
        nxt,ix,z=extend(K,ln,3)
        if nxt is None:continue
        vv=V@z;keep=ok&(vv%3==0);u=xp[keep]
        if not len(u):continue
        # Canonicalise the set of permissible masks under the current surviving symmetry.
        sp=u//1024;mm=u%1024;S=np.zeros(2048,bool);S[u]=True
        if any(S.tobytes()==x for x in seen):continue
        orbit=grp[:,mm]+1024*sp
        for arr in orbit:
            B=np.zeros(2048,bool);B[arr]=True;seen.add(B.tobytes())
        stab=grp[np.all(S[orbit],axis=1)]
        if not len(stab):raise AssertionError
        key=','.join(map(str,sorted(map(int,u))))
        if action=='build':
            cert=Cuts(A,b).local(keep,b)
            if cert is not None:stored[key]=cert
        else:
            cert=stored.get(key)
            if cert is not None:
                from star_cert import check
                if cert=='empty':assert not keep.any()
                else:check(A[:,keep],b,cert)
                used.add(key)
        if cert is not None:stats['lp']+=1;continue
        V2=V.copy();V2[:,ix]=vv//3
        recurse(nxt,V2,keep,path+[list(map(int,z))],stab)
 recurse(root,Y,live,[],G)
 if action=='build':proof.write_text(json.dumps(stored,separators=(',',':')))
 else:assert used==set(stored)
 return out,stats
if __name__=='__main__':
 s,c=setup(sys.argv[1]);print(c,[(len(k),len(v))for k,v in s.items()],flush=True)
 assert json.dumps([[k,v]for k,v in s.items()],separators=(',',':'))==Path('matching-ternary.json').read_text()

