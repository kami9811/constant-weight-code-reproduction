"""Turn one nonsingular 5-column prefix into an exact orthogonal-frame instance."""
from deepmask import Masks
from geometry32 import Geometry,gram
from pairproof import *
from flint import fmpz_mat
import struct,ast
def setup(j,pref):
    st=Lift(list(all_graphs(5))[j],pref);masker=Masks(st.edges,j);U=st.patterns();geo=Geometry(st,U);U=U[geo.screen()];assert geo.codim==0;print('pre',j,len(U),flush=True)
    U=U[masker.apply(st,U)];print('spectrum',j,len(U),flush=True)
    for p in range(5):
        ancestor=Lift(st.edges,pref[:p]);gu=ancestor.patterns();gg=Geometry(ancestor,gu);live=gg.screen()
        lookup={tuple(u):int(z)for u,z,v in zip(gu.tolist(),gg.rad,live)if v}
        cur=tuple(sum(pref[p][k]for k in ids)for ids in ancestor.rows);cap=lookup[cur]
        parts=np.zeros((len(U),len(ancestor.rows)),int)
        for h,ids in enumerate(ancestor.rows):
            gs=[k for k,s in enumerate(st.rows)if s[0]in ids]
            parts[:,h]=U[:,gs].sum(axis=1)
        U=U[np.fromiter((lookup.get(tuple(q),cap+1)<=cap for q in parts.tolist()),bool,len(U))]
    print('final',j,len(U),flush=True)
    A,b,_=st.system(U)
    if local(A,b)is not None:
        print('PREFIX REJECTED BY MOMENTS',j,flush=True);return
    pats=[]
    @lru_cache(None)
    def masks(cl,k):
        return [sum(1<<i for i in sub)for sub in itertools.combinations(cl,k)]
    for pat in U:
        for ss in itertools.product(*(masks(tuple(cl),int(q))for cl,q in zip(st.rows,pat))):pats.append(sum(ss))
    Z,D=fmpz_mat(gram(st).tolist()).inv().numer_denom();D=int(D)
    root=Path(f'frame-{j}.bin');Q=np.asarray(Z.tolist(),np.int64);W=np.asarray(pats,np.uint32)
    with root.open('wb')as f:
        f.write(struct.pack('<IIq',len(W),len(st.rows),D));f.write(Q.tobytes())
        f.write(gram(st).astype(np.int32).tobytes());f.write(np.array([sum(1<<k for k in r)for r in st.rows],np.uint32).tobytes());f.write(W.tobytes())
    print('export',j,len(W),flush=True)
def main():
 for arg in sys.argv[1:]:
    seen=set()
    for line in Path(arg).read_text().splitlines():
        if line.startswith('FULL-RANK FRONTIER'):
            j=int(line.split()[2]);p=ast.literal_eval(line.split(f'FRONTIER {j} ')[1].split(' surviving')[0])
            if j not in seen:setup(j,p);seen.add(j)
if __name__=='__main__':main()

