"""Read low-defect search certificates without invoking an optimizer or numerical rank tests."""
from exact_orbits import Exact, autos, nbad, np, Path, json, all_graphs
from star_cert import check
from collections import Counter

def exact_state(g,pref):
    # Initialization in State builds the small B and row classes. Its optional
    # floating spectral outputs are unused by both Exact.patterns and Exact.leverage.
    return Exact(g,pref)

def replay(path,canon):
    g,rows=json.loads(path.read_text());g=tuple(map(tuple,g));D={tuple(map(tuple,p)):w for p,w in rows};nb=nbad(g);ac=autos(g,nb);stats=Counter()
    def visit(pref):
        st=exact_state(g,pref);U=st.patterns();w=D.pop(pref,None)
        if w is None or w[0]:U=st.leverage(U)
        if w is not None:
            if w[1]=='empty':assert not len(U)
            else:
                A,b,_=st.system(U);check(A,b,w[1]);
            stats['proved leaves']+=1;return
        assert len(U);c=min((st.cols[c],c) for c in st.cats)[1]
        filt=ac
        for y in pref:
            m=sum(int(t)<<i for i,t in enumerate(y[:nb]));filt=filt[filt[:,m]==m]
        minima=filt.min(axis=0) if canon else np.arange(1<<nb)
        branch=0
        for u in U[U.sum(axis=1)==c]:
            m=sum(int(t)<<i for i,t in enumerate(u[:nb]));
            if minima[m]!=m:continue
            branch+=1;visit(pref+(st.column(u),))
        stats['covered interior']+=1
    visit(());assert not D;return dict(stats)
if __name__=='__main__':
    here=Path(__file__).resolve().parent;print('E=2',replay(here/'cert-2-0.json',False),flush=True)
    files=[]
    for j,g in enumerate(all_graphs(3)):
        if not any(all(x in e for e in g) for x in range(6)):files.append(here/f'canonical-cert-3-{j}.json')
    for f in files:print(f.name,replay(f,True),flush=True)
