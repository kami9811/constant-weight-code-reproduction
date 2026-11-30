"""Consume adaptive Farkas trees without calling any feasibility solver."""
from exact_adaptive import Exact, nbad, autos, split
import os
if os.environ.get("SLOW_FRACTION_REPLAY"):
    from exact_orbits import Exact
from star_cert import check
from collections import Counter
from pathlib import Path
import json,sys
def replay(path):
    g,leaves=json.loads(path.read_text());g=tuple(map(tuple,g))
    D={tuple(map(tuple,p)):w for p,w in leaves};nb=nbad(g);group=autos(g,nb);stats=Counter()
    def visit(pref):
        st=Exact(g,pref);U=st.patterns();w=D.pop(pref,None)
        if w is None or w[0]:U=st.leverage(U)
        if w is not None:
            if w[1]=='empty':assert not len(U)
            else:
                A,b,_=st.system(U);check(A,b,w[1])
            stats['leaves']+=1;return
        assert len(U)
        stab=group
        for y in pref:
            m=sum(t<<j for j,t in enumerate(y[:nb]));stab=stab[stab[:,m]==m]
        keys=stab.min(axis=0);seen=set();pats,rule=split(st,U)
        for u in pats:
            m=sum(int(t)<<j for j,t in enumerate(u[:nb]));key=(int(keys[m]),*map(int,u[nb:]))
            if key in seen:continue
            seen.add(key);visit(pref+(st.column(u),))
        stats['internal']+=1
    visit(());assert not D;print(path.name,dict(stats),flush=True)
if __name__=='__main__':
    for s in sys.argv[1:]:replay(Path(s))
