import sys,os,math,json
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent));from cp32 import *
from exact_math import pivots_if_psd, inverse
from star_cert import certify
from pair_lp import autos
from adaptive import split
class Exact(State):
 from candidate32 import patterns
 from leverage32 import leverage

def solve(st):
    U=st.patterns()
    for phase in (1,):
        if phase:U=st.leverage(U)
        if not len(U):return False,U,[phase,'empty']
        A,b,_=st.system(U);r=linprog(np.zeros(len(U)),A_eq=A,b_eq=b,bounds=(0,None),method='highs');
        if r.status==2:return False,U,[phase,certify(A,b)]
        assert r.success,r.message
    return True,U,None

def path_search(g,depth):
    stats=Counter();certs=[];nb=nbad(g);act=autos(g,nb)
    def visit(pref):
        st=Exact(g,pref);ok,U,w=solve(st);stats[len(pref),'total']+=1;stats[len(pref),'feasible']+=ok
        if w is not None:certs.append([pref,w]);return False
        if len(pref)==depth:return True
        c=min((st.cols[c],c) for c in st.cats)[1]
        stab=act
        for y in pref:
            m=sum(int(t)<<i for i,t in enumerate(y[:nb]));stab=stab[stab[:,m]==m]
        mins=stab.min(axis=0)
        pats,rule=split(st,U);used=set()
        for pat in pats:
            m=sum(int(t)<<i for i,t in enumerate(pat[:nb]));key=(int(mins[m]),*pat[nb:]);
            if key in used:continue
            used.add(key)
            if visit(pref+(st.column(pat),)):return True
        return False
    ans=visit(());return ans,dict(stats),certs
if __name__=='__main__':
    e,depth,idx=map(int,sys.argv[1:4]);graphs=list(all_graphs(e));G=graphs[idx];ans,counts,rows=path_search(G,depth)
    print(e,idx,G,ans,counts,len(rows),flush=True)
    if not ans:Path(__file__).resolve().with_name(f'adaptive-cert-{e}-{idx}.json').write_text(json.dumps([G,rows],separators=(',',':')))
