"""A small next-column branch using integral first and second moments of partial incidence counts."""
from branch32 import *
from pair_lp import autos
import argparse

def split(st,U):
    L=32-st.p; q=len(st.rows);B=st.B
    active=np.ones(len(U),bool); known=[]; tests=[];count=st.counts
    for c,n in st.cols.items():
        if n:tests.append((U.sum(axis=1)==c,['c',c]))
    choices={tuple(range(q))}
    for i in range(q):
        for j in range(i+1):
            choices.add(tuple({i,j}));choices.add(tuple(h for h in range(q)if h not in (i,j)))
    for t,inds in st.goodcells.items():choices.add(tuple(inds))
    for bit in range(st.p):
        for val in (0,1):choices.add(tuple(i for i,t in enumerate(st.types)if t[bit]==val))
    for inds in sorted(choices):
        if not inds:continue
        V=U[:,inds].sum(axis=1);s=int(B[0,1+np.asarray(inds)].sum());ss=int(B[1+np.array(inds)[:,None],1+np.array(inds)[None,:]].sum());m=s//L;ex=ss-(2*m+1)*s+m*(m+1)*L
        if ex==0:
            active&=(V==m)|(V==m+1)
            if s-m*L>0:tests.append((V==m+1,['top',inds,m+1]))
            if s-m*L<L:tests.append((V==m,['base',inds,m]))
        elif ex>0:tests.append(((V!=m)&(V!=m+1),['exc',inds,m]))
        else: return U[:0],['negative',inds,ex]
        for h in (m-1,m,m+1,m+2):
            if ss-2*h*s+h*h*L<L:tests.append((V==h,['at',inds,h]))
        if s:tests.append((V>0,['nonzero',inds]))
    rule,ix=min(((lab,np.flatnonzero(active&flags))for flags,lab in tests),key=lambda pair:len(pair[1]))
    return U[ix],rule

def trial(g,depth,limit=30000):
    stats=Counter();seen={};steps=0;nb=nbad(g);act=autos(g,nb)
    def visit(pref):
        nonlocal steps
        if steps>=limit:return None
        steps+=1;st=State(g,pref);ok,U,r=st.test();stats[len(pref),'total']+=1;stats[len(pref),'feasible']+=ok
        if not ok:return False
        if len(pref)==depth:return True
        pats,rule=split(st,U)
        stab=act
        for y in pref:
            m=sum(int(t)<<i for i,t in enumerate(y[:nb]));stab=stab[stab[:,m]==m]
        mins=stab.min(axis=0);used=set()
        for pat in pats:
            m=sum(int(t)<<i for i,t in enumerate(pat[:nb]));key=(int(mins[m]),*pat[nb:]);
            if key in used:continue
            used.add(key)
            a=visit(pref+(st.column(pat),))
            if a is not False:return a
        return False
    ans=visit(());return ans,dict(stats),steps
if __name__=='__main__':
    e,depth=map(int,sys.argv[1:3]);start=int(sys.argv[3]) if len(sys.argv)>3 else 0
    for j,G in enumerate(all_graphs(e)):
        if j<start or (len(sys.argv)>4 and j>int(sys.argv[4])) or any(all(i in p for p in G)for i in range(2*e)):continue
        print(j,G,trial(G,depth),flush=True)
