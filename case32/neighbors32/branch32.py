import sys,os
from pathlib import Path
from collections import Counter
sys.path.insert(0,str(Path(__file__).resolve().parent.parent));from cp32 import *

def path_search(g,depth):
    found=Counter()
    def visit(pref):
        st=State(g,pref);ok,U,r=st.test();found[len(pref),'total']+=1;found[len(pref),'feasible']+=ok
        if not ok or len(pref)==depth:return ok
        choices=[(sum(st.cols[c] for _ in [0]),c) for c in st.cats]
        c=min(choices)[1];pats=U[U.sum(axis=1)==c]
        for pat in pats:
            child=st.column(pat)
            if visit(pref+(child,)):return True
        return False
    ans=visit(());return ans,dict(found)
if __name__=='__main__':
    m,depth=map(int,sys.argv[1:3]);
    for G in all_graphs(m):
        if any(all(i in e for e in G)for i in range(2*m)):continue
        print(G,path_search(G,depth),flush=True)
