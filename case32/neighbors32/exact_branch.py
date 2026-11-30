import sys,os,math,json
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent));from cp32 import *
from exact_math import integer_quadratic
from star_cert import certify
class Exact(State):
 def patterns(self):
    pats=[];nb=self.nb
    for b in itertools.product((0,1),repeat=nb):
        cut=Counter((self.types[i],b[i]) for i,j in self.edges if self.types[i]==self.types[j] and b[i]==b[j]);
        for c in self.cats:
            for sizes in bounded_vectors(c-sum(b),self.counts[nb:]):
                v=b+sizes
                if all(subcode_ok(self.p+1,sum(t)+a,sum(v[i] for i in ids) if a else sum(self.counts[i]-v[i] for i in ids),cut[t,a]) for t,ids in self.goodcells.items() for a in (0,1)):
                    pats.append(v)
    return np.asarray(pats,dtype=np.int64).reshape(-1,len(self.rows))
 def leverage(self,U):
    try:form=integer_quadratic(self.B.tolist())
    except ValueError:return U[:0]
    diag=self.counts;good=[]
    for v in U.tolist():
        a=form([1]+v)
        if a is not None and 8*a+sum(F(w*(n-w),n) for w,n in zip(v,diag))<=8:good.append(v)
    return np.asarray(good,dtype=np.int64).reshape(-1,len(self.rows))

def solve(st):
    U=st.patterns()
    for phase in (0,1):
        if phase:U=st.leverage(U)
        if not len(U):return False,U,[phase,'empty']
        A,b,_=st.system(U);r=linprog(np.zeros(len(U)),A_eq=A,b_eq=b,bounds=(0,None),method='highs');
        if r.status==2:return False,U,[phase,certify(A,b)]
        assert r.success,r.message
    return True,U,None

def path_search(g,depth):
    stats=Counter();certs=[]
    def visit(pref):
        st=Exact(g,pref);ok,U,w=solve(st);stats[len(pref),'total']+=1;stats[len(pref),'feasible']+=ok
        if w is not None:certs.append([pref,w]);return False
        if len(pref)==depth:return True
        c=min((st.cols[c],c) for c in st.cats)[1]
        for pat in U[U.sum(axis=1)==c]:
            if visit(pref+(st.column(pat),)):return True
        return False
    ans=visit(());return ans,dict(stats),certs
if __name__=='__main__':
    e,depth,idx=map(int,sys.argv[1:4]);graphs=list(all_graphs(e));G=graphs[idx];ans,counts,rows=path_search(G,depth)
    print(e,idx,G,ans,counts,len(rows),flush=True)
    if not ans:Path(__file__).resolve().with_name(f'cert-{e}-{idx}.json').write_text(json.dumps([G,rows],separators=(',',':')))
