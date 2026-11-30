import sys,os,math,json
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent));from cp32 import *
from exact_math import pivots_if_psd, inverse
from star_cert import certify
from pair_lp import autos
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
    group=self.B.tolist(); J=pivots_if_psd(group)
    if J is None:return U[:0]
    inv=inverse([[group[i][j] for j in J] for i in J]);D=math.lcm(*(x.denominator for r in inv for x in r));T=np.asarray([[int(D*x) for x in row] for row in inv],dtype=object)
    Y=np.column_stack([np.ones(len(U),dtype=np.int64),U]).astype(object); P=Y[:,J]@T; good=np.ones(len(U),dtype=bool)
    for j in set(range(len(group)))-set(J):good&=P@np.asarray([group[i][j] for i in J],dtype=object)==D*Y[:,j]
    C=math.lcm(*self.counts);extra=sum(u*(n-u)*(C//n) for u,n in zip(U.astype(object).T,self.counts));good&=8*C*(P*Y[:,J]).sum(axis=1)+D*extra<=8*C*D
    return U[good]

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
        for pat in U[U.sum(axis=1)==c]:
            m=sum(int(t)<<i for i,t in enumerate(pat[:nb]))
            if mins[m]!=m:continue
            if visit(pref+(st.column(pat),)):return True
        return False
    ans=visit(());return ans,dict(stats),certs
if __name__=='__main__':
    e,depth,idx=map(int,sys.argv[1:4]);graphs=list(all_graphs(e));G=graphs[idx];ans,counts,rows=path_search(G,depth)
    print(e,idx,G,ans,counts,len(rows),flush=True)
    if not ans:Path(__file__).resolve().with_name(f'canonical-cert-{e}-{idx}.json').write_text(json.dumps([G,rows],separators=(',',':')))
