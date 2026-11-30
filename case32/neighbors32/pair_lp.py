"""Pair consistency of conditional column first/second moments, including row automorphisms."""
from pathlib import Path
import sys,os,time
from collections import defaultdict,Counter
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parent.parent));from cp32 import *
from scipy.sparse import coo_matrix

def autos(G,n):
    adj=np.zeros((n,n),dtype=int).tolist()
    for i,j in G:adj[i][j]+=1;adj[j][i]+=1
    ties=[sorted(r) for r in adj]
    def permutations(taken):
        i=len(taken)
        if i==n:yield taken;return
        for j in range(n):
            if j not in taken and ties[i]==ties[j] and all(adj[i][p]==adj[j][q] for p,q in enumerate(taken)):
                yield from permutations(taken+[j])
    res=[];m=np.arange(1<<n,dtype=np.int32)
    for p in permutations([]):
        x=np.zeros_like(m)
        for i in range(n):x|=((m>>i)&1)<<p[i]
        res.append(x)
    return np.array(res)

def prepare(g):
    start=time.perf_counter();base=State(g);nb=base.nb;ar=autos(g,nb);reps=ar.min(axis=0);fix=ar.argmin(axis=0);M=[0]*0
    stabs={t:ar[ar[:,t]==t].min(axis=0) for t in sorted(set(reps))}
    def tag(mask,wt):return int(reps[mask]),wt
    def canon(t,u):
        b,w=t;a,h=u;r=int(reps[b]);a=int(ar[fix[b],a]);return (r,w,int(stabs[r][a]),h)
    def pairkey(t,u,l):return (min(canon(t,u),canon(u,t)),l)
    U=base.patterns();A,b,names=base.system(U);globalx=defaultdict(list)
    for j,u in enumerate(U):globalx[tag(sum(int(z)<<i for i,z in enumerate(u[:nb])),int(u.sum()))].append(j)
    tlist=sorted(globalx);pidx={t:i for i,t in enumerate(tlist)};rows=[];cols=[];dat=[];rhs=[];dims=len(tlist);allpair=defaultdict(list);start_eq=len(b)
    def add(i,j,z):
        if z:rows.append(i);cols.append(j);dat.append(z)
    for i,z in enumerate(b):rhs.append(int(z))
    for t,js in globalx.items():
        col=A[:,js].mean(axis=1)
        for i,z in enumerate(col):add(i,pidx[t],z)
    for it,t in enumerate(tlist):
        ma,w=t;sz=w-ma.bit_count();anchor=[ma>>i&1 for i in range(nb)]+[1]*sz+[0]*(26-nb-sz)
        st=State(g,[anchor]);V=st.patterns();
        if not len(V):add(len(rhs),it,1);rhs.append(0);continue
        R,rb,_=st.system(V);groups=defaultdict(list)
        for j,u in enumerate(V):
            b2=sum(int(z)<<i for i,z in enumerate(u[:nb]));w2=int(u.sum());u_t=tag(b2,w2)
            if u_t not in globalx:continue
            l=sum(int(u[i]) for i in range(nb,len(u)) if st.types[i][0]);groups[pairkey(t,(b2,w2),l)].append(j)
        offset=len(rhs);rhs.extend([0]*len(rb));
        for i,z in enumerate(rb):add(offset+i,it,-int(z))
        for key,js in groups.items():
            vals=R[:,js].mean(axis=1);nz=np.flatnonzero(vals);allpair[key].append((it,list(zip(map(int,nz+offset),vals[nz]))))
    total=0;miss=0
    for (key,l),parts in allpair.items():
        ma,w,b2,w2=key;left=tag(ma,w);right=tag(b2,w2)
        if len(parts)!=(1 if left==right else 2):miss+=1;continue
        # Conditional coefficients are orbit averages for a fixed representative anchor;
        # Y counts *all ordered pairs* in this oriented orbit. If the root types
        # agree but the directed orbit differs under reversal, both orientations
        # sit in one variable, each with half the combined mass.
        ix=dims+total;total+=1
        for it,p in parts:
            for r,v in p:add(r,ix,v)
    M=coo_matrix((dat,(rows,cols)),shape=(len(rhs),dims+total)).tocsr();x=linprog(np.zeros(dims+total),A_eq=M,b_eq=rhs,bounds=(0,None),method='highs',options={'time_limit':180})
    return x.status, (len(ar),dims,total,miss,M.shape,M.nnz),round(time.perf_counter()-start,2),x.message
if __name__=='__main__':
    e=int(sys.argv[1]);G=list(all_graphs(e));lo=int(sys.argv[2]) if len(sys.argv)>2 else 0;hi=int(sys.argv[3]) if len(sys.argv)>3 else len(G)
    for j,g in enumerate(G[lo:hi],lo):
        if any(all(k in edge for edge in g) for k in range(2*e)):continue
        print(j,g,prepare(g),flush=True)
