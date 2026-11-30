"""Condition on one triple-intersection of ordinary word supports; check all its integral values."""
from cell32 import ordinary,Cuts,check
from itertools import combinations
from functools import lru_cache
import numpy as np
def sizes(n,G,i,j,k):
 a,b,c=G[i,i],G[j,j],G[k,k];s,t,u=G[i,j],G[i,k],G[j,k]
 for h in range(max(0,s+t-a,s+u-b,t+u-c),1+min(s,t,u,n-a-b-c+s+t+u)):
    yield tuple(map(int,(n-a-b-c+s+t+u-h,a-s-t+h,b-s-u+h,s-h,c-t-u+h,t-h,u-h,h)))
@lru_cache(maxsize=120000)
def distrib(sz,n,a,b,c):
 # prefix intersection sizes 110,101,011 and 111 determine the eight cells.
 out=[]
 for h in range(min(sz[7],a,b,c)+1):
  for s in range(max(0,a-h-sz[1]-sz[5],b-h-sz[2]-sz[6]),min(a-h,b-h,sz[3])+1):
   for t in range(max(0,a-s-h-sz[1],c-h-sz[4]-sz[6]),min(a-s-h,c-h,sz[5])+1):
    for u in range(max(0,b-s-h-sz[2],c-t-h-sz[4]),min(b-s-h,c-t-h,sz[6])+1):
        A=a-s-t-h;B=b-s-u-h;C=c-t-u-h;D=n-A-B-C-s-t-u-h
        if 0<=A<=sz[1]and 0<=B<=sz[2]and 0<=C<=sz[4]and 0<=D<=sz[0]:out.append((D,A,B,s,C,t,u,h))
 return out
def test(f,bas,PT,ats,ts,A,b,mode,old=None):
 G,U,w=ordinary(f,bas,PT,ats,ts);n0=26-f.n;k=len(bas)
 trip=min(combinations(range(k),3),key=lambda q:(len(list(sizes(n0,G,*q))),sum(max(x) for x in sizes(n0,G,*q)),q))
 groups=list(sizes(n0,G,*trip));combined=np.r_[ats,bas];bound=len(ats);cs=f.cs[combined];Xm=f.U[combined,:f.n]
 pars=np.column_stack((np.r_[w,G.diagonal()],np.vstack([U,G])[:,trip]));inds,rev=np.unique(pars,axis=0,return_inverse=True)
 certs=[]
 for no,sz in enumerate(groups):
    records=[distrib(sz,*map(int,p))for p in inds];ix=[];vs=[]
    for i,u in enumerate(rev):
        rr=records[u]
        if rr:ix.extend([i]*len(rr));vs.extend(rr)
    if not ix:
        cert='empty'
        if mode=='verify':assert old[no]=='empty'
        certs.append(cert);continue
    ix=np.asarray(ix,int);V=np.array(vs,int);normal=ix<bound;bb0=np.zeros((A.shape[0],len(ix)),int);bb0[:,normal]=A[:,ix[normal]]
    prev=np.zeros((k,len(ix)),int);prev[ix[~normal]-bound,np.flatnonzero(~normal)]=1
    ma=[np.ones((1,len(ix)),int),bb0,prev];rhs=[[32],b,np.ones(k,int)]
    for l,z in enumerate(sz):
        if not z:continue
        v=V[:,l];ma.extend((v[None,:]*np.array([1-cs[ix],cs[ix]]),v[None,:]*Xm[ix].T,(v*(v-1)//2)[None,:]))
        rhs.extend(([5*z,8*z],[5*z]*f.n,[5*z*(z-1)//2]))
        for j in range(l):
            if sz[j]:ma.append((v*V[:,j])[None,:]);rhs.append([5*z*sz[j]])
    M=np.vstack(ma);h=np.concatenate(rhs)
    if mode=='verify':cert=old[no];check(M,h,cert)
    else:
        cert=Cuts(M,h).local(np.ones(len(ix),bool),h)
        if cert is None:return None
    certs.append(cert)
 if mode=='verify':assert certs==old
 return certs

