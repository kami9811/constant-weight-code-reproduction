"""Necessary ordinary-row incidence tables, without enumerating individual words."""
from itertools import product
from functools import lru_cache
import numpy as np
from fastlocal import Cuts
from star_cert import check
from math import comb
@lru_cache(None)
def coefficients(k):
    return np.array(list(product((-1,0,1),repeat=k)),dtype=np.int64)
def ordinary(self,bas,PT,atoms,T):
 k=len(bas);B=self.U[bas,:self.n];C=self.cs[bas];X=self.U[atoms,:self.n];D=self.cs[atoms]
 G=np.array(PT,int)+4-(1-C)[:,None]*(1-C)[None,:]+7*np.eye(k,dtype=int)-B@B.T
 U=np.asarray(T,int)+4-(1-D)[:,None]*(1-C)[None,:]-X@B.T
 w=self.U[atoms,-1];return G,U,w
def hypermetrics(self,bas,PT,atoms,T):
    if len(bas)<2:return np.ones(len(atoms),bool)
    G,U,w=ordinary(self,bas,PT,atoms,T);n0=26-self.n;C=coefficients(len(bas))
    s0=C@np.diag(G);s2=(C@G*C).sum(axis=1)
    # Sum over all ordinary words of (v-a)(v-a-1), for integral v.
    L=s0[:,None]+w[None,:];a=L//n0
    V=s2[:,None]+w[None,:]+2*C@U.T-(2*a+1)*L+n0*a*(a+1)
    return (V>=0).all(axis=0)
def table(self,bas,PT,atoms,T,A,b,ij,cert=None):
    i,j=ij;k=len(bas);n0=26-self.n;G,U,w=ordinary(self,bas,PT,atoms,T);diag=G.diagonal();z=G[i,j]
    size=np.array([n0-diag[i]-diag[j]+z,diag[i]-z,diag[j]-z,z])
    assert min(size)>=0
    ats=np.r_[atoms,bas];C=self.cs[ats];X=self.U[ats,:self.n]
    tot=np.r_[w,diag];h1=np.r_[U[:,i],G[i]];h2=np.r_[U[:,j],G[j]];zero=tot-h1-h2
    lo=np.maximum.reduce([np.zeros(len(ats),int),-zero,h1-size[1],h2-size[2]])
    hi=np.minimum.reduce([np.full(len(ats),size[3]),size[0]-zero,h1,h2])
    ix=[];vals=[]
    for z in range(size[3]+1):
        idx=np.flatnonzero((lo<=z)&(z<=hi))
        if len(idx):ix.append(idx);vals.append(np.stack([zero[idx]+z,h1[idx]-z,h2[idx]-z,np.full(len(idx),z)],axis=1))
    if not ix:return 'empty'
    idx=np.concatenate(ix);V=np.vstack(vals);old=idx<len(atoms);pids=idx[~old]-len(atoms);ia=idx[old]
    # Previous output columns with unknown cells are included as distinguished
    # singleton bins. Their root moments are retained exactly.
    eq=np.zeros((A.shape[0],len(idx)),np.int64);eq[:,old]=A[:,ia]
    pq=np.zeros((k,len(idx)),np.int64);pq[pids,np.flatnonzero(~old)]=1
    AA=[np.ones((1,len(idx)),int),eq,pq];bb=[np.array([32]),b,np.ones(k,int)]
    for l,n in enumerate(size):
        d=V[:,l];AA.extend([d[None,:]*np.array([1-C[idx],C[idx]]),d[None,:]*X[idx].T,(d*(d-1)//2)[None,:]])
        bb.extend([[5*n,8*n],[5*n]*self.n,[5*n*(n-1)//2]])
        for l0 in range(l):
            AA.append((d*V[:,l0])[None,:]);bb.append([5*n*size[l0]])
    mat=np.vstack(AA);rhs=np.concatenate(bb)
    if cert is not None:check(mat,rhs,cert);return cert
    return Cuts(mat,rhs).local(np.ones(len(idx),bool),rhs)

