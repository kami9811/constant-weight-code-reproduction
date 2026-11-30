"""Finite-field radical rank constraint for integral Gram factorizations."""
import math,itertools
import numpy as np
def fspace(K,ambient,p):
    T=(np.array(K,dtype=np.int64)%p);n=len(T);B=np.eye(n,dtype=np.int64);diag=[];k=0
    while k<n:
        ids=np.flatnonzero(np.diag(T)[k:]%p)
        if not len(ids):
            nz=np.argwhere(T[k:,k:]%p)
            if not len(nz):break
            i,j=nz[0]+k;T[i,:]=(T[i,:]+T[j,:])%p;T[:,i]=(T[:,i]+T[:,j])%p;B[i]=(B[i]+B[j])%p;continue
        i=k+ids[0];T[[k,i]]=T[[i,k]];T[:,[k,i]]=T[:,[i,k]];B[[k,i]]=B[[i,k]]
        d=int(T[k,k])%p;diag.append(d)
        a=(T[k+1:,k]*pow(d,-1,p))%p
        T[k+1:]=(T[k+1:]-a[:,None]*T[k])%p;T[:,k+1:]=(T[:,k+1:]-T[:,k,None]*a)%p
        B[k+1:]=(B[k+1:]-a[:,None]*B[k])%p;k+=1
    dim=ambient-k;rad=B[k:];disc=math.prod(diag)%p
    if dim<0:return rad,-1
    w=dim//2 if dim%2 else dim//2-int(pow(((-1)**(dim//2))*disc%p,(p-1)//2,p)!=1)
    assert np.all((rad@np.asarray(K,dtype=object))%p==0)
    return rad,w
def lines(rad,p):
    for i in range(len(rad)):
        for tail in itertools.product(range(p),repeat=len(rad)-1-i):
            yield (np.array([0]*i+[1,*tail])@rad)%p
def extend(K,lin,p):
    i=next(j for j,v in enumerate(lin)if v%p);z=np.array(lin,dtype=object)*pow(int(lin[i]),-1,p)%p;z=np.where(z>p//2,z-p,z)
    A=np.array(K,dtype=object);v=A@z;d=int(z@v)
    if np.any(v%p)or d%(p*p):return None,None,None
    B=A.copy();B[i,:]=B[:,i]=v//p;B[i,i]=d//(p*p)
    return B.astype(np.int64),i,z.astype(np.int64)
if __name__=='__main__':
 from arith32 import *
 from exact_adaptive import all_graphs
 K=gram(Exact(list(all_graphs(5))[0]))
 for t in range(3,6):
    x=np.zeros(27,int);x[1:1+2*t:2]=1;x[2:1+2*t:2]=-1
    B,i,z=extend(K,x,3);rad,w=fspace(B,32,3)
    print(t,len(rad),w)

