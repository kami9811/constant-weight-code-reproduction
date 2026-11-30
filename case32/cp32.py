"""Orbit-moment LP model for a fixed defect graph and a coordinate prefix."""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import itertools
import math
import warnings
from collections import Counter
from functools import lru_cache
from math import comb
import numpy as np
from scipy.optimize import linprog
from exact_math import bounded_vectors
from graph_defects import all_graphs

def nbad(edges):return max((j for i,j in edges),default=-1)+1

def codegram(edges):
 g=np.eye(26,dtype=np.int64)*8+5
 for i,j in edges:g[i,j]-=1;g[j,i]-=1
 return g

def minpair(n,total):
 a,r=divmod(total,n);return n*comb(a,2)+r*a

def subcode_ok(p,s,size,deficit):
 if size<2:return True
 return comb(size,2)*(5-s)-deficit>=minpair(32-p,size*(13-s))

class State:
 def __init__(self,edges,prefix=()):
  self.edges=edges; self.nb=nb=nbad(edges); self.p=len(prefix)
  self.prefix=tuple(tuple(col) for col in prefix)
  y=np.array(prefix,np.int64).reshape((-1,26))
  self.G=G=codegram(edges)-y.T@y
  self.cols={9:5-len(edges),10:4+2*len(edges),11:23-len(edges)}
  for v in prefix:self.cols[sum(v)]-=1
  self.cats=[k for k,v in self.cols.items() if v>0]
  types=list(zip(*prefix)) if prefix else [()] *26
  good=sorted(set(types[nb:]))
  self.types=[types[i] for i in range(nb)]+good
  self.rows=rows=[[i] for i in range(nb)]+[[j for j in range(nb,26) if types[j]==s] for s in good]
  self.counts=counts=[len(g) for g in rows]
  self.ind=np.array([[int(i in g) for g in rows] for i in range(26)])
  self.B=np.empty((1+len(rows),1+len(rows)),np.int64)
  weights=13-y.sum(axis=0)
  self.B[0,0]=32-self.p;self.B[1:,1:]=self.ind.T @ G @ self.ind
  self.B[0,1:]=self.B[1:,0]=weights@self.ind
  eig,vec=np.linalg.eigh(self.B)
  self.valid=eig.min()>-1e-7
  self.basis=vec[:,eig>1e-8]
  self.inv=(self.basis/eig[eig>1e-8])@self.basis.T
  self.r=np.sum(eig>1e-8)+26-len(rows)
  self.goodcells={}
  for i,t in enumerate(self.types):
   self.goodcells.setdefault(t,[]).append(i)

 def patterns(self):
  n=self.nb
  if not self.valid:return np.zeros((0,len(self.rows)),int)
  pats=[]
  for bs in itertools.product((0,1),repeat=n):
   subcuts={}
   for i,j in self.edges:
    ti,tj=self.types[i],self.types[j]
    if ti==tj and bs[i]==bs[j]:
     key=(ti,bs[i]);subcuts[key]=subcuts.get(key,0)+1
   for c in self.cats:
    for sizes in bounded_vectors(c-sum(bs),self.counts[n:]):
     v=bs+sizes
     ok=True
     for t,items in self.goodcells.items():
      k1=sum(v[i] for i in items);tot=sum(self.counts[i] for i in items)
      if not subcode_ok(self.p+1,sum(t)+1,k1,subcuts.get((t,1),0)) or not subcode_ok(self.p+1,sum(t),tot-k1,subcuts.get((t,0),0)):
       ok=False;break
     if ok:pats.append(v)
  if not pats:return np.zeros((0,len(self.rows)),int)
  U=np.array(pats,np.int64)
  V=np.column_stack((np.ones(len(U)),U)); q=V@self.basis
  valid=(np.sum(V*V,axis=1)-np.sum(q*q,axis=1))<1e-7
  lev=np.einsum('ij,ij->i',V@self.inv,V)+(np.sum(U-U*U/np.array(self.counts),axis=1))/8
  return U[valid&(lev<1.00000001)]

 def system(self,U):
  n=len(U);k=len(self.rows)
  names=[];A=[];b=[];G=self.G
  for c in self.cats:
   names.append(('num',c));A.append(U.sum(axis=1)==c);b.append(self.cols[c])
  for i,ii in enumerate(self.rows):
   names.append(('row',i));A.append(U[:,i]);b.append(len(ii)*G[ii[0],ii[0]])
   if len(ii)>1:
    names.append(('pair',i,i));A.append(U[:,i]*(U[:,i]-1)//2);b.append(comb(len(ii),2)*G[ii[0],ii[1]])
   for j,jj in enumerate(self.rows[:i]):
    names.append(('pair',i,j));A.append(U[:,i]*U[:,j]);b.append(len(ii)*len(jj)*G[ii[0],jj[0]])
  return np.array(A,np.int64),np.array(b,np.int64),names

 def test(self):
  U=self.patterns()
  if not len(U):return (False,U,None)
  A,b,_=self.system(U)
  res=linprog(np.zeros(len(U)),A_eq=A,b_eq=b,bounds=(0,None),method='highs')
  return res.success,U,res

 def column(self,v):
  x=[0]*26
  for g,k in zip(self.rows,v):
   for i in g[:k]:x[i]=1
  return tuple(x)

def main():
 for e in range(6):
  counts=Counter()
  for g in all_graphs(e):
   s=State(g);ok,U,r=s.test();counts[ok]+=1
  print(e,counts,flush=True)
if __name__=='__main__':main()
