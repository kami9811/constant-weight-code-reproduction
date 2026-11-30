from itertools import product
from math import comb
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from cp32 import bounded_vectors,subcode_ok,minpair
import numpy as np
from scipy.optimize import linprog

def solve(e,prefix_weights,intersection):
 u,v=prefix_weights;y=intersection
 counts=[26-u-v+y,u-y,v-y,y];types=[(),(0,),(1,),(0,1)];w=[13-len(t)for t in types]
 if min(counts)<0:return
 cols={9:5-e,10:4+2*e,11:23-e};cols[u]-=1;cols[v]-=1
 if min(cols.values())<0:return
 feat=[]
 for c,n in cols.items():
    if n<1:continue
    for k in bounded_vectors(c,counts):
        if not all(subcode_ok(3,len(t)+a,j if a else m-j,0)for t,j,m in zip(types,k,counts) for a in (0,1)):continue
        if not all(7<=c-k[1]-k[3]<=8 or u!=9 for _ in []):continue
        # Every class of rows identified by any subset of prefix bits and this column obeys the Plotkin pair count.
        good=True
        for ix in (0,1):
            for bit in (0,1):
                inds=[i for i,t in enumerate(types)if ((ix in t)==bit)]
                for a in (0,1):
                    size=sum(k[i] if a else counts[i]-k[i] for i in inds)
                    if not subcode_ok(2,bit+a,size,0):good=False
        if good:feat.append(k)
 if not feat:return False
 k=np.asarray(feat,dtype=np.int64);M=[];b=[];I=[];d=[]
 for c,n in cols.items():M.append(k.sum(axis=1)==c);b.append(n)
 for i in range(4):M.append(k[:,i]);b.append(counts[i]*w[i]);
 for i in range(4):
    for j in range(i+1):
        t=(k[:,i]*k[:,j]) if i!=j else k[:,i]*(k[:,i]-1)//2
        npairs=counts[i]*counts[j] if i!=j else comb(counts[i],2); mx=npairs*(5-len(set(types[i])&set(types[j])));I.append(t);d.append(mx)
 ans=linprog(np.zeros(len(k)),A_eq=M,b_eq=b,A_ub=I,b_ub=d,bounds=(0,None));return ans.success,len(k)
for e in range(4):
 for y in range(10):
    print(e,y,solve(e,(9,9),y))
