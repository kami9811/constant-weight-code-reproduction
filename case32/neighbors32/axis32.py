import ctypes as ct
from pathlib import Path
import numpy as np
lib=ct.CDLL(str(Path(__file__).with_name('axis32.dylib')));P=ct.c_void_p
lib.axis.argtypes=[ct.c_int]*5+[P]*6
def axes(f,bas,PT,ats,T,keys,pos,support,cap):
 k=len(bas);n=f.n;s=n+k+2;X=f.U[ats,:n];C=1-f.cs[ats];F=np.column_stack((np.ones(len(ats),int),C,X,T)).astype(np.int32)
 Q=np.empty((s,s),np.int32)
 Q[:2,:2]=[[32,14],[14,14]];Q[0,2:2+n]=13;Q[1,2:2+n]=5+f.deg;Q[2:2+n,:2]=Q[:2,2:2+n].T
 Q[2:2+n,2:2+n]=5+8*np.eye(n,dtype=int)-f.D
 for i,a in enumerate(bas):
    xp=f.U[a,:n];c=int(f.cs[a]);j=n+2+i;v=xp if c else 1-xp;ei=sum(v[x]*v[y]for x,y in f.g)
    Q[0,j]=Q[j,0]=9-c;Q[1,j]=Q[j,1]=-1+2*(1-c)+xp@f.deg
    Q[2:2+n,j]=Q[j,2:2+n]=xp+3+(1-c)*f.deg-f.D@xp;Q[j,j]=9-c+2*((3,2)[c]-ei)
    for l,b in enumerate(bas[:i]):
        d=int(f.cs[b]);x=f.U[b,:n]if d else 1-f.U[b,:n];bb=(1 if c==d else -1)*((8 if c==d==0 else 5 if c==d else -1)-v@f.D@x)-6*PT[i][l]
        Q[j,n+2+l]=Q[n+2+l,j]=bb
 if k:
    V=np.column_stack((np.ones(k,int),1-f.cs[bas],f.U[bas,:n],PT)).astype(np.int32);Q-=V.T@V
 ks={v:j for j,v in enumerate(dict.fromkeys(keys))};ii=np.array([ks[v]for v in keys],np.int32);pos=np.array(pos,np.int32);chosen=np.zeros(len(ii),np.int32);valid=np.ones(len(ii),np.int32)
 a=lib.axis(len(ii),s,len(ks),cap,support,*[z.ctypes.data for z in (F,Q,ii,pos,chosen,valid)])
 return valid.astype(bool),chosen.astype(bool) if a<support else None

