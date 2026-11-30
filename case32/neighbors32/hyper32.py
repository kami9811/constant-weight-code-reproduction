"""Integral second moments of the remaining T entries on both coordinate classes."""
from edge32 import *
hlib=ct.CDLL(str(Path(__file__).with_name('hyper32.dylib')));hlib.hypermetric.argtypes=[ct.c_int]*6+[P]*3+[ct.c_int,P];hlib.hypermetric.restype=None
class Hyper:
 def __init__(self,st,U):
    self.st=st;self.U=U;p=st.p;self.stride=p+4;self.edge=np.asarray(st.edges,np.int32)
    self.base=np.zeros((p,self.stride),np.int32);self.X=np.zeros((len(U),self.stride),np.int32)
    self.X[:,0]=U.sum(axis=1)-10;self.X[:,1]=U[:,:st.nb]@(1<<np.arange(st.nb))
    for i,c in enumerate(st.prefix):
        d=sum(c)-10;self.base[i,0]=d;self.base[i,1]=sum(t<<j for j,t in enumerate(c[:st.nb]))
        self.X[:,2+i]=U@np.array([t[i]for t in st.types])-4+(d==0)*(self.X[:,0]==0)
        for j,a in enumerate(st.prefix[:i]):self.base[i,2+j]=sum(x*y for x,y in zip(c,a))-4+int(d==0 and sum(a)==10)
 def test(self,base,V,pair=False,coef=1):
    V=np.ascontiguousarray(V,dtype=np.int32);base=np.ascontiguousarray(base,dtype=np.int32);ret=np.empty(len(V),np.uint8)
    hlib.hypermetric(len(V),len(base),int(pair),coef,len(self.st.edges),self.st.nb,self.edge.ctypes.data,base.ctypes.data,V.ctypes.data,self.stride,ret.ctypes.data);return ret.astype(bool)
 def columns(self,coef=2):return self.test(self.base,self.X,False,coef)
 def pairs(self,i,idx,bits):
    tags=[];bts=[];which=[]
    for l in range(1,7):
        ix=np.flatnonzero(bits&(1<<l)!=0)
        if not len(ix):continue
        jj=idx[ix];a=self.X[jj].copy();a[:,self.st.p+2]=l-4+((self.X[i,0]==0)&(a[:,0]==0))
        tags.append(a);bts.extend([1<<l]*len(ix));which.extend(ix)
    if not tags:return bits
    V=np.concatenate(tags);chosen=np.vstack((self.base,self.X[i]));u,rev=np.unique(V,axis=0,return_inverse=True)
    passed=self.test(chosen,u,True,1);out=np.zeros(len(idx),np.uint8)
    np.bitwise_or.at(out,np.asarray(which)[passed[rev]],np.asarray(bts,np.uint8)[passed[rev]]);return out

