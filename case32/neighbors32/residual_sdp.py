"""Johnson kernels on the good coordinates times spherical kernels in the five-dimensional complement."""
from arc32 import *
from split_johnson import harmonics
from scipy.sparse import coo_matrix,vstack,csr_matrix
import math
class Complement:
 def __init__(self,g,cutsp=True):
    self.g=g;n=self.n=nbad(g);r=26-n;grp=autos(g,n);reps=grp.min(axis=0);fix=grp.argmin(axis=0)
    self.rs=r;self.grp=grp
    subs={m:grp[grp[:,m]==m].min(axis=0)for m in set(map(int,reps))}
    def direct(m,p):
        return int(reps[m]),int(subs[int(reps[m])][grp[fix[m],p]])
    deg=np.array([sum(j in ed for ed in g)for j in range(26)])
    G=codegram(g);M=np.empty((27,27),int);M[0,0]=32;M[1:,0]=M[0,1:]=13;M[1:,1:]=G
    H=np.zeros((n+2,27),int);H[:n+1,:n+1]=np.eye(n+1,dtype=int);H[-1,n+1:]=1
    inv=np.linalg.inv(H@M@H.T)
    def vect(c,m):
        return np.array([1,*[m>>i&1 for i in range(n)],10+c-m.bit_count()])
    def proj(c,m,d,b,l):
        v=vect(c,m);w=vect(d,b)
        return float(v@inv@w+(l-v[-1]*w[-1]/r)/8)
    arc=Arc(g)
    if cutsp:arc.check(0)
    self.ty=list(arc.types);self.pos={x:i for i,x in enumerate(self.ty)};self.nt=len(self.ty)
    self.rad=np.array([max(0,1-proj(c,m,c,m,10+c-m.bit_count()))for c,m in self.ty])
    self.rr=[];src=[];dst=[];kk=[];ll=[];cos=[];self.Jdegrees=[];IJ=[];IB=[];V0=[];rhs=[];edgeidx={}
    def entries(rows,values,j,offset=0):
        IJ.extend(map(int,rows+offset));IB.extend([j]*len(rows));V0.extend(values)
    for a,(c,m)in enumerate(self.ty):
        k=10+c-m.bit_count();z=[m>>j&1 for j in range(n)]+[1]*k+[0]*(r-k)
        st=Exact(g,[z]);U=st.leverage(st.patterns());me,br,_=st.system(U)
        off=len(rhs);rhs.extend([0]*len(br));inds=np.flatnonzero(br);entries(inds,-br[inds],a,off)
        ps={}
        for idx,y in enumerate(U):
            b=sum(int(y[j])<<j for j in range(n));d=int(sum(y))-10;tb=(d,int(reps[b]))
            if tb not in self.pos:continue
            l=sum(int(y[j])for j in range(n,len(y))if st.types[j][0])
            t=(m&b).bit_count()+l-4+int(c==d==0)
            if t not in vals(c,d):continue
            x=m if c else (1<<n)-1-m;z=b if d else (1<<n)-1-b
            f=sum((x>>i&1)*(z>>j&1)+(x>>j&1)*(z>>i&1)for i,j in g)
            dot=sg(c,d)*(base(c,d)-f)-6*t
            if cutsp and not any(supports(c,s,d,q,t,dot) for s in arc.types[c,m]for q in arc.types[tb]):continue
            bidx=self.pos[tb];p=-proj(c,m,d,b,l);rr=math.sqrt(self.rad[a]*self.rad[bidx])
            if abs(p)>rr+1.e-7:continue
            pair=(c,*direct(m,b),d,t);rev=(d,*direct(b,m),c,t)
            ky=min(pair,rev);ps.setdefault(pair,[ky,[],bidx,l,p/rr if rr>1.e-10 else 0,b]).__getitem__(1).append(idx)
        for pair,(ky,ix,bidx,l,cs,mb)in ps.items():
            if ky not in edgeidx:edgeidx[ky]=self.nt+len(edgeidx)
            j=edgeidx[ky];vv=me[:,ix].mean(axis=1);nz=np.flatnonzero(vv);entries(nz,vv[nz],j,off)
            src.append(a);dst.append(bidx);kk.append(j);ll.append(l);cos.append(cs);self.rr.append((c,m,pair[-2],mb,pair[-1]))
    offset=len(rhs)
    for a,(c,m)in enumerate(self.ty):
        orbit=sorted(set(map(int,grp[:,m])));V=np.array([[k>>i&1 for i in range(n)]for k in orbit],float)
        y=np.r_[[int(c==h)for h in range(2)],V.mean(axis=0)*(c==0),V.mean(axis=0)*(c==1),[(V[:,i]*V[:,j]).mean()for i in range(n)for j in range(i)]]
        nz=np.flatnonzero(y);entries(nz,y[nz],a,offset)
    D=collections.Counter(g);rhs.extend([14,18,*list(5+deg[:n]),*list(8-deg[:n]),*[5-D[j,i]for i in range(n)for j in range(i)]])
    self.nv=self.nt+len(edgeidx);self.A=coo_matrix((V0,(IJ,IB)),shape=(len(rhs),self.nv)).tocsr();self.b=np.array(rhs);self.k=np.array(kk+list(range(self.nt)))
    self.src=np.array(src+list(range(self.nt)));self.dst=np.array(dst+list(range(self.nt)));self.cos=np.clip(np.array(cos+[1]*self.nt),-1,1)
    self.sel=np.array([10+c-m.bit_count()for c,m in self.ty]);self.l=np.array(ll+list(self.sel))
 def initkernels(self,ss=10,jj=3):
    n=self.rs;src,dst=self.src,self.dst;u=self.sel[src];v=self.sel[dst];l=self.l
    self.S=[np.ones(len(l)),self.cos.copy()]
    for d in range(2,ss+1):self.S.append(((2*d+1)*self.cos*self.S[-1]-(d-1)*self.S[-2])/(d+2))
    for q in self.S[1:]:q[(self.rad[src]<1.e-9)|(self.rad[dst]<1.e-9)]=0
    self.J=[]
    for h in range(jj+1):
        if h==0:self.J.append(np.ones(len(l)));continue
        def jval(i,j,k):
            v0=harmonics(n,i,i,i,jj)[h]*harmonics(n,j,j,j,jj)[h]
            return float(harmonics(n,i,j,k,jj)[h])/math.sqrt(float(v0))if v0 else 0.
        cache={k:jval(*k) for k in set(zip(u.tolist(),v.tolist(),l.tolist()))}
        self.J.append(np.array([cache[i,j,k] for i,j,k in zip(u,v,l)]))
    self.f={ (s,h):p*q for s,p in enumerate(self.S)for h,q in enumerate(self.J)if s+h and s+h<=ss}
 def cut(self,f,z):
    return -np.bincount(self.k,weights=f*z[self.src]*z[self.dst],minlength=self.nv)
 def test(self,maxiter=80,tmax=300):
    self.initkernels();rows=[];n=self.nt;pos=self.src*n+self.dst
    # Every principal diagonal and total are nonnegative.
    for f in self.f.values():
        for a in range(n):
            ids=(self.src==a)&(self.dst==a)
            rows.append(-np.bincount(self.k[ids],weights=f[ids],minlength=self.nv))
        rows.append(self.cut(f,np.ones(n)))
    start=time.monotonic()
    for it in range(maxiter):
        A=csr_matrix(np.asarray(rows))
        sol=linprog(np.zeros(self.nv),A_eq=self.A,b_eq=self.b,A_ub=A,b_ub=np.zeros(len(rows)),bounds=(0,None),method='highs',options={'time_limit':max(2,tmax-(time.monotonic()-start))})
        if not sol.success:return sol.status,it,len(rows),sol.message
        v=sol.x[self.k];new=[];worst=0
        for key,f in self.f.items():
            M=np.bincount(pos,weights=v*f,minlength=n*n).reshape(n,n)
            assert np.max(np.abs(M-M.T))<1.e-5,(key,np.max(np.abs(M-M.T)))
            w,V=np.linalg.eigh((M+M.T)/2)
            worst=min(worst,w[0])
            for c in np.flatnonzero(w< -1.e-5):new.append((w[c],self.cut(f,V[:,c])))
        if not new:return 0,it,len(rows),worst
        rows.extend(cut for val,cut in sorted(new,key=lambda z:z[0])[:50])
        if it%10==0:print('iteration',it,worst,len(new),flush=True)
        if time.monotonic()-start>=tmax:break
    return 4,it,len(rows),worst
if __name__=='__main__':
 for j in map(int,sys.argv[2:]):
    print('graph',j,flush=True);g=list(all_graphs(5))[j];m=Complement(g);print('size',m.A.shape,m.nt,m.rad.min(),m.rad.max(),flush=True)
    print('SDP',j,m.test(tmax=float(sys.argv[1])),flush=True)

