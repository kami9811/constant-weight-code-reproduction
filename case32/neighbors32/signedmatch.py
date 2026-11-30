"""Enumerate bases of the five-dimensional rational complement, up to defect automorphisms.
Enumerated objects are exceptional incidences and inner products, not full 26-bit columns.
All negative cone decisions are stored as signed integer linear functionals.
"""
from projector32 import *
from fastlocal import Cuts
from cap32 import parity
from star_cert import check as checkcert
from arith32 import PRIMES,locally_square,hil
from pair_lp import autos
from os import environ
class Frame:
 def __init__(self,j):
    self.case=case;self.j='g0t'+str(case);self.g=g=list(all_graphs(5))[j];self.n=n=nbad(g)
    self.mk,self.tr=template(j);self.grp=autos(g,n)
    self.types=ks=[(c,m)for c in range(2)for m in range(1<<n)if self.mk.domain[c,m]];self.ix={k:i for i,k in enumerate(ks)}
    allowed,relations=json.loads(Path('matching-ternary.json').read_text())[case]
    allowed=set(allowed);self.types=ks=[(c,m)for c,m in ks if 1024*c+m in allowed];self.ix={k:i for i,k in enumerate(ks)}
    ar=np.array(list(allowed));ss=np.zeros(2048,bool);ss[ar]=True
    self.grp=self.grp[np.all(ss[self.grp[:,ar%1024]+1024*(ar//1024)],axis=1)]
    z=np.array(relations[0][1:11]);self.support=int(sum(abs(z))//2)
    xx=np.array([[m>>i&1 for i in range(10)]for c,m in ks]);vv=xx@z//3;assert np.all(3*vv==xx@z)
    error=[(vv==1),(vv==-1)];self.req=[self.support,self.support]
    for i in np.flatnonzero(z):
        error.append((vv!=0)&(xx[:,i]!=(vv*z[i]>0)));self.req.append(self.support-3)
    self.err=np.array(error,int).T;self.req=np.array(self.req)
    # Preserve the signs of the chosen ternary relation and one distinguished
    # exceptional endpoint. These are safe subgroups for orbit pruning.
    ix=int(np.flatnonzero(z)[0]);self.grp=self.grp[self.grp[:,1<<ix]==1<<ix]
    zmask=sum((int(v)>0)<<i for i,v in enumerate(z));self.grp=self.grp[self.grp[:,zmask]==zmask]
    self.natom=len(ks);self.cs=np.array([c for c,m in ks]);self.ms=np.array([m for c,m in ks])
    U=np.array([[m>>i&1 for i in range(n)]+[10+c-m.bit_count()]for c,m in ks])
    ge=Geometry(Lift(g),U);self.d=ge.d if hasattr(ge,'_ms') else 0
    if self.d<=0:raise ValueError('indefinite or empty')
    self.sf=ge.sf;self.hs=tuple(ge.hs[p]for p in PRIMES)
    if not ge.valid.any() or self.d<=0:raise ValueError('not positive definite')
    self.L=ge.den;self.rad=tuple(map(int,ge.rad));self.G=ge;self.U=U
    self.base={};self.sel=list(range(len(ks)));self.features=None;self.tt={}
    X=U[:,:n];A=(1-self.cs)[:,None];B=1-A;self.deg=deg=np.array([sum(i in e for e in g)for i in range(n)])
    self.D=D=np.zeros((n,n),int)
    for i,k in g:D[i,k]+=1;D[k,i]+=1
    ps=[(i,k)for i in range(n)for k in range(i)]
    self.fa=np.column_stack([A,B,A*X,B*X,*[X[:,i]*X[:,k] for i,k in ps]])
    self.fb=np.r_[14,18,5+deg,8-deg,[5-D[i,k]for i,k in ps],self.req];self.fa=np.column_stack([self.fa,self.err]);self.stats=Counter()
 @lru_cache(None)
 def edge(self,a,b):
    c,m=self.types[a];d,h=self.types[b];n=self.n
    low=max(2 if c==d==0 else 3,(m&h).bit_count()+max(0,20+c+d-m.bit_count()-h.bit_count()-(26-n)))
    hi=min(5,(m&h).bit_count()+min(10+c-m.bit_count(),10+d-h.bit_count()))
    el=[l for l in range(low,hi+1)if self.mk.compatible(c,m,d,h,l-4+int(c==d==0))and self.tr.ok(c,m,d,h,l-4+int(c==d==0))]
    if a not in self.base:
        self.base[a]=list(map(int,-self.G.gcoef@self.G.V[a]+self.G.goodcoef@self.U[a]))
    return tuple((l-4+int(c==d==0),self.base[a][b]-self.L//8*l)for l in el)
 def system(self,atoms,ts,bas,PT):
    # Evaluate identities on the remaining 32-k coordinate slots.
    AA=[self.fa[atoms].T];BB=[self.fb-self.fa[bas].sum(axis=0)if len(bas)else self.fb]
    if not bas:return AA[0],BB[0]
    U=self.U[atoms,:self.n].T;A=1-self.cs[atoms];X=self.U[bas,:self.n];cs=self.cs[bas];T=np.array(PT).T
    for i,a in enumerate(bas):
        c,m=self.types[a];x=X[i];z=x if c else 1-x;e=sum(z[k]*z[l]for k,l in self.g)
        t=ts[:,i];f=T[i];bb=np.r_[-1+2*(1-c)+x@self.deg,(9,8)[c],(3,2)[c]-e,x+3+(1-c)*self.deg-self.D@x]
        bb=bb-np.r_[f@(1-cs),f.sum(),(f*(f-1)//2).sum(),f@X]
        AA.append(np.vstack([A*t,t,t*(t-1)//2,U*t]));BB.append(bb)
        for j in range(i):
            d,h=self.types[bas[j]];y=X[j]if d else 1-X[j]
            b=(1 if c==d else -1)*((8 if c==d==0 else 5 if c==d else -1)-z@self.D@y)-6*T[i,j]-f@T[j]
            AA.append((t*ts[:,j])[None,:]);BB.append([b])
    return np.vstack(AA),np.concatenate(BB)
 def run(self,seconds,action):
    path=Path(f'signed-{self.case}.jsonl');logs={}
    if path.exists():
        for s in path.open():
            pref,co=json.loads(s);logs[tuple((a,tuple(x))for a,x in pref)]=co
    out=path.open('a') if action=='build' else None;start=time.monotonic()
    def store(key,q):
        if out:out.write(json.dumps([key,q],separators=(',',':'))+'\n');out.flush()
        return False
    def node(key,K,adj,den,atoms,X,T,N,PT,grp,form,hs):
        if time.monotonic()-start>seconds or Path('STOP-RESEARCH').exists():raise TimeoutError
        k=len(key);self.stats[k]+=1;bas=[a for a,x in key]
        if action=='build'and key in logs:return False
        # Check each prospective coordinate against the rational form of the remaining
        # complement, regardless of whether it is selected as the next pivot.
        if 2<=k<=4:
            allowed={}
            for q in set(N):
                if not q:allowed[q]=True;continue
                delta=q*self.L*den;form1=self.d*q*(self.L if (k+1)%2 else 1);rem=4-k
                if rem==0 and not issq(form1):allowed[q]=False;continue
                allowed[q]=all(not (h^hil(form,delta,p)^hil(form1,-1,p))for p,h in zip(PRIMES,hs)if rem<2 or locally_square(-form1,p))
            sel=[i for i,q in enumerate(N)if allowed[q]]
            atoms=[atoms[i]for i in sel];X=[X[i]for i in sel];T=[T[i]for i in sel];N=[N[i]for i in sel]
        er=self.req-self.err[bas].sum(axis=0)if k else self.req
        if any(er<0):atoms=[];X=[];T=[];N=[]
        elif atoms:
            keep=np.flatnonzero((self.err[atoms]<=er).all(axis=1))
            atoms=[atoms[i]for i in keep];X=[X[i]for i in keep];T=[T[i]for i in keep];N=[N[i]for i in keep]
        if not atoms:
            if action=='verify':assert logs[key]==['empty']
            return store(key,['empty'])
        ats=np.array(atoms);ts=np.asarray(T,int).reshape((len(ats),k));A,b=self.system(ats,ts,bas,PT);v=np.ones(len(ats),bool)
        if k==4:
            # det(G)*det(H_B)*r_j/L^5 is square, so the one-dimensional
            # residual coordinates, up to a fixed real factor, are signed integers.
            sf=math.gcd(*N)
            if not sf:
                if action=='verify':assert logs[key]==['line']
                return store(key,['line'])
            nz=[q//sf for q in N];zz=[math.isqrt(q)for q in nz];assert all(t*t==q for t,q in zip(zz,nz))
            h,rem=divmod(den*self.L,sf)
            if rem or h%2 or min(zz)**2>h:
                if action=='verify':assert logs[key]==['line']
                return store(key,['line'])
            if max([h]+nz)<2**45:
                zz=np.asarray(zz,int)%2
                eq=np.vstack([A,np.array(nz,int),zz,zz*(1-self.cs[ats]),zz*self.U[ats,:self.n].T,zz*ts.T])
                targ=np.r_[b,h,np.zeros(2+self.n+k,int)]
                if parity(eq,targ) is not None:
                    if action=='verify':assert logs[key]==['parity']
                    return store(key,['parity'])
                A=np.vstack([A,np.array(nz,int)]);b=np.r_[b,h]
        if action=='verify':
            save=logs[key]
            if save[0]=='ray':
                checkcert(A,b,save[1]);return False
        cut=Cuts(A,b)
        if action=='build'and (co:=cut.local(v,b))is not None:return store(key,['ray',co])
        if k==5:
            print('FRAME FRONTIER',self.j,repr(key),len(N),'elapsed',round(time.monotonic()-start,2),flush=True);return True
        M=self.natom;reps=grp.min(axis=0);picked=set();old=dict((index,ray)for index,ray in save[1])if action=='verify'else {};rays=[]
        # At a maximum-residual pivot the remaining trace is (5-k)*L.
        # The upper-trace bound is exact on the residuals N/den.
        positive=np.fromiter((q>0 for q in N),bool,len(N))
        zer=any(q==0 for q in N)
        candidates=[i for i,q in enumerate(N)if q>0 and (zer or q*(32-k)<=(5-k)*den*self.L)]
        # Select a small mandatory orbit family, with guaranteed positive residual
        # throughout. Keep the trace bound as a separate candidate family.
        winner=set((int(self.cs[atoms[i]]),int(reps[self.ms[atoms[i]]]),T[i])for i in candidates)
        allkeys=[(int(self.cs[a]),int(reps[self.ms[a]]),t)for a,t in zip(atoms,T)]
        policy=None
        def proposed(mask):
            nonlocal winner,policy
            ids=np.flatnonzero(mask)
            if not len(ids) or len(ids)>len(candidates)*2 or not positive[ids].all():return
            keys={allkeys[i]for i in ids}
            if len(keys)>=len(winner):return
            # Symmetrisation preserves necessity. A labelled mask is not assumed invariant.
            entire=np.fromiter((q in keys for q in allkeys),bool,len(N))
            if not positive[entire].all():return
            winner=keys;policy=entire
        na=len(N)
        if k<4 and len(winner)>2:
            arange=range(A.shape[0]);total=32-k
            for z in arange:
                f=A[z];bb=b[z]
                # For integer observations, scalar mean bounds force an occurrence.
                low,rem0=divmod(int(bb),total)
                proposed(f>=low+int(rem0!=0));proposed(f<=low)
                if z>=2 and bb:
                    proposed(f>0 if bb>0 else f<0)
            # Each binary 2-by-2 cell on two exceptional word supports has
            # a known remaining count, and hence may force a pivot.
            bits=self.U[ats,:self.n];prevbits=self.U[bas,:self.n]if k else np.zeros((0,self.n),int)
            for ii in range(self.n):
                for jj in range(ii):
                    hit=5-self.D[ii,jj];X0=bits[:,ii];Y0=bits[:,jj]
                    for x,y,h in ((1,1,hit),(1,0,13-hit),(0,1,13-hit),(0,0,6+hit)):
                        if h>np.count_nonzero((prevbits[:,ii]==x)&(prevbits[:,jj]==y)):proposed((X0==x)&(Y0==y))
        if policy is not None:candidates=np.flatnonzero(policy).tolist()
        byN=sorted(candidates,key=lambda i:(-N[i],atoms[i],T[i]));limit=None
        for i in byN:
            a=atoms[i];c,m=self.types[a];canon=(c,int(reps[m]),T[i])
            if canon in picked:continue
            picked.add(canon)
            if limit is not None and N[i]>=limit:continue
            v=np.array([q==0 or q>=N[i]for q in N]);v=v if policy is None else (v|~policy)
            if action=='verify':
                if i in old:
                    checkcert(A[:,v],b,old[i]);limit=N[i];rays.append([i,old[i]]);continue
            else:
                ray=cut.local(v,b)
                if ray not in(None,'empty'):limit=N[i];rays.append([i,ray]);continue
            x=X[i];u=matvec(adj,x);newden=N[i]
            # Hasse invariant of the represented space after adding this pivot.
            delta=newden*self.L*den;form1=self.d*newden*(self.L if (k+1)%2 else 1)
            hs1=tuple(h^hil(form,delta,p)for p,h in zip(PRIMES,hs))
            rem=4-k
            if rem==0 and (not issq(form1) or any(hs1)):continue
            if rem in (1,2) and any((rem==1 or locally_square(-form1,p)) and (h^hil(form1,-1,p)) for p,h in zip(PRIMES,hs1)):continue
            top=[[((newden*adj[j][l]+u[j]*u[l])//den)for l in range(k)]+[-u[j]]for j in range(k)]
            na=top+[[-q for q in u]+[den]]
            kk=[list(rr)+[q]for rr,q in zip(K,x)]+[list(x)+[self.rad[a]]]
            assert gramdet(kk)==newden
            ptt=[list(rr)+[q]for rr,q in zip(PT,T[i])]+[list(T[i])+[0]]
            nt=[];nx=[];nd=[];ns=[];ng=grp[grp[:,m]==m];squares={}
            for b0,y,tt,n0,active in zip(atoms,X,T,N,v):
                if not active:continue
                off=sum(q*z for q,z in zip(u,y))
                for t,h in self.edge(a,b0):
                    p0=newden*n0-(den*h-off)**2
                    if p0<0:continue
                    assert p0%den==0
                    DD=p0//den
                    if rem==0 and DD:continue
                    if rem==1 and DD:
                        if DD not in squares:squares[DD]=issq(self.d*DD*self.L)
                        if not squares[DD]:continue
                    ns.append(b0);nt.append(tt+(t,));nx.append(y+(h,));nd.append(DD)
            if node(key+((a,T[i]),),kk,na,newden,ns,nx,nt,nd,ptt,ng,form1,hs1):return True
        if action=='verify':assert dict(rays)==old
        return store(key,['branches',rays])
    ids=[i for i,r in enumerate(self.rad)if r>=0]
    try:result=node((),[],[],1,ids,[()]*len(ids),[()]*len(ids),[self.rad[i]for i in ids],[],self.grp,self.d,self.hs)
    except TimeoutError:result='TIME'
    if out:out.close()
    print('frame',self.j,action,result,dict(self.stats),round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':
 for case in map(int,sys.argv[3:]):
    j=0
    try:Frame(j).run(int(sys.argv[2]),sys.argv[1])
    except ValueError as e:print(j,repr(e),flush=True)

