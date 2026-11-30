"""Order-three quotient moment and Fourier conditions on a balanced 26-word code."""
from liftproof import *
from spectrum32 import profiles
from arith32 import PRIMES,hil,hasse_from_minors,locally_square
from geometry32 import diagmin
from functools import lru_cache
from flint import fmpz,fmpz_mat
from itertools import combinations_with_replacement,product
def perms3(g):
 n=nbad(g);mat=autos(g,n);perms=[tuple(int(a[1<<i]).bit_length()-1 for i in range(n))for a in mat]
 done=set()
 for p in perms:
    if p in done or any(p[p[p[i]]]!=i for i in range(n)):continue
    for q in perms:
        t=[0]*n
        for i in range(n):t[q[i]]=q[p[i]]
        done.add(tuple(t))
    yield p
def groups(g,p,nr):
 n=nbad(g);oo=[];small=[(i,)for i in range(n)if p[i]==i]
 for i in range(n):
    if i!=p[i] and i==min(i,p[i],p[p[i]]):oo.append((i,p[i],p[p[i]]))
 tr=nr-len(oo);fs=26-n-3*tr
 if min(tr,fs)<0:return
 bad=small+oo;goodf=[(j,)for j in range(n,n+fs)];goodm=[tuple(range(j,j+3))for j in range(n+fs,26,3)]
 return bad,goodf,goodm
@lru_cache(None)
def splits(vals,orbits):
 # Set of contributions to half squared cyclic differences; unordered singletons use leftovers.
 if not orbits:return frozenset([0])
 if len(vals)<3*orbits:return frozenset()
 if len(set(vals))==1:return frozenset([0])
 vals=list(vals);outs=set()
 for trip in combinations_with_replacement(sorted(set(vals)),3):
    rest=vals.copy()
    for x in trip:
        if x not in rest:break
        rest.remove(x)
    else:
        a,b,c=trip;z=a*a+b*b+c*c-a*b-b*c-c*a
        outs.update(z+v for v in splits(tuple(rest),orbits-1))
 return frozenset(outs)
@lru_cache(None)
def orbit_spectrum(c,z,e,mA,mB,v,t,f):
 for spec in profiles(c,z,e):
    if v==1:
        if all(sum(spec[b].count(x)//3 for x in set(spec[b]))>=n for b,n in enumerate((mA,mB))):return True
    else:
        s=list(spec[c])
        if s.count(t)<2:continue
        s.remove(t);s.remove(t);s=tuple(s)
        L=splits(s,(mA,mB)[c]-1);R=splits(spec[1-c],(mA,mB)[1-c])
        need=7+6*t+f-2*e-t*t
        if any(need-x in R for x in L):return True
 return False
def normE(x):
 if x==0:return True
 return all(int(p)%3!=2 or t%2==0 for p,t in fmpz(x).factor())
def idxclass(os,b,gf,gm):
 return [[i]for i in range(len(b))]+[list(range(len(b),len(b)+len(gf)))]*bool(gf)+[list(range(len(b)+len(gf),len(os)))]*bool(gm)
def initial(g,p,nr,mA,mB,allow_numeric=False):
 b,gf,gm=groups(g,p,nr);os=b+gf+gm;o=np.array([len(z)for z in os]);sz=len(os);m=mA+mB;cd=5-2*(m-nr)
 C=idxclass(os,b,gf,gm);n=nbad(g);nB=len(b)
 X=np.zeros((1+sz,27),int);X[0,0]=1
 for i,s in enumerate(os):X[1+i,np.array(s)+1]=1
 G=codegram(g);full=np.empty((27,27),int);full[0,0]=32;full[0,1:]=full[1:,0]=13;full[1:,1:]=G
 K=X@full@X.T;ms=diagmin(K,list(range(len(K))));d=ms[-1];damb=3**m
 if cd==1:
    for prime in PRIMES:
        if hasse_from_minors(ms,prime)^hil(d,d*damb,prime)^((m*(m-1)//2%2)*hil(3,3,prime)):return None,'inv-form'
 Z,D=fmpz_mat(K.tolist()).inv().numer_denom();D=int(D);Z=np.array(Z.tolist(),dtype=int)
 deg=[sum(i in edge for edge in g)for i in range(26)];h=np.array([sum(5+deg[i]for i in s)for s in os])
 mov=[k for k,s in enumerate(os)if len(s)==3];mis={k:i for i,k in enumerate(mov)}
 # The Fourier Gram on the moving rows is diagonal, with at most one triangle or matched pair.
 diag=[8+g.count(tuple(sorted((os[k][0],os[k][1]))))for k in mov];match=None
 for j,z in enumerate(mov):
    for i,k in enumerate(mov[:j]):
        for t in range(3):
            if tuple(sorted((os[k][0],os[z][t])))in g:
                assert match is None;match=i,j,t
 detc=math.prod(diag)
 if match:detc=detc//64*63
 if m==nr and not normE(detc):return None,'complex-form'
 xy=[];labels=[];counts=(14-3*mA,18-3*mB,mA,mB)
 # A sixth root is recorded as sign times omega^phase. k=2 uses minus at missing entry.
 for kind,num in enumerate(counts):
    if not num:continue
    c=kind%2;v=(1,3)[kind//2];goal=10+c
    opts=[] 
    for group in C:
        oi=o[group[0]];ran=range(oi+1)if v==3 else [0,int(oi)]
        opts.append(list(combinations_with_replacement(ran,len(group))))
    for parts in product(*opts):
        row=tuple(a for pt in parts for a in pt)
        if sum(row)!=goal:continue
        u=np.array((1,)+row,int);lev=D-v*int(u@Z@u)
        if lev<0:continue
        if cd==1:
            det,rem=divmod(d*lev,D);assert rem==0
            dd=det*3**(m-(v==3))
            if math.isqrt(dd)**2!=dd:continue
        mixed=sum(row[k]in(1,2)for k in mov)
        t=goal-mixed-4+(c==0) if v==3 else 0
        if v==3 and (t not in ((-2,-1,0,1,2,3)if c==0 else (-1,0,1))):continue
        def bits(k):
            oc=os[k];nh=row[k]
            if nh==0:return [()]
            if nh==len(oc):return [oc]
            return list(itertools.combinations(oc,nh))
        good=False
        for sel in product(*(bits(k) for k in range(nB))):
            ss=set(itertools.chain.from_iterable(sel))
            s=(set(range(n))-ss)if c==0 else ss
            z=sum(deg[i]for i in s);e=sum(i in s and j in s for i,j in g)
            if e>(3,2)[c]:continue
            sr={p[i]for i in s};f=sum((i in s and j in sr)+(j in s and i in sr)for i,j in g)
            if not orbit_spectrum(c,z,e,mA,mB,v,t,f):continue
            if v==3:
                # Eight times the baseline inverse norm; corrections use only exceptional orbits.
                from fractions import Fraction as F
                q=sum((F(1,diag[i])for i,k in enumerate(mov)if row[k]in(1,2)),F(0))
                if match:
                    i,j,sh=match;k,l=mov[i],mov[j]
                    u0=row[k]in(1,2);v0=row[l]in(1,2)
                    cross=0
                    if u0 and v0:
                        ph=lambda ix:next(k for k,a in enumerate(os[ix])if (a in ss)==(row[ix]==1))
                        # D_{k_a,l_{a+sh}}=1; product of two Fourier coefficients with the correct relative phase.
                        delta=(ph(k)+sh-ph(l))%3
                        cross=(2 if delta==0 else -1)*(1 if row[k]==row[l]else -1)
                    q+=F(int(u0)+int(v0),504)+F(cross,63)
                if q>1 or (nr==m and q!=1):continue
                if nr+1==m:
                    val=detc*(1-q)
                    assert val.denominator==1
                    if not normE(int(val)):continue
            good=True;break
        if good:xy.append(row);labels.append(kind)
 if not xy:return None,'empty'
 U=np.array(xy,int);kind=np.array(labels);v=np.where(kind<2,1,3);lo=kind%2==0
 eq=[np.ones(len(kind),int)];rhs=[sum(counts)]
 for k,ct in enumerate(counts):
    eq.append(kind==k);rhs.append(ct)
 for j,cl in enumerate(C):
    w=U[:,cl].sum(axis=1);sq=(U[:,cl]**2).sum(axis=1);idx=np.array(cl)+1
    eq.extend((v*w,v*lo*w,v*sq));rhs.extend((K[0,idx].sum(),h[cl].sum(),K[idx,idx].sum()))
    if len(cl)>1:
        eq.append(v*(w*w-sq));rhs.append(K[np.ix_(idx,idx)].sum()-K[idx,idx].sum())
    for cl2 in C[:j]:
        eq.append(v*w*U[:,cl2].sum(axis=1));rhs.append(K[np.ix_(idx,np.array(cl2)+1)].sum())
 A=np.asarray(eq,int);bb=np.asarray(rhs,int)
 return (A,bb,xy,labels,os,C,K),'model'
def run(j):
 gs=list(all_graphs(5));g=gs[j];out=Path(f'c3-root-{j}.jsonl')
 if out.exists() and out.read_text().endswith('"complete"\n'):return
 with out.open('w')as log:
    cnt=Counter();begin=time.monotonic()
    for p in perms3(g):
        for mA in range(2,5):
            for mB in range(4,7):
                m=mA+mB
                if m<8:continue
                for nr in range(m-2,min(m,8)+1):
                    if groups(g,p,nr) is None:continue
                    ans,status=initial(g,p,nr,mA,mB);cert=None
                    if ans is not None:
                        A,bb,*_=ans;lp0=lp(np.zeros(A.shape[1]),A_eq=A,b_eq=bb,bounds=(0,None),method='highs')
                        if lp0.status==2:
                            cert=witness(A,bb);status='exact-LP'if cert is not None else 'unknown'
                        else:status='survives'
                    cnt[status]+=1;log.write(json.dumps([p,nr,mA,mB,status,cert],separators=(',',':'))+'\n');log.flush()
    log.write('"complete"\n')
    print(j,dict(cnt),round(time.monotonic()-begin,2),flush=True)
if __name__=='__main__':
 for a in sys.argv[1:]:run(int(a))

