"""Branch on integer type multiplicities in the order-three invariant subproblem."""
from order3 import *
from scipy.optimize import linprog
def modular(A,b):
 for p in (2,3,5,7):
    M=np.column_stack((A,b)).astype(np.int64)%p;row=0
    for j in range(A.shape[1]):
        cand=np.flatnonzero(M[row:,j])
        if not len(cand):continue
        k=row+cand[0];M[[k,row]]=M[[row,k]];M[row]*=pow(int(M[row,j]),-1,p);M[row]%=p
        z=M[:,j].copy();z[row]=0;M=(M-z[:,None]*M[row])%p;row+=1
        if row==len(M):break
    if any(M[row:,-1]):return p
def genericw(A,b):
 # first equality counts all ten/fixed orbit classes; each column contributes 1.
 if not A.shape[1]:return 'empty'
 return witness(A,b)
class BnB:
 def __init__(self,A,b):
    self.A=A;self.b=b;self.trace=[];self.sol=None;self.stats=Counter()
 def visit(self,lo,up,cap=400000):
    if len(self.trace)>cap:raise TimeoutError
    A=self.A;b=self.b-A@lo;num=up-lo;free=np.flatnonzero(num)
    # Strengthen the domain by nonnegative moment equations alone.
    if b.min()<0:self.trace.append(['neg',int(b.argmin())]);return False
    if not len(free):
        if not b.any():self.sol=lo.copy();return True
        self.trace.append(['res']);return False
    if (A[:,free]@num[free]<b).any():self.trace.append(['ub']);return False
    mod=modular(A[:,free],b)
    if mod:self.trace.append(['mod',mod]);return False
    r=linprog(np.zeros(len(free)),A_eq=A[:,free],b_eq=b,bounds=list(zip(np.zeros(len(free)),num[free])),method='highs')
    if r.status==2:
        # An exact Farkas witness for 0<=x<=num using the support function of the box.
        y=lp(b.astype(float),A_ub=None,bounds=(-1,1),method='highs') if False else None
        # min b*w + sum num_j*t_j subject to A_j*w+t_j>=0, t>=0
        l=len(b);nc=len(free);from scipy.sparse import hstack,eye,csr_matrix
        model=hstack([-csr_matrix(A[:,free].T),-eye(nc)],format='csr')
        q=lp(np.r_[b,num[free]],A_ub=model,b_ub=np.zeros(nc),bounds=[(-1,1)]*l+[(0,None)]*nc,method='highs')
        if q.success and q.fun< -1.e-7:
            for scale in (1000,100000,10000000,1000000000):
                w=np.rint(q.x[:l]*scale).astype(np.int64);cost=int(w@b)+sum(int(n)*max(0,-int(z))for n,z in zip(num[free],w@A[:,free]))
                if cost<0:
                    gd=math.gcd(*map(int,w));self.trace.append(['box',[[int(j),int(w[j])//gd]for j in np.flatnonzero(w)]]);return False
    if r.success:
        xx=np.rint(r.x).astype(int)
        if np.all(A[:,free]@xx==b)and np.all(xx>=0)and np.all(xx<=num[free]):
            self.sol=lo.copy();self.sol[free]+=xx;return True
        at=int(np.argmax(np.minimum(r.x%1,1-r.x%1)));j=int(free[at]);k=int(lo[j]+np.floor(r.x[at]));assert lo[j]<=k<up[j]
    else:j=int(free[np.argmin(num[free])]);k=(lo[j]+up[j])//2
    self.trace.append(['branch',j,int(k)]);nup=up.copy();nup[j]=k
    if self.visit(lo,nup):return True
    nlo=lo.copy();nlo[j]=k+1
    return self.visit(nlo,up)
def run_all():
 for pa in sorted(Path().glob('c3-root-*.jsonl')):
    j=int(pa.stem.split('-')[-1]);g=list(all_graphs(5))[j]
    for line in pa.read_text().splitlines():
        rec=json.loads(line)
        if not isinstance(rec,list)or rec[4]!='survives':continue
        p,n,a,b=rec[:4];tag=f'c3-tree-{j}-'+''.join(map(str,p))+f'-{a}-{b}.json'
        if Path(tag).exists():continue
        mode,_=initial(g,p,n,a,b);A,bb,U,labs,os,C,K=mode
        upper=np.array([(14-3*a,18-3*b,a,b)[x]for x in labs]);lower=upper*0
        checker=BnB(A,bb);yes=checker.visit(lower,upper)
        obj=['witness',list(map(int,checker.sol))]if yes else['tree',checker.trace]
        Path(tag).write_text(json.dumps(obj,separators=(',',':')))
        print(j,a,b,yes,len(checker.trace),flush=True)
if __name__=='__main__':run_all()

