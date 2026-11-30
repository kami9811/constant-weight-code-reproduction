"""Direct primal relaxation with positive-semidefinite Johnson and spherical moment matrices."""
import sys
sys.path.insert(0,'/private/tmp/cw32-sdp-runtime')
from residual_sdp import *
from scipy.sparse import eye
import scs
def conic(m,limit):
 m.initkernels(ss=7,jj=2);n=m.nt;i=np.maximum(m.src,m.dst);j=np.minimum(m.src,m.dst)
 idx=n*j-j*(j-1)//2+(i-j);factor=np.where(i==j,-1.,-1/math.sqrt(2))
 # Both directed orders are present at distinct block indices, so divide by sqrt(2).
 bb=n*(n+1)//2;blocks=[coo_matrix((f*factor,(idx,m.k)),shape=(bb,m.nv)).tocsr()for f in m.f.values()]
 A=vstack([m.A,-eye(m.nv),*blocks],format='csc')
 b=np.r_[m.b,np.zeros(A.shape[0]-len(m.b))]
 res=scs.solve(dict(A=A,b=b,c=np.zeros(m.nv)),dict(z=len(m.b),l=m.nv,s=[n]*len(blocks)),verbose=False,eps_rel=1.e-7,eps_abs=1.e-7,max_iters=50000,time_limit_secs=limit)
 print(res['info'],flush=True)
if __name__=='__main__':
 for j in map(int,sys.argv[2:]):
    print('graph',j,flush=True);g=list(all_graphs(5))[j];m=Complement(g);conic(m,float(sys.argv[1]))

