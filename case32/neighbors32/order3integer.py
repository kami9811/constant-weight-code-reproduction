from order3 import *
from scipy.optimize import milp,Bounds,LinearConstraint
def main():
 cnt=Counter()
 for pa in sorted(Path().glob('c3-root-*.jsonl')):
    j=int(pa.stem.split('-')[-1]);g=list(all_graphs(5))[j]
    for line in pa.read_text().splitlines():
        rec=json.loads(line)
        if not isinstance(rec,list)or rec[4]!='survives':continue
        p,n,a,b=rec[:4];res,_=initial(g,p,n,a,b);A,bb,U,labs,os,C,K=res
        r=milp(np.zeros(len(U)),integrality=np.ones(len(U)),constraints=LinearConstraint(A,bb,bb),bounds=Bounds(0,16),options={'time_limit':30})
        print(j,p,n,a,b,r.status,getattr(r,'mip_node_count',None),flush=True);cnt[r.status]+=1
 print(cnt)
if __name__=='__main__':main()

