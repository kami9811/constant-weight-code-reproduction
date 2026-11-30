"""Exchange-consistent pair counts over the surviving decorated column types."""
from arc32 import *
from scipy.sparse import coo_matrix,hstack,vstack
import argparse
def build(g,arc,integral=False,coarse=False):
 n=arc.n;grp=autos(g,n);ms=np.arange(1<<n);reps=grp.min(axis=0);fix=grp.argmin(axis=0)
 rootm=list(set(map(int,reps)));subs={m:grp[grp[:,m]==m].min(axis=0)for m in rootm}
 def direct(m,p):
    r=int(reps[m]);return r,int(subs[r][grp[fix[m],p]])
 # raw root pattern data for reversal and exact averaged coefficients
 xyz={};comps=[];rhs=[];varnames=[];IB=[];JB=[];DB=[];edgeidx={}
 def new(name):
    j=len(varnames);varnames.append(name);return j
 def entries(rows,values,j,offset=0):
    IB.extend(map(int,rows+offset));JB.extend([j]*len(rows));DB.extend(values)
 for (c,m),P in arc.types.items():
    if not P:continue
    k=10+c-m.bit_count();bits=[m>>a&1 for a in range(n)]+[1]*k+[0]*(26-n-k)
    st=Exact(g,[bits]);U=st.leverage(st.patterns());by=collections.defaultdict(list)
    for it,y in enumerate(U):
        mj=sum(int(y[a])<<a for a in range(n));d=int(sum(y))-10;tgt=(d,int(reps[mj]))
        if tgt not in arc.types:continue
        meet=(m&mj).bit_count()+sum(int(y[a])for a in range(n,len(y)) if st.types[a][0])
        t=meet-4+int(c==d==0)
        if t not in vals(c,d):continue
        h=m if c else (1<<n)-1-m;z=mj if d else (1<<n)-1-mj
        f=sum((h>>a&1)*(z>>b&1)+(h>>b&1)*(z>>a&1)for a,b in g)
        dot=sg(c,d)*(base(c,d)-f)-6*t
        by[d,*direct(m,mj),*direct(mj,m),t,dot].append(it)
    M,b,_=st.system(U);tags=[(d,t)for d in range(2)for t in vals(c,d)]
    for si,spec in enumerate(P):
        xi=xyz[c,m,si]=new(('x',c,m,si));offset=len(rhs)
        bc=np.r_[b,[spec[d].count(t)for d,t in tags]]
        nz=np.flatnonzero(bc);entries(nz,-bc[nz],xi,offset)
        rhs.extend([0]*len(bc))
        for (d,ma,mb,ra,rb,t,dot),ix in by.items():
            for sj,sq in enumerate(arc.types[d,ra]):
                if not supports(c,spec,d,sq,t,dot):continue
                first=(c,ma,si,d,mb,sj,t);rev=(d,ra,sj,c,rb,si,t)
                # Label explicitly by the minimum among the two oriented orbit names.
                key=min(first,rev)
                if key not in edgeidx:edgeidx[key]=new(('e',*key))
                jj=edgeidx[key];feature=M[:,ix].mean(axis=1);nz=np.flatnonzero(feature);entries(nz,feature[nz],jj,offset)
                IB.append(offset+len(b)+tags.index((d,t)));JB.append(jj);DB.append(1.)
 # Exact root incidence constraints, with good rows exchangeable.
 rootf={}
 for (c,m,si),xx in xyz.items():
    nbits=[(int(k)>>i&1 for i in range(n))for k in []]
    orbit=sorted(set(map(int,grp[:,m])));V=np.array([[k>>i&1 for i in range(n)]for k in orbit],float)
    y=np.r_[[int(c==h)for h in range(2)],V.mean(axis=0)*(c==0),V.mean(axis=0)*(c==1),[(V[:,i]*V[:,j]).mean()for i in range(n)for j in range(i)]]
    nz=np.flatnonzero(y);entries(nz,y[nz],xx,len(rhs))
 D=collections.Counter(g);ds=np.array([sum(v in ed for ed in g)for v in range(n)])
 rhs.extend([14,18,*list(5+ds),*list(8-ds),*[5-D[j,i]for i in range(n)for j in range(i)]])
 A=coo_matrix((DB,(IB,JB)),shape=(len(rhs),len(varnames))).tocsr()
 return A,np.asarray(rhs),varnames
def main(j,tim):
 g=list(all_graphs(5))[j];arc=Arc(g);arc.check(0);A,b,names=build(g,arc);print('size',j,A.shape,A.nnz,flush=True)
 r=linprog(np.zeros(A.shape[1]),A_eq=A,b_eq=b,bounds=(0,None),method='highs',options={'time_limit':tim})
 print('PAIR',j,r.status,r.message,flush=True)
 if r.success:
    sel=[(n,round(float(v),7))for n,v in zip(names,r.x)if n[0]=='x'and v>1.e-8];Path(f'pair-feasible-{j}.json').write_text(json.dumps(sel))
if __name__=='__main__':
 for j in map(int,sys.argv[2:]):main(j,float(sys.argv[1]))

