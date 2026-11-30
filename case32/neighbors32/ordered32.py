"""Exact ordered column enumeration. Dependent pivots impose further finite-angle constraints at zero rank cost."""
import time,json,sys,math
from pathlib import Path
from collections import Counter
import numpy as np
import signedmatch
from framesearch import Frame,matvec,issq,gramdet,PRIMES,hil,locally_square,Cuts,checkcert
from cell32 import hypermetrics
from cap32 import parity
from parsplit import sparse_events,boolmask
def solve(j,case,seconds,act,flavor='ordinary'):
 if case>=0:signedmatch.case=case;f=signedmatch.Frame(0);tag=f'm{case}'
 else:f=Frame(j);tag=str(j)
 path=Path(f'ordered-{tag}.jsonl');cache={};cnt=Counter();start=time.monotonic()
 if path.exists():
    for s in path.open():
        p,c=json.loads(s);cache[tuple((a,tuple(x))for a,x in p)]=c
 log=path.open('a')if act=='build'else None
 def emit(key,c):
    if log:log.write(json.dumps([key,c],separators=(',',':'))+'\n');log.flush()
    return False
 def die(key,code):
    if act=='verify':assert cache[key]==[code]
    return emit(key,[code])
 def go(key,K,adj,den,F,hs,ats,XS,TS,NS,PT,grp):
    if time.monotonic()-start>seconds or Path('STOP-RESEARCH').exists():raise TimeoutError
    if act=='build'and key in cache:return False
    k=len(key);r=len(K);cnt[k,r]+=1;bas=[a for a,t in key]
    def pick(sel):
        nonlocal ats,XS,TS,NS
        ats=[ats[i]for i in sel];XS=[XS[i]for i in sel];TS=[TS[i]for i in sel];NS=[NS[i]for i in sel]
    if case>=0:
        err=f.req-f.err[bas].sum(axis=0)if k else f.req
        if min(err)<0:return die(key,'categories')
        if ats:pick(np.flatnonzero((f.err[ats]<=err).all(axis=1)))
    if r>=2 and r<5 and ats:
        good={0:True}
        for q in set(NS)-{0}:
            delta=q*f.L*den;form=f.d*q*(f.L if (r+1)%2 else 1);remaining=4-r
            good[q]=(remaining>0 or issq(form))and all(not (h^hil(F,delta,p)^hil(form,-1,p))for p,h in zip(PRIMES,hs)if remaining<2 or locally_square(-form,p))
        pick([i for i,q in enumerate(NS)if good[q]])
    if ats and 2<=k<=5:pick(np.flatnonzero(hypermetrics(f,bas,PT,ats,TS)))
    if not ats:return die(key,'empty')
    aa=np.array(ats);tt=np.array(TS,int).reshape(len(aa),k);A,b=f.system(aa,tt,bas,PT)
    if r==4:
        d=math.gcd(*NS)
        if not d:return die(key,'line')
        hh,rr=divmod(den*f.L,d);sq=[q//d for q in NS];zz=[math.isqrt(q)for q in sq];assert all(v*v==q for v,q in zip(zz,sq))
        if rr or hh%2:return die(key,'line')
        if max([hh]+sq)<2**42:
            z=np.array(zz,int)%2;E=np.vstack((A,sq,z,z*(1-f.cs[aa]),z*f.U[aa,:f.n].T,z*tt.T));target=np.r_[b,hh,np.zeros(2+f.n+k,int)]
            if parity(E,target)is not None:return die(key,'parity')
            A=np.vstack([A,sq]);b=np.r_[b,hh]
    if act=='verify':
        save=cache[key]
        if save[0]=='ray':checkcert(A,b,save[1]);return False
    cut=Cuts(A,b);allv=np.ones(len(ats),bool)
    if act=='build'and (co:=cut.local(allv,b))is not None:return emit(key,['ray',co])
    if k>=14:
        print('ORDERED FRONTIER',tag,k,r,repr(key),len(ats),flush=True);return True
    # All candidate columns meeting a chosen event form a mandatory family. For
    # special columns the stabilizer of the distinguished exceptional endpoint suffices.
    best=(len(ats)+10,None,None,None)
    def offer(idx,G):
        nonlocal best
        if len(idx)==0:return
        rep=G.min(axis=0)
        keys=[(f.types[ats[i]][0],int(rep[f.types[ats[i]][1]]),TS[i])for i in idx];score=len(set(keys))
        if score<best[0]:best=(score,np.asarray(idx,int),G,keys)
    if case>=0:
        for e,rem in enumerate(err):
            if rem<=0:continue
            # Both signs have been distinguished in the root subgroup.
            GG=grp if e<2 else grp[grp[:,1<<int(np.flatnonzero(np.array(json.loads(Path('matching-ternary.json').read_text())[case][1][0][1:11]))[e-2])]==1<<int(np.flatnonzero(np.array(json.loads(Path('matching-ternary.json').read_text())[case][1][0][1:11]))[e-2])]
            offer(np.flatnonzero(f.err[aa,e]),GG)
    if best[1] is None or best[0]>2:
        # Now select an arbitrary event using the full stabilizer. Its orbit
        # closure remains mandatory and preserves all earlier lexicographic filters.
        rr0=grp.min(axis=0);canon=[(c,int(rr0[m]),t)for a,t in zip(ats,TS)for c,m in [f.types[a]]]
        def general(idx):
            if len(idx)==0 or len(idx)>max(25,best[0]*12):return
            chosen={canon[i]for i in idx}
            if len(chosen)>=best[0]:return
            offer([i for i,u in enumerate(canon)if u in chosen],grp)
        for x,y in zip(A,b):
            if y>0:general(np.flatnonzero(x>0))
            if y<0:general(np.flatnonzero(x<0))
            if y%2:general(np.flatnonzero(x%2))
        if best[1] is None:offer(np.arange(len(ats)),grp)
    score,ix,sgroup,keys=best
    # Rare chosen classes, small radius first. Within equal radii break ties by
    # canonical orbit label; earlier orbits cannot occur later in the chosen family.
    members={}
    for i,q in zip(ix,keys):members.setdefault(q,[]).append(int(i))
    opts=sorted(members,key=lambda q:(NS[members[q][0]],q));mask=np.ones(len(ats),bool)
    rays={}if act=='build'else {int(i):c for i,c in save[1]};used=[]
    for no,q in enumerate(opts):
        if no and no%3==0:
            if act=='verify'and no in rays:checkcert(A[:,mask],b,rays[no]);used.append([no,rays[no]]);break
            if act=='build':
                co=cut.local(mask,b)
                if co is not None:
                    if co=='empty':assert not mask.any()
                    used.append([no,co]);break
        i=members[q][0];a=ats[i];x=XS[i];u=matvec(adj,x);D=NS[i];m=f.types[a][1]
        if D:
            delta=D*f.L*den;FF=f.d*D*(f.L if (r+1)%2 else 1);hs1=tuple(v^hil(F,delta,p)for p,v in zip(PRIMES,hs))
            pad=[[(D*adj[j][l]+u[j]*u[l])//den for l in range(r)]+[-u[j]]for j in range(r)];adj1=pad+[[-t for t in u]+[den]]
            K1=[list(row)+[t]for row,t in zip(K,x)]+[list(x)+[f.rad[a]]];assert gramdet(K1)==D
        else:FF,hs1,K1,adj1=F,hs,K,adj
        ns=[];nx=[];nt=[];nd=[]
        for h0,y,t,ny,av in zip(ats,XS,TS,NS,mask):
            if not av:continue
            off=sum(q*z for q,z in zip(u,y))
            for ell,v in f.edge(a,h0):
                if D:
                    z=D*ny-(den*v-off)**2
                    if z<0 or (r==4 and z):continue
                    assert z%den==0;z//=den;yy=y+(v,)
                else:
                    if den*v!=off:continue
                    z=ny;yy=y
                ns.append(h0);nx.append(yy);nt.append(t+(ell,));nd.append(z)
        BB=[list(row)+[t]for row,t in zip(PT,TS[i])]+[list(TS[i])+[0]]
        if go(key+((a,TS[i]),),K1,adj1,D if D else den,FF,hs1,ns,nx,nt,nd,BB,sgroup[sgroup[:,m]==m]):return True
        mask[members[q]]=False
    if act=='verify':assert dict(used)==rays
    return emit(key,['branches',used])
 ids=[i for i,x in enumerate(f.rad)if x>=0]
 try:ans=go((),[],[],1,f.d,f.hs,ids,[()]*len(ids),[()]*len(ids),[f.rad[i]for i in ids],[],f.grp)
 except TimeoutError:ans='TIME'
 if log:log.close()
 print('ordered',tag,act,ans,str(dict(cnt)),round(time.monotonic()-start,2),flush=True)
if __name__=='__main__':
 for arg in sys.argv[3:]:
    solve(0 if arg[0]=='m'else int(arg),int(arg[1:])if arg[0]=='m'else -1,int(sys.argv[2]),sys.argv[1])

