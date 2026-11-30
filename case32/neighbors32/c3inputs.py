from order3 import *
with open('../c3-input.txt','w') as f:
 for pa in sorted(Path().glob('c3-root-*.jsonl')):
    j=int(pa.stem.split('-')[-1]);g=list(all_graphs(5))[j];G=codegram(g)
    for line in pa.read_text().splitlines():
        rec=json.loads(line)
        if not isinstance(rec,list)or rec[4]!='survives':continue
        p,r,a,b=rec[:4];assert r==7 and a+b==8
        ba,gf,gm=groups(g,p,r);oo=sorted(ba+gf+gm,key=len)
        assert list(map(len,oo))==[1]*5+[3]*7
        h=[sum(s[0]in ed for ed in g)for s in oo]
        T=[[int(G[s[0],t[0]])if min(len(s),len(t))==1 else int(G[s[0],list(t)].sum())for t in oo]for s in oo]
        f.write(' '.join(map(str,[f'{j}-'+''.join(map(str,p))+f'-{a}-{b}',a,*h,*itertools.chain.from_iterable(T)]))+'\n')

