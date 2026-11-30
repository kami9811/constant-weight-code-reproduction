from order3 import *
def inputs():
 for j,g in enumerate(all_graphs(5)):
    G=codegram(g)
    for p in perms3(g):
     for ma in range(2,5):
      for mb in range(4,7):
       m=ma+mb
       if m<8:continue
       for r in range(m-2,min(m,8)+1):
        z=groups(g,p,r)
        if z is None:continue
        oo=sorted(z[0]+z[1]+z[2],key=len);h=[sum(s[0]in ed for ed in g)for s in oo]
        T=[[int(G[s[0],t[0]])if min(len(s),len(t))==1 else int(G[s[0],list(t)].sum()) for t in oo]for s in oo]
        key=f'{j}-'+''.join(map(str,p))+f'-{r}-{ma}-{mb}'
        yield ' '.join(map(str,[key,r,ma,mb,*h,*itertools.chain.from_iterable(T)]))
if __name__=='__main__':print('\n'.join(inputs()))

