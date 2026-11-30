from orderpower import cases
from cyclic32 import templates,partitions
import sys
def emit(order):
 div=[q for q in (1,2,4,8)if order%q==0]
 for i,(A,B) in enumerate(cases(order)):
    vs=A+B;s=len(vs);p,P=templates(A,B,order);p=[x for x in p if x[0]*(x[1]-x[2])<=5]
    seqs=[tuple(reversed(rs))for rs in partitions(26,div)if rs[-1]==order and len(rs)+1<=s and all(sum(q%m==0 for q in rs)<=sum(q%m==0 for q in vs)for m in div if m>1)]
    print(i,len(A),len(B),P,len(p),len(seqs),*vs)
    for o,d,di,k,h,sc in p:print(o,d,di,*k)
    for rs in seqs:print(len(rs),*rs)
if __name__=='__main__':emit(int(sys.argv[1]))

