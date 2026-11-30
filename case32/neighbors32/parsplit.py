"""Deterministic sparse parity equations forcing an occurrence among unspanned columns."""
import numpy as np
from random import Random
def sparse_events(A,b,positive,tries=2):
 n=len(positive);ones=(1<<n)-1
 def packed(z):return int.from_bytes(np.packbits(np.asarray(z,dtype=np.uint8)%2,bitorder='little').tobytes(),'little')
 neg=ones^packed(positive);extra=1<<n
 rows=list(dict.fromkeys(packed(v)|(int(w)%2)*extra for v,w in zip(A,b)))
 def weight(z):return (z&ones).bit_count()
 pool=set();best=100000
 def add(z):
    if z&extra and not z&neg:
        r=z&ones;pool.add(r)
 for z in rows:add(z)
 # Work over the full binary system. Consistency and the parity of every event
 # follow directly by XORing original equations. Randomness is only a fixed column-order heuristic.
 pivpos=[i for i,x in enumerate(positive)if x];notpos=[i for i,x in enumerate(positive)if not x]
 rng=Random(319331+n)
 for test in range(tries):
    todo=rows[:];done=[];po=pivpos[:]
    if test:rng.shuffle(po)
    elif len(po)>0:po.reverse()
    for idx in notpos+po:
        bit=1<<idx;px=min((q for q in todo if q&bit),key=weight,default=0)
        if not px:continue
        todo.remove(px);todo=[z^px if z&bit else z for z in todo]
        # Store rows with relatively small support for later exact combinations.
        done=[z^px if z&bit and weight(z^px)<=weight(z)+3 else z for z in done]
        done.append(px)
        if not todo:break
    basis=list(dict.fromkeys(rows+done+todo));small=sorted((z for z in basis if not z&neg),key=weight)
    for z in small:add(z)
    # Local decoding in the affine coset with odd right hand side.
    even=[z for z in small if not z&extra and z]
    seeds=sorted((z for z in small if z&extra),key=weight)[:12]
    for x in seeds:
        while True:
            q=min([x]+[x^z for z in even],key=weight)
            if weight(q)>=weight(x):break
            x=q;add(x)
        for z in even[:20]:add(x^z)
 return sorted(pool,key=lambda z:(z.bit_count(),z))
def boolmask(x,n):
 return np.unpackbits(np.frombuffer(x.to_bytes((n+7)//8,'little'),dtype=np.uint8),bitorder='little')[:n].astype(bool)

