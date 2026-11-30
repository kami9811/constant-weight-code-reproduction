from itertools import combinations
from collections import Counter
from pathlib import Path
src=Path('lower29-source.txt').read_text().splitlines()
orbits=[]
for word in src[1:]:
 chunks=[word[:1]]+[word[j:j+7] for j in range(1,29,7)]
 for k in range(7):
  orbits.append(''.join(g[k%len(g):]+g[:k%len(g)]for g in chunks))
assert len(set(orbits))==28 and {s.count('1') for s in orbits}=={11}
ds=Counter((int(a,2)^int(b,2)).bit_count()for a,b in combinations(orbits,2));assert min(ds)==14
print('28 distinct, uniform weight 11, distances',ds)
Path('lower29-witness.txt').write_text('\n'.join(orbits)+'\n')
