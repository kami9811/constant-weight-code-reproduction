from pathlib import Path
import json
for s in Path('power4-representatives.jsonl').open():
    i,j,A,B,p=json.loads(s);print(i,j,len(A+B),len(p),*A,*B)
    for o,d,k in p:print(o,d,*k)

