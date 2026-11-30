from lift32 import solve
from pathlib import Path
import json,sys,time
order=int(sys.argv[1]);limit=float(sys.argv[2])
for line in Path(f'power{order}-representatives.jsonl').open():
    i,j,A,B,p=json.loads(line)
    if len(sys.argv)>3 and i not in list(map(int,sys.argv[3:])):continue
    t=time.monotonic();status,stats=solve(A,B,[(o,d,tuple(k))for o,d,k in p],limit)
    print(i,j,status,stats,round(time.monotonic()-t,2),flush=True)
    if status:break
