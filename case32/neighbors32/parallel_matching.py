"""Specialize the partitioned replay to a single ternary regime of the matching graph."""
from pathlib import Path
import sys,hashlib,json,os,subprocess,concurrent.futures
j=int(sys.argv[1]);workers=4
if len(sys.argv)>2:
 i=int(sys.argv[2]);src=Path('quickmatch.py').read_text();needle="        if action=='build'and key in logs:return False";assert src.count(needle)==1
 src=src.replace(needle,f'        if len(key)==1 and key[0][0]%{workers}!={i}:return False\n'+needle)
 ns={'__name__':'replay','__file__':'quickmatch.py','case':j};exec(compile(src,'quickmatch.py','exec'),ns);ns['Frame'](0).run(145,'verify')
else:
 def lane(i):
  q=subprocess.run([sys.executable,__file__,str(j),str(i)],capture_output=True,text=True,timeout=158)
  z=[l for l in q.stdout.splitlines()if f'frame g0t{j} verify False 'in l]
  if not z or q.returncode:raise ValueError((q.stdout[-200:],q.stderr[-300:]))
  return z[-1]
 with concurrent.futures.ThreadPoolExecutor(max_workers=workers)as pool:notes=list(pool.map(lane,range(workers)))
 p=Path(f'quickmatch-{j}.jsonl');d=Path(f'audited-m{j}.json')
 if not d.exists():d.write_text(json.dumps(dict(graph=f'm{j}',solver='quickmatch.py',certificate=p.name,bytes=p.stat().st_size,sha256=hashlib.file_digest(p.open('rb'),'sha256').hexdigest(),replay=f'frame g0t{j} verify False (all first-child partitions)',partitions=notes),indent=2)+'\n')
 print('verified matching',j,flush=True)
