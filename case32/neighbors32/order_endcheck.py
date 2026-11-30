"""Partition ordered-tree replay by the first coordinate type (skip only first children)."""
import sys,os,concurrent.futures,time,hashlib,json,subprocess
from pathlib import Path
from audit_frontier import complete
tag=sys.argv[1];p=Path(f'ordered-{tag}.jsonl');d=Path(f'audited-{tag}.json');workers=3
if len(sys.argv)>2:
 i=int(sys.argv[2]);src=Path('ordered32.py').read_text();key="    if act=='build'and key in cache:return False"
 assert src.count(key)==1;src=src.replace(key,f'    if len(key)==1 and key[0][0]%{workers}!={i}:return False\n'+key)
 ns={'__name__':'replay','__file__':'ordered32.py'};exec(compile(src,'ordered32.py','exec'),ns);ns['solve'](0 if tag.startswith('m')else int(tag),int(tag[1:])if tag.startswith('m')else -1,205,'verify')
else:
 start=time.monotonic()
 while not d.exists()and not complete(p)and time.monotonic()-start<90:time.sleep(1)
 if d.exists()or not complete(p):sys.exit(0)
 def check(i):
  a=subprocess.run([sys.executable,__file__,tag,str(i)],capture_output=True,text=True,timeout=223)
  ret=[l for l in a.stdout.splitlines()if ' verify False 'in l]
  if a.returncode or not ret:raise ValueError((a.stdout[-400:],a.stderr[-400:]))
  return ret[-1]
 with concurrent.futures.ThreadPoolExecutor(max_workers=workers)as pool:rows=list(pool.map(check,range(workers)))
 if not d.exists():d.write_text(json.dumps(dict(graph=tag if tag.startswith('m')else int(tag),solver='ordered32.py',certificate=p.name,bytes=p.stat().st_size,sha256=hashlib.file_digest(p.open('rb'),'sha256').hexdigest(),replay=f'ordered {tag} verify False (all first-child partitions)',partitions=rows),indent=2)+'\n')
 print('verified',tag,flush=True)
