"""Check root subtrees in disjoint residue classes; each lane also verifies the root rays."""
import os,sys,subprocess,time,concurrent.futures,hashlib,json
from pathlib import Path
def verify(j,wall,workers):
 import quickscreen
 if os.environ.get('CW_REPLAY_LANE'):
  # Restrict only entry into a first child. All operations at the root stay unchanged.
  lane=int(os.environ['CW_REPLAY_LANE'])-1;src=Path(quickscreen.__file__).read_text()
  key='        if action==\'build\'and key in logs:return False'
  assert src.count(key)==1
  src=src.replace(key,'        if len(key)==1 and key[0][0]%'+str(workers)+'!='+str(lane)+':return False\n'+key)
  ns={'__name__':'_lane','__file__':quickscreen.__file__};exec(compile(src,quickscreen.__file__,'exec'),ns);ns['Frame'](j).run(wall,'verify');return
 def replay(i):
  env=dict(os.environ,CW_REPLAY_LANE=str(1+i));q=subprocess.run([sys.executable,__file__,str(j),str(wall),str(workers)],env=env,capture_output=True,text=True,timeout=wall+12)
  line=[s for s in q.stdout.splitlines()if f'frame {j} verify False 'in s]
  if q.returncode or not line:raise RuntimeError((q.returncode,q.stdout[-300:],q.stderr[-300:]))
  return line[-1]
 with concurrent.futures.ThreadPoolExecutor(max_workers=workers)as pool:notes=list(pool.map(replay,range(workers)))
 print(f'graph {j} verify False in all {workers} disjoint root partitions',flush=True)
 p=Path(f'quick-{j}.jsonl');outfile=Path(f'audited-{j}.json')
 if not outfile.exists():outfile.write_text(json.dumps(dict(graph=j,solver='quickscreen.py',certificate=p.name,bytes=p.stat().st_size,sha256=hashlib.file_digest(p.open('rb'),'sha256').hexdigest(),replay=f'frame {j} verify False (partitioned; all branches)',partitions=notes),indent=2)+'\n')
if __name__=='__main__':verify(*map(int,sys.argv[1:]))
