"""Check file integrity and, optionally, rerun every archived unconditional graph exclusion."""
from pathlib import Path
import hashlib,json,sys,subprocess
root=Path(__file__).resolve().parent
def digest(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def run(row):
 p=subprocess.run([sys.executable,*row['replay_command']],cwd=root/'neighbors32',capture_output=True,text=True)
 if p.returncode or row['expected'] not in p.stdout:raise RuntimeError((row,p.stdout[-500:],p.stderr[-500:]))
 print(row.get('id',row.get('branch')),p.stdout.strip().splitlines()[-1],flush=True)
if __name__=='__main__':
 for line in (root/'SHA256SUMS').read_text().splitlines():
  h,n=line.split('  ',1);assert digest(root/n)==h,n
 from graph_defects import all_graphs
 manifest=json.loads((root/'manifest.json').read_text());g=list(all_graphs(5));recs=manifest['graphs']
 assert len(recs)==len(g)==66 and all(r['id']==j and r['edges']==[list(e)for e in edges] for j,(r,edges)in enumerate(zip(recs,g)))
 closed=[r for r in recs if r['status']=='excluded'];print('Integrity and labelled edge lists verified.',len(closed),'excluded;',66-len(closed),'open.')
 if '--replay'in sys.argv:
  used=set()
  for row in [*closed,*manifest['completed_matching_subcases']]:
   key=tuple(row['replay_command'])
   if key not in used:run(row);used.add(key)
