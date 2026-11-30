"""Replay ternary saturation and each of its five verified residual cases."""
from pathlib import Path
import json,sys,subprocess
root=Path(__file__).resolve().parent
def checked(args,needle):
 q=subprocess.run([sys.executable,*args],cwd=root,capture_output=True,text=True)
 if q.returncode or needle not in q.stdout:raise RuntimeError((args,q.stdout[-200:],q.stderr[-300:]))
if __name__=='__main__':
 m=json.loads((root.parent/'manifest.json').read_text());rows=m['completed_matching_subcases'];assert sorted(r['branch']for r in rows)==list(range(5))
 checked(['matching_cert.py','verify'],"'terminal': 5")
 for r in rows:checked(r['replay_command'],r['expected'])
 print('all five matching regimes excluded',flush=True)
