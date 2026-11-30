from pathlib import Path
import sys,time,subprocess
from audit_frontier import complete
j=int(sys.argv[1]);end=time.monotonic()+310
while time.monotonic()<end:
 if Path(f'audited-{j}.json').exists():break
 if complete(Path(f'quick-{j}.jsonl')):
  left=int(end-time.monotonic())
  if left>25:subprocess.run([sys.executable,'parallel_replay.py',str(j),str(min(220,left-10)),'3'])
  break
 time.sleep(1)
