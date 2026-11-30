"""Resume a normal tree from completed nodes of independent first-child jobs."""
from pathlib import Path
import sys,json,subprocess
j=int(sys.argv[1]);dst=Path(f'finish-{j}.jsonl');sources=[Path(f'quick-{j}.jsonl'),*sorted(Path('.').glob(f'tail-{j}-*.jsonl'))]
with dst.open('wb') as out:
 for f in sources:
  data=f.read_bytes()
  if data:out.write(data[:data.rfind(b'\n')+1])
subprocess.run([sys.executable,'finishsearch.py','build','125',str(j)],check=True)
