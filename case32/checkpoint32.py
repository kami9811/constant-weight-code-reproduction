"""Create a resumable snapshot of only the open five-edge search frontiers."""
from pathlib import Path
import sys,json,zipfile,hashlib
root=Path(__file__).resolve().parent;d=root/'neighbors32'
m=json.loads((root/'manifest.json').read_text());openids=[r['id'] for r in m['graphs'] if r['status']=='open']
zs=[];helptext=['Extract next to the evidence ZIP, into the same root. No optimizer status or incomplete root is a proof.','Use the native build commands in REPLAY.md first.']
def put(n):
 p=d/n
 if p.exists():zs.append(p)
for j in openids:
 if j==0:
  done={i['branch']for i in m['completed_matching_subcases']}
  for t in set(range(5))-done:
   for n in [f'ordered-m{t}.jsonl',f'quickmatch-{t}.jsonl',f'focus-match{t}.jsonl']:put(n)
  helptext.append('For open matching regimes run python ordered32.py build 7200 m3 or m4 as applicable, then use verify.')
 else:
  for n in [f'quick-{j}.jsonl',f'ordered-{j}.jsonl',f'finish-{j}.jsonl']:put(n)
  for p in d.glob(f'tail-{j}-*.jsonl'):zs.append(p)
helptext+=['Unconditional graph search: python quickscreen.py build 7200 GRAPH in neighbors32; then python quickscreen.py verify 7200 GRAPH and check that the root result is False in verify mode.','tail-GRAPH-LANE.jsonl stores only completed non-root branches of the identical quickscreen search. With the builder stopped, complete JSON lines from these files may be appended to quick-GRAPH.jsonl prior to resumption. The verifier rechecks the complete tree.','The last line of any interrupted file is retained only if valid JSON. Any closed descendant may be reused.']
dest=root/'constant-weight-32-checkpoints.zip';temp=dest.with_suffix('.tmp')
with zipfile.ZipFile(temp,'w',zipfile.ZIP_DEFLATED,compresslevel=2)as z:
 z.writestr('RESUME.txt','\n'.join(helptext)+'\n')
 for p in sorted(set(zs)):
  with p.open('rb') as f:buf=f.read()
  end=buf.rfind(b'\n');buf=buf[:end+1]
  if buf:json.loads(buf.splitlines()[-1])
  z.writestr('neighbors32/'+p.name,buf)
with zipfile.ZipFile(temp)as z:assert z.testzip() is None
temp.replace(dest);print('saved',len(zs),'files',dest.stat().st_size,'bytes')
