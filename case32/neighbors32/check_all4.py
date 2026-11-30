"""Verify every nonstar four-unit deficit shape and consume all adaptive certificates."""
from pathlib import Path
import json
from exact_adaptive import all_graphs
from check_adaptive import replay
root=Path(__file__).resolve().parent
def main():
    targets=[]
    for i,g in enumerate(all_graphs(4)):
        if any(all(x in e for e in g) for x in range(8)):continue
        path=root/f'adaptive-cert-4-{i}.json'
        assert path.is_file(),path
        saved,_=json.loads(path.read_text());assert tuple(map(tuple,saved))==tuple(g)
        targets.append(path)
    assert len(targets)==18
    for path in targets:replay(path)
    print('exhausted all 18 nonstar four-unit deficit shapes',flush=True)
if __name__=='__main__':main()
