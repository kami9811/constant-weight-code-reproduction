import sys,json
import exact_adaptive,check_adaptive
from pathlib import Path
from signed_split import split
P=Path(__file__).resolve().with_name('signed4g8.json')
if len(sys.argv)>1:
    check_adaptive.split=split;check_adaptive.replay(P)
else:
    exact_adaptive.split=split;G=list(exact_adaptive.all_graphs(4))[8]
    ans,stats,rows=exact_adaptive.path_search(G,4)
    print(ans,stats,len(rows),flush=True)
    if not ans:P.write_text(json.dumps([G,rows],separators=(',',':')))
