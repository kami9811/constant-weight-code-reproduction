"""Check integrity, graph labels, stored counts and the length-32 lower bound."""
import argparse
from collections import Counter
import json
from itertools import combinations
from pathlib import Path
import subprocess
import sys

def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case32", type=Path, help="restored case32 directory")
    root = parser.parse_args().case32.resolve()
    subprocess.run([sys.executable, "verify_bundle.py"], cwd=root, check=True)
    sys.path.insert(0, str(root))
    from verify_theorem import audit_graph_files
    manifest = json.loads((root / "manifest.json").read_text())
    audit_graph_files(manifest, root / "neighbors32")
    words = (root / "brouwer-a32.16.13.25").read_text().split()
    assert len(words) == len(set(words)) == 25
    assert all(len(w) == 32 and set(w) <= {"0", "1"} and w.count("1") == 13 for w in words)
    distances = Counter((int(x, 2) ^ int(y, 2)).bit_count() for x, y in combinations(words, 2))
    assert distances == {16: 300}
    summary = json.loads((root / "final_replays.json").read_text())["full_graphs"]
    nodes = {k: sum(v["levels"].values()) for k, v in summary.items()}
    assert nodes == {"2": 748735, "7": 455890, "10": 926360}
    print("25 words, 300 distances equal to 16. Archived node totals:", nodes)

if __name__ == "__main__":
    main()
