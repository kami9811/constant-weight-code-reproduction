"""Replay the incidence bound and the archived exact certificates. Run with assertions on."""
import argparse
import ast
import re
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CERT = ROOT / "neighbors32"
THREE = {2: 16, 7: 23, 10: 22}

def checked(cwd, args, marker):
    result = subprocess.run([sys.executable, *args], cwd=cwd, text=True,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode or marker not in result.stdout:
        raise RuntimeError(f"{args} failed\n{result.stdout[-1500:]}")
    summary = result.stdout.strip().splitlines()[-1]
    print(summary, flush=True)
    return summary

def audit_graph_files(manifest, directory):
    from graph_defects import all_graphs
    def star(edges):
        return bool(set.intersection(*(set(edge) for edge in edges)))
    low = {}
    for size in (2, 3, 4):
        shapes = list(all_graphs(size))
        for index, edges in enumerate(shapes):
            if star(edges):
                continue
            file = (f"cert-2-{index}.json" if size == 2 else
                    f"canonical-cert-3-{index}.json" if size == 3 else
                    f"adaptive-cert-4-{index}.json")
            record = json.loads((directory / file).read_text())[0]
            assert tuple(map(tuple, record)) == edges, file
            low[size] = low.get(size, 0) + 1
    assert low == {2:1, 3:5, 4:18}
    for row in manifest["graphs"]:
        if row["status"] != "excluded":
            continue
        cmd = row["replay_command"]
        if cmd[0] == "star_cert.py":
            assert star(row["edges"]), row
        elif cmd[0] == "check_adaptive.py":
            assert json.loads((directory / cmd[1]).read_text())[0] == row["edges"], row
        elif cmd[0] == "check_matching_all.py":
            assert row["id"] == 0 and len({v for edge in row["edges"] for v in edge}) == 10
        else:
            assert int(cmd[-1]) == row["id"], row
    print("Certificate-to-graph assignments checked, including the low-deficit branches.", flush=True)

def main():
    if not __debug__:
        raise RuntimeError("The certificate scripts use Python assertions.")
    parser = argparse.ArgumentParser()
    parser.add_argument("--last-three", action="store_true",
                        help="replay the final three graph trees after the integrity and witness checks")
    opt = parser.parse_args()
    checked(ROOT, ["verify_bundle.py"], "66 excluded; 0 open.")
    codes = (ROOT / "brouwer-a32.16.13.25").read_text().split()
    assert len(codes) == len(set(codes)) == 25
    assert all(len(word) == 32 and set(word) <= {"0", "1"} and word.count("1") == 13 for word in codes)
    ints = list(map(lambda word: int(word, 2), codes))
    ds = [(x ^ y).bit_count() for i, x in enumerate(ints) for y in ints[:i]]
    assert len(ds) == 300 and min(ds) >= 16
    print(f"Lower bound: 25 words checked, {len(ds)} distances, minimum {min(ds)}.", flush=True)
    manifest = json.loads((ROOT / "manifest.json").read_text())
    audit_graph_files(manifest, CERT)
    if opt.last_three:
        for case, count in THREE.items():
            row = manifest["graphs"][case]
            assert row["id"] == case
            assert row["status"] == "excluded"
            result = checked(CERT, row["replay_command"], f"frame {case} verify False ")
            levels = ast.literal_eval(re.search(r"\{[^}]*\}", result)[0])
            assert levels[0] == 1 and levels[1] == count
        return
    checked(CERT, ["star_cert.py", "verify"], "5 229")
    checked(CERT, ["check_low.py"], "canonical-cert-3-7.json")
    checked(CERT, ["check_all4.py"], "exhausted all 18")
    for row in manifest["graphs"]:
        checked(CERT, row["replay_command"], row["expected"])
    print("All unconditional graph exclusions replayed; A(32,16,13) = 25.", flush=True)

if __name__ == "__main__":
    main()
