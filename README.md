# Three optimal binary constant-weight codes

Yuta Kawakami. Certificates for the upper bounds excluding 20, 29, and 26 words at parameters (27,14,12), (29,14,11), and (32,16,13), respectively. Known attaining constructions are credited in [PROVENANCE.md](PROVENANCE.md). The certified upper bounds concern all binary codes with these parameters.

## Reproduce the results

Use normal CPython 3.12 with assertions enabled, a C++17 compiler, and about 0.6 GB of scratch space for unpacking before compilation. From this checkout run the following commands. The first command downloads three small, hash-pinned witnesses. For offline replay supply `--witness-dir DIR` containing the three original filenames in `witnesses.json`.

```sh
python3 prepare.py ../cw-replay
python3 ../cw-replay/case27/exact27_closure.py
python3 ../cw-replay/case29/verify29.py
python3 check_handoff.py ../cw-replay/case32
```

The first two case checkers execute the complete arithmetic and finite enumerations described in [the length-27 proof](case27/exact27.md) and [the length-29 proof](case29/exact29.md). The length-32 handoff check verifies the input digests, regenerates 66 graph labels, checks the assignments for all deficit levels covered by these files, checks the attaining code, and compares the **recorded** sizes of the last three search trees. To recompute the exclusions, run the full replay below.

### Full length-32 replay

Install NumPy, SciPy, python-flint, and highspy in the Python environment used for replay. The original versions are documented in [REPLAY.md](case32/REPLAY.md). Inspect [RESULTS.md](case32/RESULTS.md) for the mathematical reductions, separate small-deficit argument, and final three searches. The seven arithmetic libraries are expected beside the Python loaders. Run these commands in a POSIX shell from the checkout root with the same Python environment active.

```sh
cd ../cw-replay/case32
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
case "$(uname -s)" in
  Darwin) linkflag=-dynamiclib ;;
  Linux) linkflag=-shared ;;
  *) exit 1 ;;
esac
(
  set -e
  cd neighbors32
  for module in native_patterns native_edges latticecuts tradecut hyper32 axis32 localscreen; do
    c++ -O3 -std=c++17 -fPIC "$linkflag" "$module.cpp" -o "$module.dylib"
  done
) && python3 verify_theorem.py
```

The final success message is `All unconditional graph exclusions replayed; A(32,16,13) = 25.` The optional `python3 verify_theorem.py --last-three` replays the three newly completed graph trees from their roots. The original final-three replay visited 2,130,985 nodes. Independent audits and their command lines are listed in the length-32 proof. Some discovery scripts for symmetry-restricted cases are preserved for fidelity to the source checksum manifest. The proof of the three values uses unrestricted upper-bound tests.

## Layout and integrity

`contents.json` pins the restored SHA-256 for each of the 431 project files. Large files have individual gzip storage to fit ordinary Git and are expanded by `prepare.py`. The restored length-32 directory reproduces all 421 files in the original archive, including its internal checksum manifest and the external witness supplied at preparation time. [PROVENANCE.md](PROVENANCE.md) records source digests, credits and redistribution treatment.

## Lean proof of the constant-weight deficit budget

`ConstantWeight.budget_identity` counts pairs of rows through each column of the binary incidence matrix. Under a constant row weight and a cap on each pairwise overlap it proves that the total deficit plus the sum of the quadratic column penalties equals the budget. `ConstantWeight.deficit_le_budget` proves the bound on the total deficit, and `ConstantWeight.paper_budgets` evaluates the balanced-column budgets at lengths 27, 29 and 32 as 2, 29 and 5. The individual graph exclusions use the case verifiers described above.

The [Lean source](lean/DeficitBudget.lean) includes the statements and their axiom reports. With Elan installed, run these commands from the repository root. The project pins Lean 4.32.2 and the mathlib revision. The cache command downloads the compiled dependencies for the imports in this file.

```sh
cd lean
sed -n 's/^import //p' DeficitBudget.lean | xargs lake exe cache get
lake build
lake env lean DeficitBudget.lean
lake env leanchecker --verbose DeficitBudget
```
