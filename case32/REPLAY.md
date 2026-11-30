Start with RESULTS.md and verify_theorem.py for the final result. The original trial instructions follow.

# Replaying the A(32,16,13) certificates

Use an extracted copy of the package in a writable directory, Python 3.12, and a C++17 compiler. Keep the `neighbors32` directory directly under the root. The trial used NumPy 2.5.5, SciPy 1.18.1, python-flint 0.9.0 and highspy 1.16.0. Set `PYTHONPATH` to the package root if invoking scripts in a different working directory. Run the examples from the indicated directories. Use normal Python, with assertions enabled.

From the root:

    python -m pip install numpy scipy python-flint highspy
    python verify_bundle.py
    python audit32.py
    python c3verify.py c3-raw-input.txt
    c++ -O3 -std=c++17 c3all.cpp -o c3all
    ./c3all c3-raw-input.txt full 300

For order two and four use the commands in INVOLUTIONS.md and ELEMENTARY.md. Each symmetry result includes its proof hypotheses; this concerns permutations of the 32 coordinate positions.

In the neighbors32 directory, first compile the native arithmetic routines. The .dylib suffix is used by the Python loaders on all operating systems. For macOS:

    for s in native_patterns native_edges latticecuts tradecut hyper32 axis32 localscreen; do c++ -std=c++17 -O3 -fPIC -dynamiclib "$s.cpp" -o "$s.dylib" || exit 1; done

On Linux use `-shared` in place of `-dynamiclib`.

    python star_cert.py verify
    python check_low.py
    python check_all4.py
    SLOW_FRACTION_REPLAY=1 python check_adaptive.py adaptive-cert-4-8.json
    python matching_cert.py verify

The manifest at the root lists the 66 five-edge multigraphs. Each entry with status `excluded` includes an exact replay command to invoke in neighbors32; the SHA-256 file verifies the archived inputs. For the complete graph-by-graph certificate replay (some cases take minutes), run `python verify_bundle.py --replay` from the root. A negative result printed by a search is meaningful only after replay exits normally and prints the expected outcome. A solver timeout is an open case. Case 0 has five additional ternary regimes. Its completed subtrees have their own replay entries. See neighbors32/HISTORICAL.md for the earlier trial's analytic balance reduction. The end-of-trial status in that file predates this package.
