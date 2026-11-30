# Binary constant-weight code A(32,16,13), four-hour trial

The exact value remains open between 25 and 26. The reference 25-word construction was checked directly for weight and all pairwise distances. No 26-word witness was found.

If there are 26 words, define the deficit of a pair as five minus their intersection size. The sum over unordered pairs must equal five. In particular every coordinate occurs either ten or eleven times, with fourteen of the former and eighteen of the latter. The last unresolved four-deficit graph (two disjoint double edges) was excluded and the full four-deficit census replayed. For two different coordinates, the number of words containing both belongs to 2 through 5 when both loads are ten and to 3 through 5 otherwise.

Every graph with a repeated edge is excluded. Therefore exactly five word pairs have distance 18 and the other 320 have distance 16. The defect graph is a forest with at least two nontrivial components (DISTANCES.md).

Of the 66 unlabelled loopless five-edge multigraphs (with multiplicity and isolated vertices omitted), 63 are excluded by proofs in this archive, with no symmetry assumption on the code. The remaining graph indices, using the deterministic enumeration in graph_defects.py, are [2, 7, 10]. All remaining components are paths. In the same indexing, the nontrivial component sizes are {2: [3, 2, 2, 2], 7: [4, 2, 2], 10: [3, 3, 2]}. Edge lists and replay commands for each graph appear in manifest.json. For graph 0 (five disjoint single edges), 5 of five ternary cases were excluded and replayed. These are subdivisions of graph 0.

The coordinate automorphism group of a hypothetical 26-word code is elementary abelian of order at most four. Every nonidentity element moves 20, 22, 24, 26 or 28 coordinates. This also permits the trivial group. It does not by itself decide whether such a code exists. See KLEIN-BOUND.md, ORBIT-BOUND.md and ELEMENTARY.md for the proof and the order-two, -three and -four checks it uses. SHORT-RELATIONS.md also gives two independent short binary relations amongst the ordinary words. PROJECTOR.md gives the rank-five enumeration. No novelty or publication priority claim is made here.

Start with REPLAY.md and verify_bundle.py. The public benchmark and construction are available at https://aeb.win.tue.nl/codes/Andw.html and https://aeb.win.tue.nl/codes/cwc/d16/a32.16.13.25 . No solver timeout or partial traversal counts as a complete graph exclusion.
