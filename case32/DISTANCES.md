# A two-distance reduction, with no coordinate-symmetry assumption

Every hypothetical 26-word code of length 32, constant weight 13 and minimum distance 16 has exactly five unordered word pairs at distance 18. Its other 320 unordered pairs are at distance 16. In particular distances 20 or higher are impossible.

Indeed BALANCED.md forces total deficit E=5. An edge of multiplicity b is precisely a word pair at distance 16+2b. The manifest certificates exclude every five-edge multigraph with a multiple edge. In fact the remaining simple graphs are all forests; each has at least two nontrivial components. One may verify these properties independently by reading the explicit edge lists of the open graphs in manifest.json. This holds for all 26-word codes, including ones with trivial coordinate automorphism group.

Every graph having a vertex of degree at least three has also been excluded. Thus each remaining defect graph is a disjoint union of paths and isolated vertices. In particular each word has at most two partners at distance 18.
