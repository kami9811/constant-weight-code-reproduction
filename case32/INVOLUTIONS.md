# The support of a coordinate involution

Assume a binary code of 26 words of length 32, weight 13 and minimum distance 16. The balance and pair intersection bounds used below are in BALANCED.md. Write m for the number of swapped pairs of coordinates, r for the number of swapped pairs of words, and δ_i for the deficit between the words of moving pair i. Fixed words are fixed individually. All coordinate pairs below refer to distinct coordinates. An involution preserves each of the two coordinate classes A (weight 10) and B (weight 11).

For each moving word pair i put a one in position j of W_i when its two words differ at swapped coordinate pair j. Thus |W_i|=8+δ_i, so m≥8. For the jth swapped coordinate pair of class c and intersection ℓ, the number of mixed moving word orbits at j is c−ℓ, at least 5 (at least 6 in class B). Distinct columns guarantee r>0. Give each mixed entry the sign of the difference of the two bits in one representative word at that coordinate pair. The inner product of signed rows i,j equals the difference of the two intersections of a word in orbit i with the two words in j. Its parity is |W_i∩W_j| mod 2. An odd value forces at least one of the latter intersections below five; each occurs twice among the four cross pairs. It follows that

    5 ≥ Σ δ_i + 2 #{i<j : |W_i∩W_j| is odd}.

For m=9 at most two mixed rows have weight 9, since k such rows already cost k+2·C(k,2)=k². There is at least one swapped B pair, so r≥6. At least four remaining mixed rows have one hole in nine positions. If all holes coincide, that coordinate pair has at most k≤2 mixed rows. If they are not all the same, at least three pairs of rows have different holes. Each such pair meets in seven, contradicting the bound five.

For m=16 no coordinates are fixed, hence no odd-weight row can be fixed. Each of 13 moving row pairs satisfies 13=8+δ_i+2j_i, so its deficit is odd. This exceeds the total five.

For m=15 the two fixed coordinates have the same class, of weight c. Every fixed row uses exactly one of them. Among the r moving pairs let n₀ and n₂ count those using neither and both fixed coordinates, respectively. The deficit within each such pair is odd by the parity of the moving-coordinate weight. The intersection of the two fixed coordinates is 2n₂, and their combined incidence gives n₀−n₂=13−c. For c=11 their intersection is at least three, so n₂≥2 and n₀+n₂≥6. For c=10 their intersection is at least two and n₀+n₂≥5. Equality throughout forces n₂=1 and n₀=4. All five defects are used on these five moving pairs. The four n₀ pairs avoid both fixed A coordinates; each of those columns then has at least four defects among avoiding words, exceeding the budget three in BALANCED.md.

## Eight swapped pairs

All moving row pairs are mixed on all eight positions and δ_i=0. Each has a fixed five-set F_i on the sixteen fixed coordinates. Summing the two intersections between one moving word and the two in another orbit gives 8+2|F_i∩F_j|≤10. Thus F_i intersect pairwise in at most one point. There must be a moved B coordinate, hence at least six moving row orbits. For seven of the five-sets the 35 incidences on 16 points force at least 22 pair intersections by integer convexity, exceeding C(7,2). Hence r=6 and there are fourteen fixed words.

The 30 incidences have total pair intersections 14 or 15. For minimum 14 the coordinate degrees are fourteen twos and two ones. The fourteen pairs on six row indices form K₆ minus one edge, with singletons at its endpoints. For 15 intersections the identity Σ(t−1)(t−2)/2=1 on the sixteen coordinate degrees t forces exactly one exceptional degree, zero or three. With a zero the fifteen pair sites realize K₆. With a triple, its three edges are covered there, twelve pair sites cover the other edges and three singleton sites (at the triple's vertices) restore all six row weights. This exhausts the three incidence types.

Let a be the number of swapped A pairs and A₀ the fixed A sites, so |A₀|=14−2a. Write b_i for the number of F_j disjoint from F_i. The defect of either moving word i to all fixed words sums to k_i=a+|F_i∩A₀|−5−2b_i. Indeed its degree is a+|F_i∩A₀|−5 and its total deficit to another moving pair is two per disjoint F_j and zero otherwise. With D the number of disjoint pairs, the defects E₀ among fixed words sum to 5−4D−2Σk_i. Enumerating all A₀ modulo permutations of six row labels preserving the incidence structure yields 12, 2, 51 feasible colourings of the complete, missing-edge and triple types.

A fixed word consists of a subset Y of the sixteen fixed coordinates and a subset U of the eight moving pairs occupied on both positions. Necessarily |Y|+2|U|=13. Its deficit to one word of orbit i is s_i=5−|Y∩F_i|−|U|. Keep 0≤s_i≤k_i and set its required degree among fixed words to |Y∩A₀|+2|U∩A_m|−5−2Σs_i with A_m the moving A pairs. Each pair of fixed words overlaps in |Y∩Y′|+2|U∩U′|. The target column loads among the fixed words are c−2·#{i : j∈F_i} on fixed sites of weight c, and 4/5 on moving A/B sites. For distinct moving pairs j and j′, at least one of their four coordinate pairings already occurs in ≥3 moving words (the four pairings total 12), so at most two fixed words can use them both. For a fixed site and a moving pair the moving contributions are |{i:j∈F_i}|; for two fixed sites they are twice their common F-incidence.

eightbase.py generates the 65 labelled input representatives. eightsearch.cpp recursively visits the eligible fixed words, choosing a required incidence or unfilled deficit at each node. It identifies partial extensions under the six-row permutations preserving all chosen fixed masks, and under permutations of moving pairs of each colour and selected incidence profile. A feasible completion must contain at least one candidate satisfying the selected positive requirement. All 65 searches terminated below the node cap; together they visited 439,947 nodes. The deepest partial selection reached six fixed words out of fourteen. No completion exists.

Consequently m lies in {10,11,12,13,14}. Every nonidentity coordinate automorphism moves at least twenty positions, since the whole group is a 2-group and the involutive power of any such automorphism is supported on a subset of its support. The upper bound of 28 moved positions concerns involutions only.

## Replay

Using Python 3.10+ and a C++17 compiler in this directory:

    python3 eightbase.py > local-eight-input.txt
    cmp local-eight-input.txt c2-eight-input.txt
    c++ -std=c++17 -O3 eightsearch.cpp -o eightsearch
    ./eightsearch 3000000 < local-eight-input.txt > local-eight.log
    cmp local-eight.log c2-eight-final.log

The two final columns are the cap-hit flag and the solution flag. Both must be zero on all 65 lines.

