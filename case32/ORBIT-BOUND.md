# A sharper automorphism bound via character multiplicities

The elementary abelian coordinate automorphism group of a hypothetical 26-word code has order at most eight. It suffices to rule out a subgroup of order 16. The independent check for a subgroup of order 32 is included as an additional check of the method.

Let G be such a subgroup, of order M. To each coordinate orbit of size v associate the subspace U of the character group G* annihilating its stabilizer. Then |U|=v. For a nontrivial character λ let m(λ) be the number of these subspaces containing λ. As in ELEMENTARY.md, the nonzero weights of the linear code having these characters with multiplicity are 10 through 14. Put n=Σ(v−1) and C=Σ_λ binom(m(λ),2), summing only nontrivial characters. Applying the first two weight moments to (w−10)(w−14) yields

    M (n²−47n+560+2C) ≤ 560.

A nonidentity element fixes at most twelve coordinates. It also fixes at most fourteen words. Indeed, it moves at least twenty coordinates, so it interchanges some pair of B coordinates. Among the eleven words containing the first, at least six do not contain the second, as their column intersection is at most five. Those six belong to distinct interchanged word pairs. If the product of the sizes in a subcollection of orbits is less than M, the intersection of their stabilizers is nontrivial. The sizes in the subcollection therefore sum to at most twelve on coordinates, or fourteen on words. The number of word orbits plus one cannot exceed the number of coordinate orbits, by injectivity of the augmented row representation in ORDER3.md.

For a word orbit of size o let W be its stabilizer annihilator. If a representative occupies k positions in a coordinate orbit of size v, its word stabilizer acts on that coordinate orbit with suborbits of size v/|U∩W|. Thus h=v/gcd(v,k) ≤ |U∩W|. For a pair of distinct coordinate orbits i,j this implies

    |U_i∩U_j| ≥ max(1, v_i v_j/M, h_i h_j/o).

Since C counts all nontrivial pairwise character overlaps, summing these lower bounds minus one gives a necessary upper-budget test. Independently, at least Σ(h_i−1) character incidences occur within the o−1 nontrivial characters in W. Distributing them as evenly as possible gives another lower bound for C, by integer convexity. Both tests apply separately to every prospective word profile. They are necessary even when none of the orbit label permutations extend to automorphisms of the whole code.

Within the remaining profiles, count the o·k/v occupied words from this word orbit at every position in a coordinate orbit. Match column loads 10 and 11, total defect degree 10, and all between-orbit inner products. Precisely, let W_ij=Σ(v−2k_i)(v−2k_j)/v for two word profiles. The deficit per member of orbit i towards orbit j is −o_j W_ij/4. The self average satisfies o_i W_ii=32−4b_i, where b_i is the defect against other words in its own orbit. Retain nonnegative integers with degree conservation. Two distinct word orbits cannot have identical profiles: W_ii>0 because the sign row sum is six, while W_ij≤0. Thus listing distinct profiles within each orbit size is exhaustive.

The two colour classes have sizes 14 and 18. For M=32 the calculation retained 91 coordinate-orbit layouts; for M=16 it retained 235. The complete integer quotient search returns no solution in either case. This makes no assertion that an order-eight action is realized. See elem32.log and elem16.log; columns are layout ID, number of surviving profiles, number of word-orbit partitions, nodes, feasible quotients, and timeout flag. The last two entries are zero on each line.

    python elem_profiles.py 32 > elem32.in
    python elem_profiles.py 16 > elem16.in
    c++ -std=c++17 -O3 elementary_search.cpp -o elementary_search
    ./elementary_search 300 local-32.hits < elem32.in > local-32.log
    ./elementary_search 300 local-16.hits < elem16.in > local-16.log
    cmp local-32.log elem32.log
    cmp local-16.log elem16.log
    python verify_elementary.py 32
    python verify_elementary.py 16

The last two commands are a separate standard-library implementation that enumerates word profiles and near-orthogonal orbit collections directly and uses no stored input file.
