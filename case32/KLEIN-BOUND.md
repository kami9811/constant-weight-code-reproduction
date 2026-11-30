# A hypothetical code has at most a Klein four group of coordinate automorphisms

ELEMENTARY.md proves that the coordinate group is elementary abelian. Here a subgroup isomorphic to (Z/2)^3 is excluded. Consequently the coordinate automorphism group is trivial, cyclic of order two, or a Klein four group.

Use the elementary orbit/character bounds in ORBIT-BOUND.md with M=8. There are 425 pairs of coordinate-orbit partitions. Enumerate word profiles in nonincreasing orbit-size order. Within each size sort first by defect degree and then lexicographically by the vector of occupied counts, exactly as in cyclic32.templates. Interchange coordinate orbits freely if their sizes and weight classes agree. At any stage, if those orbits have identical counts on every previous word profile, require their counts to be nondecreasing on the next profile. This pruning is exhaustive: choose a lexicographically minimum sorted list of profiles over all allowed permutations of those coordinate orbits. An inversion on the next row could be exchanged without changing any previous row and would improve the sorted list. Two distinct word orbits cannot have identical profiles. Thus increasing profile indices are permissible. Over the 6,457 surviving word-orbit partitions the exact quotient search visits 646,084 nodes and records 120 profile tables, with no timeout.

For each profile table, label each coordinate orbit i by its stabilizer annihilator U_i in the three-dimensional binary dual, and word orbit j by W_j. Their cardinalities are respectively v_i and o_j. Enumerate every subspace of the appropriate size. Besides |U_i∩W_j| ≥ v_i/gcd(v_i,k_ji), one has a separate constraint for each pair of different word orbits. The total defect T between them, computed by the profile inner product, is a nonnegative integer constant on each diagonal action orbit of ordered row pairs. Each of those diagonal orbits has size o_j o_l / |W_j∩W_l|, hence

    |W_j∩W_l| ≥ o_j o_l / gcd(o_j o_l,T).

For every nonzero group element g, the fixed coordinate count is the sum of v_i over U_i contained in g-perp, and belongs to [4,12]. At most fourteen words are fixed. Finally the multiplicity of any nontrivial character in the word representation cannot exceed that in the coordinates by independence of the augmented rows; these multiplicities are obtained by counting containing subspaces. For each of the 120 tables no assignment meets all the necessary conditions. The stabilizer-label check has also been replayed allowing all labels without identifying GL(3,2)-equivalent choices.

    python elem_profiles.py 8 > elem8.in
    c++ -std=c++17 -O3 elementary_tables.cpp -o elementary_tables
    ./elementary_tables 300 elem8-all.hits < elem8.in > local-elem8.log
    cmp local-elem8.log elem8-all.log
    python elem8_labels.py > local-elem8-labels.log
    cmp local-elem8-labels.log elem8-labels.log
    python elem8_noorbit.py > local-elem8-relabels.log
    cmp local-elem8-relabels.log elem8-relabels.log

One or more order-two or order-four groups on these hypotheses are still logically possible. No assertion of existence is made.

A second quotient enumeration drops the word-profile ordering restriction entirely and retains the permissible reordering of indistinguishable coordinates at each step. All 425 layouts terminated, producing 1,578 ordered tables. The full label test with no GL identification excludes them all as well. Use elementary_unsorted.cpp in place of elementary_tables.cpp, write elem8-unsorted.hits, then run elem8_unsorted_labels.py.
