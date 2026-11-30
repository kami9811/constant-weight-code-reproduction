# No coordinate automorphism of order three

Assume a balanced 26-word code exists. Its row and column weights, row Gram and defect multigraph are as in BALANCED.md. Consider a permutation of order three. Let r be its number of moving row triples and m its number of moving coordinate triples. A moving row triple has distance at least 16 on every pair. A moving coordinate triple contributes at most six to the three distances, so m≥8. The two coordinate classes imply m≤floor(14/3)+floor(18/3)=10. Denote the numbers of moving triples in those classes by a and b, so a+b=m.

The 27 real rows of the augmented incidence matrix [1;X] are independent for every five-edge shape. This can be checked by a 27 by 27 integer determinant for each of 66 shapes. Consequently the image of its fixed subspace under transposition fits into the invariant coordinate subspace, and likewise the nontrivial real component fits into the moving coordinate component. Their dimensions give 27−2r≤32−2m and 2r≤2m. Also r≤8.

The action on the incident vertices is a defect-graph automorphism with cube the identity, considered up to conjugacy. On isolated vertices only the number of triples matters. These choices, together with r,a,b, give 495 cases. The case list includes weighted stars and shapes already excluded by other arguments. No LP or Hasse invariant enters the following enumeration.

For every fixed word i record two binary vectors F_i,U_i, specifying which fixed coordinates and which entire coordinate triples it uses. Write f=26−3r and n=32−3m for the numbers fixed. Its row weight, A-class row weight, and pair intersection with fixed word j impose

    |F_i|+3|U_i|=13,
    |F_i restricted to A|+3|U_i restricted to A|=5+d_i,
    |F_i∩F_j|+3|U_i∩U_j|=5−D_ij.

A fixed coordinate of class A or B has its number of occupied fixed words congruent to 10 or 11 modulo three, respectively. Enumerate the fixed words up to permutations within the four coordinate classes (fixed or moving, A or B). Exactly 160 fixed-word configurations survive over the 495 cases.

For a moving row orbit O the fixed-coordinate pattern F_O is binary. On moving coordinate triple j write k_Oj∈{0,1,2,3} for the number of positions used by one word of O. Its total and A-restricted weights are known. Its intersection with fixed word i is |F_O∩F_i|+Σ_{j∈U_i}k_Oj. If δ is the deficit of two words in O, exactly 8+δ of its k_Oj are equal to 1 or 2, since only these mixed triples distinguish two words and each contributes distance two. Different moving row orbits O,P must satisfy

    3|F_O∩F_P|+Σ_j k_Oj k_Pj = Σ_{u∈P}|X_w∩X_u|,   w∈O.

Further sum the F_O down each fixed coordinate and the k_Oj down each moving coordinate orbit to recover its prescribed column weight, accounting also for fixed rows. No selection of moving row profiles satisfies these equalities for any of the 160 configurations. Thus even the required matrix of orbit counts does not exist.

The implementation c3all.cpp and the separately written c3verify.py give identical fixed-word counts in each case and both exclude all quotients. The C++ program first enumerates the fixed coordinates, then the moving coordinates of fixed words. The Python replay constructs complete fixed words by distributing their weights among classes of coordinates with the same earlier incidence pattern, then checks moving-word profiles by forward propagation. As a result any such 26-word code has a coordinate automorphism group of order a power of two (possibly one).

