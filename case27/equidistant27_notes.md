# Defect constraints for a putative (27,20,14,12) code

Let B be its binary incidence matrix; the code has 20 rows. For i≠j put D_ij=5−(BB^T)_ij and D_ii=0. Write E for the sum of D above the diagonal, d_i for the i-th row sum, c_j for column weights and z_j=9−c_j. Elementary double counting gives

* Σ z=3, Σ z²=7−2E, so E≤2.
* For every row, Σ_{b_ij=1} z_j=1+d_i. This follows from Σ_{j∈i}(c_j−1)=95−d_i.

## No equidistant 20-word code

For E=0, z is either (2,1,1,−1) or (1,1,1,1,1,−1,−1), up to zeros and permutations. In the first case all 7 rows in the z=2 coordinate share both it and the −1 coordinate, and have zeros in the two z=1 coordinates. Removing these four coordinates would yield seven length-23 weight-10 blocks with pair intersections 3. Even five cannot exist: their total pair overlap 30 is less than the minimum 31 forced by distributing 50 ones over 23 columns.

For the second case let Q be the 20 by 28 sign matrix with first column +1, followed by 1−2B. Row orthogonality gives QQ^T=28I. Thus (28I−Q^TQ)/4 is PSD and has operator norm 7. Take its 8-column principal submatrix on the first and seven exceptional coordinates and conjugate by signs s=(−1,z_1,...,z_7). Call the result L. All selected columns of Q have even negative weights (0, 8 or 10), so L is an integer Gram matrix. Its diagonal is 2. Since the signed sum of the eight selected Q columns is zero by the row identity above, L1=7·1. The first row has five off-diagonal entries 1 toward the z=+1 coordinates, and two entries 0 toward the z=−1 coordinates.

Represent L by eight vectors of squared length 2. Opposite vectors are impossible since each has inner product 7 with their sum. A repeated vector has multiplicity ≤3 by the operator bound 7. Distinct vectors have inner products in {−1,0,1}. All repetitions lie within either the five positive or the two negative positions, and the first vector is unique. Partition these two groups into their distinct-vector multiplicities; let all multiplicities be m_a and include the singleton first vector. For distinct representatives a,b set t_ab=1−L_ab∈{0,1,2}. The constant row sum is equivalent to Σ_{b≠a}m_b t_ab=m_a+1. The first vector has t=0 to positive representatives and 1 to negative representatives. Enumerating these tiny symmetric weighted graphs with the multiplicity equations yields 266 labeled candidates over decreasing partitions. Every candidate has a negative principal minor, distributed as order 4 determinant −3 (88), order 5 determinant −4 (175) and order 5 determinant −16 (3). This excludes E=0. The file verify_equidistant27.py uses exact fraction-free determinants and verifies the counts; exceptional_gram.py supplies the integer enumeration.

## Further immediate restrictions

For E=1 the possible z patterns are (2,1) and (1,1,1,1,−1). The first would require all 18 ordinary rows to contain the z=1 coordinate, whose weight is only 8. For E=2 the only pattern is (1,1,1). In that case ordinary rows contain precisely one of the three exceptional coordinates, and each type contains at most six rows: seven 11-sets on 24 points with pair overlaps ≤4 violate balanced pair counting (minimum 87 versus maximum 84).

The Brouwer source table displayed [19,20] for the unrestricted A(27,14,12) on 29 November 2026. These exclusions restrict the upper endpoint but leave genuine near-equidistant cases.
