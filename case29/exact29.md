# Exact endpoint of the constant-weight code A(29,14,11)

This research note records an unrestricted computer-assisted upper bound and an existing lower construction. A(n,d,w) denotes the largest binary code of length n, weight w, and minimum distance at least d. No group is imposed on the hypothetical code in the upper-bound calculation. Brouwer's table, retrieved 30 November 2026 JST, lists 28–29. The searches to date located related enumerations rather than an earlier proof of this particular entry.

## Mathematical reduction

Suppose the code contains 29 words. Through any chosen coordinate there are at most 11 words. Indeed, shortening 12 such words gives 12 weight-10 words on 28 coordinates, each pair meeting in at most three places. Their 120 incidences force at least 20·C(4,2)+8·C(5,2)=200 common pairs, while 3·C(12,2)=198. Thus the 29×29 incidence matrix X has every row and column sum equal to 11.

The matrix E=7I+4J−XXᵀ is symmetric, has zero diagonal, nonnegative integral off-diagonal entries, and row sums two. It is a disjoint union of cycles, counting an edge of multiplicity two as a cycle of length two. The 847 unordered partitions of 29 into parts of size at least two therefore cover every possible Gram G=7I+4J−E. The eigenvalues of 7I−E are at least 5, so every G is positive definite.

If G=XXᵀ, det G is a square and G is rationally congruent to the identity. In particular its local Hasse invariant at 3 is +1. To compute this, let m_0=1 and let m_i be its leading principal minor of order i. Its diagonal pivots are a_i=m_i/m_(i−1). The Hasse invariant is the product of the Hilbert symbols (m_(i−1),a_i)_3. For 3-adic units u,v, (3^e u,3^f v)_3=(-1)^(ef) (u|3)^f (v|3)^e. Fraction-free elimination gives the minors exactly. The square test leaves 424 partitions, and the additional prime-3 test leaves 304.

Since X is square and invertible, every actual column x satisfies xᵀG⁻¹x=1. Moreover every pair of distinct rows has at least two common columns because G_ij=4−E_ij≥2. For every one of the 304 remaining partitions, the supplied certificate specifies a pair (i,j) of rows for which no weight-11 column x has both bits equal to 1 and xᵀG⁻¹x=1. This is a contradiction for each partition.

The compact independent checker works over p=1,000,000,007. It inverts the full matrix G by modular Gaussian elimination, verifies its inverse by multiplication, fixes the two designated entries, and exhausts all C(27,9)=4,686,825 choices of the other entries by partitioning them into three blocks of nine. The verifier finds zero solutions even to the weaker congruence xᵀG⁻¹x=1 (mod p) in every case. The three blocks are simply an evaluation scheme; there is no incidence assumption about them.

The archived [lower-bound construction](https://aeb.win.tue.nl/codes/cwc/d14/i29.11) has four base words under a common permutation with cycle lengths 1,7,7,7,7. The 28 distinct words have weight 11. Exactly 357 pairs have distance 14 and 21 have distance 16. These 378 pairs exhaust all pairs.

Thus A(29,14,11)=28.

## Execution

From this directory run `python3 verify29.py` using a Python version with int.bit_count() and a C++17 compiler named c++. The checker compares the exact partition universe with all certificate keys and checks the lower witness. No Python packages or network calls are required.

The original discovery path was independent of the finite-field checker: rational quadratic-form invariants at several primes left 40 partitions. Writing D=7I−E gives the exact recurrence on each cycle and xᵀ(5D⁻¹)x=9. Full enumeration of C(29,11)=34,597,290 columns for each type found an uncovered row in 39 types. For the remaining (2,2,5,10,10) type, among 36,250 norm-admissible columns, every one contains at most one of the four vertices in the 2-cycles. The total denominator of scaled cycle inverses across all partitions is bounded by 793,294,393,320; all scaled entries are nonnegative with row sum equal to the common denominator, bounding integer partial sums by 29 times this value.

## Prior checks

[Brouwer's table](https://aeb.win.tue.nl/codes/Andw.html#d14) lists the interval and witness. [Kaski and Östergård (2007)](https://ajc.maths.uq.edu.au/pdf/38/ajc_v38_p273.pdf) excluded symmetric configurations on 33 points of line size six and symmetric 2-configurations on 23 points of line size seven. [Francetić, Herke and Horsley (2015)](https://doi.org/10.1016/j.laa.2015.09.006) developed related local quadratic-form conditions for pair *coverings*. Deficiency-two ordinary configurations (pair multiplicity one) also have recent preprints; the pair multiplicity in the present code reduction is four. Exact priority remains subject to broader literature/registry review.
