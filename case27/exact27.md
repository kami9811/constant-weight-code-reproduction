# Exact endpoint check for A(27,14,12)

This is a research record, including mathematical steps that the arithmetic checker relies on. Run `python3 exact27_closure.py` from this directory. The three exact files require only the Python standard library. The archived orbit file [Brouwer's i27.12](https://aeb.win.tue.nl/codes/cwc/d14/i27.12) expands into 19 constant-weight-12 rows, all 171 mutual distances equal to 14. [Brouwer's table](https://aeb.win.tue.nl/codes/Andw.html#d14) lists the interval 19–20. The original table page in this directory was retrieved on 30 November 2026 JST.

## Reduction

Twenty rows suffice to test existence, since any larger code contains a subcode of size 20. Let X be the 20 by 27 incidence matrix of these rows. Put D_ii=0 and D_ij=5−(XX^T)_ij for distinct i,j; entries are nonnegative. Define E=Σ_{i<j} D_ij, d_i=Σ_j D_ij and z_t=9−c_t for column counts c_t. Then

- XX^T=7I+5J−D. The 240 incidences give Σz=3. The equality Σ_t binom(c_t,2)=5 binom(20,2)−E gives Σz²=7−2E. In particular E≤2 since z is integral and has sum 3.
- For every row i, summing its overlaps with the other rows gives Σ_{t∈i}z_t=1+d_i.
- The possibilities for z, suppressing zeros, are (2,1,1,−1) and (1⁵,−1²) if E=0, (2,1) and (1⁴,−1) if E=1, and (1³) if E=2.
- In a family of T rows of weight k on n coordinates the sum of all pair intersections is at least (n−b)binom(a,2)+b binom(a+1,2), where Tk=an+b, 0≤b<n. This follows by moving a unit from any column to one with count at least two less.

The E=0 argument is in [equidistant27_notes.md](equidistant27_notes.md). In E=1, (2,1) would put all 18 regular rows through the z=1 coordinate of weight 8 and is impossible. For E=2 the support graph D is a double edge, two adjacent single edges, or two independent single edges.

## Prefix enumeration and column leverages

Fix the nonzero z coordinates as a prefix. First assign its bits on the endpoints of the weighted graph D, using Σz_t X_it=1+d_i. For each regular row, the E=1 prefix is either a single positive bit or two positive bits together with the negative bit. In the E=2 case it has precisely one bit. The multiplicity of a single-positive type is at most 4 in E=1 and at most 6 in E=2. The multiplicity of a triple-bit type in E=1 is at most 3. These follow from the balanced-column intersection bound on the n=22,24,22 remaining coordinates, respectively, with parameters (T,k,maximum pair overlap)=(5,11,4),(7,11,4),(4,9,2).

Enumerate multiplicities for the six possible triple types with sum equal to the remaining negative column count. The single-positive multiplicities are then determined by the remaining positive column counts. Quotient by all permutations of equal-z coordinates and all automorphisms of the weighted graph D. The exact checker obtains 839 prefix classes with E=1 and six with E=2. This enumeration permits arbitrary configurations off the prefix.

Write Y for the prefix and G=7I+5J−D−YY^T. Any completion consists of 27−m column vectors w of weight 9 (m is the length of the prefix) with G=Σ w w^T. Test G≥0. The regular rows of any given prefix type are symmetric and G acts as 7I on their within-type contrast space. Each exceptional row is kept in a singleton class. If C is their class-indicator matrix, it suffices to check M=C^T G C for positive semidefiniteness, and rank G=rank M+20−number of classes.

A candidate column must belong to the image of G and must have leverage w^T G^+ w≤1. Moreover the sum of the column leverages is exactly rank G. For a column putting k_i entries in class i of size m_i, set k=(k_i). It belongs to the image of G exactly when k belongs to that of M. Its leverage is

    k^T M^+ k + Σ_i k_i(m_i−k_i)/(7 m_i).

Indeed the within-class mean of w is C diag(m_i)^{-1}k. Solving G C b for that mean is equivalent to M b=k; then the mean part contributes k^T b. The remaining, contrast part contributes its squared norm divided by 7. The checker uses only small rational matrices and enumerates all integer k with Σk_i=9, 0≤k_i≤m_i.

Only four prefix cases survive positive semidefiniteness. For one simple defect, the two residual matrices have ranks 18 and 20 over 22 columns. All candidate leverages in the first are 23/28, greater than 18/22. In the second their maximum is 31/35, less than 20/22. For two adjacent simple defects, the rank is 19 and the minimum leverage is 19/24, so all 24 columns must take that minimum. The two degree-one exceptional rows get zero entries in every such column, whereas they each require ten. The only remaining prefix has a double edge: both endpoints contain all three prefix positions and the other rows form three six-row classes, each on one of the prefix positions.

## Final double-edge case

Denote the two anomalous rows on the 24 free coordinates by P,Q. They each have weight 9. Their entire overlap of size 3 occurs on the prefix, so they are disjoint off it. A regular row has free weight 11. Two regular free rows intersect in 4 if they are in the same six-row class and in 5 otherwise. Each regular free row meets P and Q in four coordinates.

In a fixed six-row regular class the total pair overlap is 60 (4 times 15). Distributing 66 ones over 24 columns has minimum 60, attained only by six columns of weight 2 and eighteen of weight 3. Call the six light columns for class i the set L_i. Every free column has total weight 9 across all 20 rows. No free column belongs to more than one L_i, since P,Q are disjoint. A column belongs to an L_i precisely when it belongs to P or Q, and the remaining six R columns belong to neither. Additionally, each L_i meets each of P,Q in three columns. For example, summing the overlap of P with the six rows of group i gives 24 = 3·9−|L_i∩P|.

Let A denote the 18 regular ±1 free rows and let p=1−2P, q=1−2Q be the signed exceptional free rows. Let S be the 20 by 24 matrix stacking A,p,q. The given intersection counts show the three 6 by 6 diagonal Gram blocks of A are 28I−4J and the off-blocks are zero. Both p,q are orthogonal to A and their Gram block has diagonal 24 and off-diagonal −12. Consequently S has rank 20. The scaled complement K=63(I−S^T(SS^T)^{-1}S) is a Gram matrix of 24 vectors r_j in four dimensions. Their frame operator is 63I. The group-block inverse is (I+J)/28. The pair-block inverse has diagonal 1/18 and off-diagonal 1/36.

These two inverses yield the following squared norms and inner products; they follow as well by expanding S_j^T(SS^T)^{-1}S_k for each coordinate pair. Regular column weight is 8 on L=∪L_i and 9 on R. Group sign column sums are 2 for the light group on L, zero elsewhere.

- For j in R the squared norm is 12. For distinct R columns the inner product equals 30−9b where b is their overlap on the 18 regular rows. Thus only −6,3,12 can occur. Also Σ_{j∈R}r_j=0 because p+q=2·1_R.
- For j in L the squared norm is 10. Across L and R the inner product equals 36−9b and is one of −9,0,9.
- For distinct L columns start with 28−9b when their (p,q) signs agree, or 35−9b when they disagree, and subtract 9 if they lie in the same L_i. In particular after multiplying their r_j by p_j, all L-L inner products are 1 modulo 9, including the squared norms. Hence two distinct signed L vectors have inner product −8 or 1.

It suffices to classify six R vectors. Equal ones coalesce into classes of multiplicities m_a. On distinct classes put d_ab=(3−inner product)/9∈{0,1}. The zero sum gives Σ_{b≠a} m_b d_ab=2+m_a, hence m_a≤2. The exact checker exhausts these graphs (at most 15 simple edges) and keeps PSD Gram matrices of rank at most 4. Up to permutations of equal multiplicities only three survive:

| multiplicities | rank | squared norms of possible L projections onto span R |
| --- | --- | --- |
| 1,1,1,1,1,1 | 4 | none equal to 10 |
| 2,1,1,1,1 | 3 | 0 and 9 |
| 2,2,2 | 2 | 0 and 9 |

The final column follows by trying all vectors v of correlations −9,0,9 against distinct R vectors, requiring v in the image of their Gram H and 0≤v^T H^+v≤10, with equality required if their span is four dimensional.

In rank 3 let k count L vectors with zero projection. The 18 L vectors contribute perpendicular energy 10k+(18−k)=63, hence k=5. One zero-projection vector and one other vector then have inner product of absolute value √10 via the one-dimensional perpendicular space. This contradicts integrality.

In rank 2 the same energy equals 126, giving k=12. These 12 vectors lie entirely in the perpendicular plane. Sign them by p_j as above. Each has norm squared 10, with distinct-vector products −8 or 1. Three distinct such vectors cannot lie in a plane: the 3 by 3 Gram determinant is 1000+2abc−10(a²+b²+c²), nonzero for all a,b,c in {−8,1}. No vector can occur seven times because its copies alone would give frame eigenvalue 70>63. Thus exactly two vectors occur six times apiece. Their frame has maximum eigenvalue 6(10+|a|)≥66>63, a contradiction. This closes the unrestricted size-20 case.
