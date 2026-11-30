# Coordinate automorphisms of a hypothetical 26-word code

The coordinate automorphism group is elementary abelian of order at most 32. Its nonidentity elements each move 20, 22, 24, 26 or 28 positions. The argument for the upper order 32 uses only these support sizes once elementary abelianness is known.

## Elimination of order four

ORDER3.md and BALANCED.md exclude elements of odd prime order. If a coordinate permutation of order four preserves the code, its square is an involution. Only its four-cycles move under its square, so their total length is 20, 24 or 28 by INVOLUTIONS.md. Its cycle lengths are 1, 2 and 4 separately on the 14 and 18 positions of each class. There are 60 class-labelled coordinate orbit types.

Use signs +1 on zero bits and −1 on one bits. Let v index a coordinate orbit of size v (with repeated sizes distinguished by occurrence). An orbit of o words has the same degree d in the defect graph at each word. Its representative has k_v ones on a particular coordinate orbit. Its bits must repeat after o shifts, so v/gcd(o,v) divides k_v. Their total is 13, and the A-coordinate sum is 5+d. The mean over the o sign rows on this orbit has the constant value (v−2k_v)/v at each of those coordinates. If b is the total deficit of a single word against the remaining members of its own orbit, then

    o Σ_v (v−2k_v)²/v = 32−4b.

In particular 0≤b≤d, ob is even, od≤10 and o(d−b)≤5. For two different row orbits of sizes o and p and profiles k and l, write W=Σ_v (v−2k_v)(v−2l_v)/v. The deficits from one row of the first orbit to the whole second orbit must sum to −pW/4, and conversely to −oW/4. Both are nonnegative integers. Since every row has sign sum six, no two orbits can have identical averaged rows: their mutual averaged inner product would be positive.

The 27 augmented rows are independent by the integer determinant check. The fixed rows of the permutation representation on the 26 words, together with the all-ones row, cannot exceed the dimension of the fixed-coordinate representation. For a primitive character of order s>1, each orbit of size divisible by s contributes once; its multiplicity on the word side cannot exceed the coordinate multiplicity. These tests only discard impossible orbit partitions.

For each of the 60 types powersearch.cpp enumerates the remaining row orbits. It consumes the prescribed column loads, the sum of degrees ten, and every orbit's individual remaining deficit. It visits 20,753,552 nodes across the 60 coordinate types. There are 6,684 feasible tables when coordinate orbits of equal size and colour have distinct labels. Permutations of those orbits reduce them to 23 representatives on six types (with 2, 4, 3, 4, 8, 2 representatives in increasing type index).

For a representative, enumerate binary words with the given counts, exact orbit length, and self-shift intersections at most five. Choose one orbit for each profile so that every cross intersection is at most five. phaselift.cpp implements this directly on 32-bit words. Its first selected word may be rotated independently within each coordinate orbit to give the minimal local mask. Later orbit representatives are canonical only under the common cyclic shift. lift32.py implements a separate meet-in-the-middle phase enumeration with stabilizer rotations. Both exclude every representative. The implementation counts concern the quotient search and final phase choices separately.

No element of order four exists. A finite 2-group without elements of order four has exponent at most two; then every pair of elements commutes because (gh)⁻¹=hg=gh. This proves elementary abelianness. The direct test of all twelve order-eight coordinate types in order8.log is redundant for this conclusion.

## An order bound

Let G have order M=2^k and act faithfully on the coordinates in q orbits. For one orbit of size 2^t, G acts by translations of the elementary abelian quotient of dimension t. Replace that orbit by all 2^t−1 nonzero functionals on the quotient. Evaluating these functionals on g∈G gives a binary linear code of dimension k, length n=32−q, with no identically zero coordinate. Each moved orbit contributes weight 2^{t−1}; fixed orbits contribute zero. Its nonzero weights w are therefore 10 through 14.

If m_j are the multiplicities of the distinct nonzero linear functionals in this code, uniform averaging gives E(w)=n/2 and E(w²)=(n²+Σ m_j²)/4. The contribution of (w−10)(w−14) is nonpositive on nonzero group elements and 140 at zero. Since Σm_j²≥n, this implies

    M (n²−47n+560) ≤ 560.

The minimum of the integer quadratic is eight, so M≤64. For M=64 the only possible lengths are 23 and 24, and Σm_j²=n (any multiplicity ≥2 increases it by at least two). The sum of (w−10)(14−w) over nonzero group elements is then exactly 12. Each odd-weight word contributes three. There can be at most four, whereas a nonzero parity functional would give exactly 32. All weights are even, and precisely three words have weight twelve. On the six-dimensional group the quadratic polynomial Q(g)=Σ_{i<j} c_i(g)c_j(g) mod 2 equals w(g)/2 mod 2 and vanishes at exactly four inputs (zero and the three words of weight twelve). But the nonzero multilinear polynomial 1+Q of degree at most two has support at least 2^{6−2}=16. This elementary bound follows by induction: if the polynomial depends on its last variable, its difference across the two slices is nonzero of degree at most one lower, and at least one slice is nonzero at each point where their difference is one. If it is independent, the support doubles. Thus M≤32.

## Verification

    python3 powerinputs.py 4 > local-power4.in
    c++ -std=c++17 -O3 powersearch.cpp -o powersearch
    ./powersearch 90 power4.hits < local-power4.in > local-power4.log
    cmp local-power4.log power4-check.log
    python3 powerlifts.py 4
    python3 makephase.py > local-phase4.in
    c++ -std=c++17 -O3 phaselift.cpp -o phaselift
    ./phaselift < local-phase4.in > local-phase4.log
    cmp local-phase4.log phase4-exact.log
    python3 liftpowers.py 4 180

On a slower machine increase the time budget and check that the last column of power4-check.log is zero in all 60 cases. The order-eight preprocessing and the independent first-stage profile count generator are also included. All results here are conditional on existence of a code of size 26.

