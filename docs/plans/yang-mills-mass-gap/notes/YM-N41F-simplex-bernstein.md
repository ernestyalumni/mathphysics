# Higher-cap signed chart verification using product simplex Bernstein bases

**Paper design only.** This addresses the memory needed to verify
higher-cap invariant coefficients from the proposed direct
open-ancestor extraction. It follows the independently replayed
cap-one tensor-product cover d2f68497f. It is not a new sign
calculation, a substitution for the higher-spin tail, or a
continuum result.

## 1. Dimension and degree structure

A raw moment at rim cap K is of degree at most 2K separately
in each ancestor quaternion; M is of degree at most K.
Accordingly each of the signed expressions in D0d has separate
degree at most 2K. Under one common proper conjugation, the
degree-at-most-2K quaternion polynomial functions contain
each ordinary SO(3) color spin R=0,...,2K with multiplicity
2K+1-R. Indeed the spin n/2 matrix-coefficient representation
under conjugation contains each color R=0,...,n once, and
n ranges from 0 to 2K. A triple contains one singlet exactly
when the three color spins satisfy the triangle conditions.
The invariant dimension is therefore

    D_K = sum_(R,S,T=0..2K,triangle) (2K+1-R)(2K+1-S)(2K+1-T).

For K=1,2,3,4,5 this gives 99,1359,8470,34497,107745.
The proposed direct open-ancestor extraction computes these
invariant coefficients without that many physical row solves.

Use the same stereographic orbit charts of D0d. Their three
parameter groups have dimensions 1,2,3, for the first,
second and third quaternion respectively. Clearing each
positive denominator to power 2K bounds the total polynomial
degree in *each group* by m=4K. It does not require degree
4K independently in every coordinate of that group.

## 2. Product of simplices instead of six independent boxes

After affine rescaling of a rectangular chart root, partition
the normalized d-cube in each parameter group into its d!
coordinate-order simplices, one for each permutation.
These are closed simplices with disjoint interiors whose
union is the cube. The 1,2,3 dimensional group decomposition
thus gives 12 product simplex roots in each chart.

For a standard d-simplex write the barycentric coordinates
lambda_0=1-sum_i x_i and lambda_i=x_i, i=1,...,d.
Its degree-m Bernstein basis is

    B_k(lambda) = m!/(k_0!...k_d!) * product_i lambda_i^k_i,
    k_i>=0, sum_i k_i=m.

All basis functions are nonnegative and sum to one on
the simplex. For a monomial x^mu of total degree at most m,
its coefficient at index k is the falling-factorial ratio

    b_k = prod_(i=1..d) (k_i)_(mu_i) / (m)_(|mu|).          (1)

Here (n)_j=n(n-1)...(n-j+1), with zero when j>n. To prove
(1), let K count outcomes of m independent categorical draws
with probabilities lambda. The multinomial factorial
moment E prod_i (K_i)_(mu_i) is exactly
(m)_(|mu|) prod_i lambda_i^mu_i, by counting ordered distinct
draw indices. Dividing yields the Bernstein expansion.

Use the product of the three group bases after exact affine
maps from the ordered cube simplices. Its number of coefficients
per polynomial per product cell is

    (m+1) binom(m+2,2) binom(m+3,3).

For cap one this is 2625 (formerly 15625);
for cap two 66825 (formerly 531441);
for cap three 538265 (formerly 4826809).
The memory reduction per root is about six to nine times,
at the expense of up to twelve initial simplex roots per
chart. Total work need not improve automatically. Formula
(1) has denominators dividing m!, so one common positive
integer scale per group, plus the original rational polynomial
scale, suffices for exact arithmetic.

## 3. Exact subdivision and independent replay

An edge midpoint split in one simplex group gives two
simplices with disjoint interiors whose union is the parent:
replace v_i by (v_i+v_j)/2 in one and v_j by the same
midpoint in the other. In barycentric coordinates the side
choice is lambda_i>=lambda_j or its reverse. For fixed other
barycentric indices and n=k_i+k_j, the coefficient sequence
along this edge is an ordinary degree-n Bernstein line.
Its children can be formed by the corresponding univariate
midpoint de Casteljau transform. Keep a common positive
scale 2^m for all such lines, since n<=m and the remaining
factor 2^(m-n) is integral. Leave the other two groups
untouched.

For independent replay, reconstruct each product of
simplices from the recorded sequence of group/edge
midpoint splits. Form the exact affine replacement on
the original signed power polynomial, and use (1) directly,
rather than replaying the primary recursive transform.
Every accepted leaf must have all Bernstein coefficients
nonnegative. A FAIL requires an actual rational point of
one product simplex whose exact companion upper signed
polynomial is negative. Degenerate boundary points belong
to at least one simplex and are not discarded.

The full finite certificate requires every initial chart
and every initial product simplex root and all subsequent
children. For two competing moment allocations the
certificates and counterexamples remain independent.
Register resource/partition limits and retain unresolved
leaves before any higher-cap sign acquisition. The error
allowance from the post-radial C0r proof must be incorporated
in the signed polynomial before this verification.
