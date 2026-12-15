# YM-R428c D. Bounding the full short-period Wilson seed by labels

## Object and decision

Before arithmetic, register a proposed extension of YM-R129 and YM-R131 to
the excited second moment, retaining electric labels until after magnetic
integration. The target is the isotropic Wilson transfer at period two
with periodic spatial side L=4. Its ratio of traces is exactly the
2 x 4^3 versus 4 x 4^3 box comparison on the original aspect. Also use
the noncollapsed L=2 small control from C1. These are separate systems.
No physical-cutoff or weak-coupling inference.

D0 is a single full-tail bound, with no special treatment of the shortest
loops. D1 distinguishes a finite, symmetry-complete low space and its
complement. Compare an exact rational cost C=2 times an upper bound on
S2=sum_{i>0} (lambda_i/lambda0)^2 strictly with 1/80 and 1/45. At each
L and method find the largest passing grid point beta=m/1000,
0<=m<=750, and the adjacent failing point if any. Monotonicity of the
proposed upper bounds, not of the Wilson purity, permits binary search
and a statement for the full interval. Give directed decimals and retain
rational values. A failure of sufficiency is inconclusive.

Predictions. On L=4, D0 passes 1/45 at beta=.45. D1 passes 1/45 at
beta=.50, and 1/80 at .45, improving on the 1/45 and 1/80 sufficient
endpoints .395 and .370 of YM-R131. D1 fails to certify 1/45 at .65.
On L=2 expect D1 to certify 1/45 at .30. Test all these claims without
retuning. Also evaluate both bounds at .10,.20,.30,.370,.395,.40,.45,
.50,.55,.60,.65,.70,.75. The near-zero rank-one control must give zero.

## Analytic specification

Use E=3L^3 positive bonds, all directions distinct, including parallel
bonds at L=2. W=exp(beta sum_P ReTr U_P/2) is the spatial weight, mu its
normalization against product Haar. D is the gauge-projected, normalized
electric convolution. For A=sqrt(D) W sqrt(D)/int W the empty diagonal
is one. Remove the empty electric vector by the orthogonal projection Q.
Interlacing gives S2<=||QAQ||_HS^2. Keep all three electric flux bits.

Let x=h(beta), r=h(4 beta), u=r 4 beta/6, where
h(b)=b(48+b^2)/(192+12 b^2). This is the upper bound in YM-R131 for
a_1(b)=I_2(b)/I_1(b). Then a_k(b)=I_{k+1}(b)/I_1(b)<=h(b)^k, and
a_2(4 beta)<=u. On the grid 5x<1, 0<=r,u<=1.

For label list k (spin k_e/2), V_k(U) is the evaluation vector of a
Haar-orthonormal physical basis weighted by the square root of its
electric eigenvalue. Its diagonal squared norm is bounded pointwise by
the nonnegative term M_k of the nonbacktracking sum in YM-R131 (7),
with monomial x^{sum k_e}. This **termwise** extension requires the
unitary background wires inside each symmetrizer. It does not follow
by subtracting two upper bounds. Verify this derivation separately.

Let Z=sum_k M_k=det(I-xB)^(-2), B the nonbacktracking adjacency.
Let F=Z-1, H=x Z'. For flux-resolved masses F_f insert minus signs
on any subset of the three seams, compute the eight signed determinants,
then take the inverse three-bit Walsh transform of Z and subtract one
in sector zero. The ordinary Bass determinant with twist uses
(1-x^2)^(E-L^3) times the product of 1-a x +5x^2 over the twisted vertex
adjacency eigenvalues a. In direction i the eigenvalues are
2 cos((2 pi k+pi twist_i)/L). Conjugate radicals are paired for L=4.
At L=2 a twisted pair gives zero adjacency in that direction.

For two labels, take q edges from the symmetric difference of the two
supports, no two on one elementary spatial plaquette. Condition on all
remaining links. Each chosen edge occurs in exactly one of the two
feature vectors and has an independent one-link Wilson tilt of magnitude
<=4 beta. Averaging its irreducible matrix costs a factor <=r while
leaving a unitary matrix. This bounds the block HS square by
M_k M_l r^(2q). Different fluxes give zero exactly. The support refers
to all positive k_e, including even k_e.

For two automorphism-invariant families X,Y of nonempty labels write
F_X,H_X for the corresponding mass and degree sum. Let T be either
F_X F_Y or the tighter sum_f F_X,f F_Y,f. Select one uniform occupied
edge in each independent label. Either anchor being also occupied by
the other label or two distinct anchors being cofacial is a bad event.
The anchors have uniform marginals. At most 12 other edges share a
plaquette with one edge. With
  B0=min(T,(H_X F_Y+F_X H_Y+12 F_X F_Y)/E)
  J0=min(B0,H_X F_Y/E,H_Y F_X/E)
the block bound for all ordered pairs in X times Y is
  U(X,Y)=(T-B0) r^4+(B0-J0) r^2+J0.
Indeed coincident supports permit q=0, all other bad pairs q=1, good
pairs q=2. For mixed shortest and remaining families J0 can additionally
be capped by 4 x^g F_remaining, since only one shortest loop can have
any given support. The bounds increase with T,B0,J0 and r separately
on their ordered domain. D0 uses all nonempty labels as both families
and T=F^2, with no flux refinement.

For D1 the low family consists of all fundamental cycles of length
g=2 (L=2) or 4 (L=4). They have individual mass 4 x^g. They are the
12 distinct bigons for L=2, or the 192 elementary squares and 48 straight
winding cycles for L=4. Use their actual seam bits. Define high as
all other nonempty labels by coefficientwise deletion. Use the
flux-resolved T for U(low,high) and U(high,high). For low-low sum the
following tighter estimate over ordered pairs in the same sector.
Let m(C) be the largest number of edges of C with no common plaquette
pairwise and q(C,D) the analogous number for the symmetric difference.
For C=D use x^(2g) (1+3 u^m(C))^2 by chi_1^2=1+chi_2 with twice-spin
indices. For C!=D use x^(2g) times the lesser of
  16 r^(2q(C,D)) and (1+3 u^m(C))(1+3 u^m(D)).
The latter follows by scalar Cauchy-Schwarz. The D1 bound on S2 is
this low-low sum plus 2 U(low,high)+U(high,high). Record the split.
Here normalization uses the full vacuum lower bound 1, never a
truncated partition function.

## Controls

Compare the geometry, flux multiplicities, pair counts, rational bounds
and pass/fail transitions with an independent model-family arithmetic
implementation. Check D0 against the earlier baseline when ignoring
all conditioning, at L=4 beta=.395 and .396. Check D1 low counts at
L=2 against C1 and at L=4 against closed nonbacktracking walks
through length four. The sum of all F_f must equal F; all masses
including remainders must be nonnegative. Verify exact scalar trace
inequalities and probabilities at each fixture. A removed parallel
bond or wrong seam, a missing multiplicity and an altered cost must
be rejected. Hold the conclusion if the reductions disagree, and
separate source review from arithmetic agreement. No inference of
physical scaling or proof of a continuum gap.
