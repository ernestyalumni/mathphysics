# GL(n) proof methods and Wilson thermal trace certificates

## Result

A certified compression deficit gives a sharp finite upper bound
for the full excited Wilson trace with all multiplicities. A
positive exterior polynomial gives a complementary directed
test at a longer period. Two strictly positive reversible
transfers can have identical short traces and opposite late
purity decisions. An all-sector hand bound for the existing
R418 interacting one-site control illustrates the deficit test.
The arithmetic work yields no physical Wilson transfer estimate.

## Labels

Source-claims for the arithmetic statements and the verification
record. Conjectured under the program's paper-proof convention
for the Wilson inequalities and hand application. The
inequalities and negative controls passed the same-family
gauntlet. Independent cross-family review of this application
is pending.

## Source and scope

Reviewed constantterm/gln at 9924a353b. Relative to source commit
2e2c0bfdd88e it adds only the README. Challenge.lean is the statement
side and has intentional placeholders. comparator.json designates
Results.All as the solution. Results/Main.lean:174–176 and 190–196
supply candidate Lean terms for the two reciprocity directions.
The actual comparison in Results/Clauses/NumberFields/ReciprocityModels/
AdicStatement.lean:18–35 uses cofinite Frobenius eigenvalue matching,
geometric semisimple adic representations and algebraic isobaric
families. Results/Main.lean:132–141 also contains Mathlib's root
RiemannHypothesis as an unconditional conjunct.

The local Challenge.lean and comparator.json hashes match Andrew
Sutherland's [independent record](https://math.mit.edu/~drew/gln/).
Its December 29, 2026 15:31 UTC snapshot reports five of eight checks
passed, including con-leche comparison and nanoda kernel recheck.
The Lean comparator was still running, and two con-ron checks gave no
verdict at their size limit. The formal comparison is to the author's
challenge statements. Interpreting the arithmetic interfaces requires
mathematical review of their definitions. No local kernel replay was
performed.

The established physics connection in [Kapustin and Witten](https://arxiv.org/abs/hep-th/0604151)
uses topologically twisted, compactified four-dimensional N=4
supersymmetric Yang–Mills. The target in the [Jaffe–Witten problem](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf)
is the continuum quantum theory on R^4 and its physical mass gap. The
arithmetic reciprocity and geometric duality reviewed here give no
comparison of the physical Wilson transfer at matched coupling,
volume and time. In type A the dual of complex SL(n) is PGL(n), so an
analogy also has a global-form issue. For example the fundamental SU(2)
character does not descend through the center to SO(3). The physical
charge and boundary sectors must be tracked explicitly.

## A directed bound for the full excited residual

The source's cyclic projection in
AutomorphicForms/GeneralLinear/NumberFields/TraceFormula/LatticeComparison/
CyclicSubspaceProjection.lean:9–36,
94–110 transfers projected tests after agreement of the cyclic data.
The Wilson counterpart can instead price precisely what a projection
leaves out. This is an operator inequality, unrelated to any
arithmetic transfer conjecture.

Let b>0 and A=T^b be the positive semidefinite compact Wilson transfer power on the full
program Hilbert space at a fixed torus and coupling. Assume A is
Hilbert–Schmidt. Let P be any finite-rank orthogonal projection, B=PAP,
and denote their sorted eigenvalues by a_i and b_i, zero padding as
needed. Count multiplicities. Set q=h/b >= 2, let 0<L<=a_1 be a
certified vacuum lower bound, and put

    D = Tr A^2 - Tr B^2 = ||A-B||_HS^2,
    d = D - max(0,L^2-b_1^2),    y=b_2^2.

Then the full excited thermal residual satisfies

    R_h = Tr(T/||T||)^h - 1
        <= [Tr B^q - b_1^q + (y+d)^(q/2) - y^(q/2)] / L^q.       (1)

Indeed min-max gives a_i>=b_i and the total squared deficit for i>=2
is at most d. Write f(x)=x^(q/2). Each increment f(b_i^2+t)-f(b_i^2)
is bounded by f(y+t)-f(y). The latter function is superadditive on
nonnegative t, since it is convex and vanishes at zero. Sum and then
divide by a_1^q. Limits of finite sums apply by positivity. The
bound is attained in examples with b_1=a_1=L and y+d<=L^2.
Keep the vacuum and compress one excited eigenvector by mixing it
with a zero eigenvector. This spends the whole deficit on that
excited eigenvalue. A spectral ceiling can preclude spending the
entire deficit on a single mode.

For interval inputs, enclose D above from an upper bound on Tr A^2
and a lower bound on Tr B^2. Use an upper bound on b_1^2 when
subtracting the lower bound on max(0,L^2-b_1^2) to enclose d above.
Use a lower bound on b_1^q for the separate retained trace subtraction.
The remaining increment is increasing in y and d for q>=2.
For the large-period remainder, y+d<L^2 can give exponential
suppression even when the unpowered squared deficit is not o(1/q).
Equation (1) still needs the actual Wilson deficit and residual of
the retained modes. Their dependence on time, rank and physical
volume remains an input.

The HS loss is a necessary accounting step. Every compressed trace
can stay unchanged when an unseen block of near-vacuum modes is
added. Symmetry orbits alone can also miss multiplicities. For an
irrep with carrier V and multiplicity space M, the Haar twirl of a
rank-one projector is the normalized identity on V tensor its
partial trace on M. A single seed therefore spans at most dim V
directions in M. Site-gauge translates of an invariant seed add no
new directions.

## Positive exterior trace filter

GaussianModel/Ramanujan/BaseChange/SpectralTheory/Moments.lean:17–96
approximates a positive-part spectral functional by powers and uses a
separate spectral density argument to get a conclusion on the full
space. Its arithmetic moment inputs are unavailable for Wilson. A
finite adaptation can use directed transfer enclosures and a
polynomial upper bound on the all-sector exterior trace.

For this section assume A is trace class. For the vacuum floor L
above define W=exterior-square(A/L) and
q_1=Tr W. Then R_h <= Tr W^q, since the wedge includes every pair
of the top eigenvalue with one other eigenvalue. Take an odd integer
q=2m+1, m>=1, and a common spectral bound C>=||W|| with C>0. On z in [0,1],
write z^m as the Chebyshev expansion of cos^(2m)(theta/2),
where 2z-1=cos theta. Its Laurent coefficients are
a_j=4^(-m) binom(2m,m+j), -m<=j<=m. Let F_k(z) keep the
terms |j|<=k and add epsilon, where
epsilon=min(1,2 exp(-k^2/m)). The omitted coefficient mass is
at most epsilon by the binomial exponential moment. Therefore
z^m <= F_k(z) <= z^m+2 epsilon. It follows that

    R_h <= Tr W^q <= C^(q-1)|| W^(1/2) F_k(W/C) ||_HS^2.          (2)

The square-root excess of the last bound over Tr W^q is at most
2 epsilon C^((q-1)/2) sqrt(q_1), by the triangle inequality. For
even or noninteger target q>=3 one can use an earlier odd period
with the monotonicity of the true normalized R_h. For 2<=q<3 use
(1) or the exact wedge trace at the earlier period q=2. A sharper theorem for
the physical K threshold uses the normalized wedge without the
vacuum floor. If U=T/||T||, then

    exp(K_h) = 1 + 2 Tr(exterior-square U^h)/(1+R_(2h)).

Thus an upper bound (exp(.061)-1)/2 on the normalized wedge trace
is sufficient on the stated gate.

Powers supplied as independent intervals can lose exponential
precision on conversion to Chebyshev coefficients. The squared
filter can instead be evaluated on a directed same-space operator
enclosure. The Chebyshev recurrence gives
||T_j(X)-T_j(Y)|| <= j^2 ||X-Y|| for self-adjoint contractions.
Use X=2W/C-I and Y=2W_hat/C-I. The sum of a_j j^2 is m/2, hence
||F_k(W/C)-F_k(W_hat/C)|| <= (m/C)||W-W_hat||. With
M=1+2 epsilon the error in the right side of (2) is bounded by

    C^(q-1) [M^2 ||W-W_hat||_1
             + 2M Tr W_hat (m/C)||W-W_hat||].

These follow by expanding the trace difference and using the trace
norm on the first term. W_hat must be positive and its spectrum
inside the same interval. Exterior operator and trace norms can be
priced by expanding the difference of the two tensor squares on
their shared space and restricting to the antisymmetric subspace.
This is a different input from eigenvalues or a few short traces
alone. A large C^((q-1)/2) sqrt(q_1) can erase the gain. A positive
Bernstein-coefficient majorant of degree k cannot solve the same
approximation problem cheaply. Its endpoint coefficient is at least
one, so the majorant is at least z^k pointwise.

## Exact failures and auxiliary sector checks

- **Matched short moments.** For r available integer traces let
  n=r+1, c=log(100n), choose H>2(1+nc), and set
  x_j=1-[1+(n-j)c]/H. Split the binomial multiplicities
  binom(n,j) between the even and odd j spectra, and add a vacuum
  1 to each. Finite differences give equal traces through order r,
  including all multiplicities. The spectrum containing x_n has
  R_H>1/4, whereas the other has
  R_H <= e^(-1)[(1+1/(100n))^n-1]<.0037. This puts K_H on opposite
  sides of .061. For all wedge moments through order k take r=2k.
  Both can be realized by strictly positive reversible Markov
  transfers. If lambda_i are the full sorted eigenvalues, mix the
  rank-i conditional expectation projections of nested partitions
  with weights lambda_i-lambda_(i+1). Their successive orthogonal
  differences have the prescribed eigenvalues. The constant
  projection has strictly positive weight in each example. These
  are exact algebraic controls, not Wilson configurations.
- **Sector twists.** For a finite abelian symmetry Gamma commuting
  with A, each defect Tr A^q-Re Tr(U_g A^q) is half the squared HS
  norm of (I-U_g) A^(q/2). A fixed bank of O(log |Gamma|) twists
  with average Re chi(g) <= 1/2 for every nontrivial character
  bounds the total nontrivial-sector weight by twice its average
  positive defect. Existence follows from the bounded exponential
  moment and a union bound. This pays those multiplicities and
  leaves all neutral excited states. A related positive difference
  appears in GaussianModel/AllRanks/EntryTimes/AdelicBumps.lean:
  84–101, where the terminology describes the bump Fourier
  functional.
- **Group form and interaction.** With a central SU(2) convolution
  weight proportional to exp(beta cos theta), the spin-j eigenvalue
  is I_(2j+1)(beta)/I_1(beta), with multiplicity (2j+1)^2 on raw
  L^2 and one on class functions. It is
  1-2j(j+1)/beta+O(beta^-2) for fixed j. Taking beta=a^(-1) or
  a^(-2) gives different limits for the physical gap even with the
  same character dictionary and positive kernel. After fixing a
  tree, quaternion pairs (i,i) and (i,j) have identical individual
  eigenangles and different commutator traces. A Weyl reduction
  of each remaining variable independently loses the relative
  orientation. Compact character expansion and edge intertwiners
  instead give the genuine Wilson representation change, as in
  [Oeckl and Pfeiffer](https://arxiv.org/abs/hep-th/0008095).
  Nonnegative local coefficients do not make all recoupling
  entries nonnegative. A nontrivial densely supported real
  orthogonal recoupling matrix must have signs.
- **Overlapping cut projections.** The commuting-projector scalar
  identity in GaussianModel/Cohomology/CommutingProjectors/
  ProjectorCovariance.lean:14–20 assumes pairwise commutation and
  a scalar sandwich. Neither follows for Wilson same-ring cut
  posterior projections. For correlated fair signs X,Y with
  E[X|Y]=rho Y, E_X E_Y X=rho^2 X but E_Y E_X X=rho Y.
  Conditional product link colors remain a legitimate use of
  commuting updates at fixed complement.

The planar-crossing construction in
GaussianModel/Foundations/PlanarCrossing/Defs.lean:20–39 and
Compression/Diagonal.lean:58–89 is another obstruction template.
Flattening the basic crossing tensor gives a separate separator
rank test. On the adjacent split it is the identity of size N^2,
so a rank-k matrix incurs squared Frobenius error at least N^2-k.
The repository's rational near-span claim is a different test.

## Signed variant

A finite version of the source positive-part argument preserves the
actual signed functional. For P>=0 bounded, c>0, Y=P/c, and bounded
linear functional ell, for example trace against a trace-class
signed observable, one has for m>=1 and K>=0

    |ell((P-c)_+)|
    <= c ||ell||/m
       + c sum_(k=1)^K (|ell(Y^(mk+1))|+|ell(Y^(mk))|)/k!
       + c ||ell||(1+||Y||)||Y||^(m(K+1))/(K+1)!.

The scalar approximation (y-1)(1-exp(-y^m)) differs from
(y-1)_+ by at most 1/m. For y<=1 bound with (1-y)y^m.
For y>=1 use y^m>=1+m(y-1). Taylor's theorem for the remaining
exponential on the positive axis gives the factorial remainder.
This becomes useful if the true signed powers beat the error.
Replacing them with powers of an unsigned auxiliary transfer would
change the claim.

## Saturating the spectral ceiling

The compression estimate has a sharp version even when the single
mode would exceed the vacuum ceiling. Set lambda_* = max(L,b_1).
Start with the decreasing list g_i=b_(i+1)^2/lambda_*^2
and add the budget delta=(D+b_1^2)/lambda_*^2-1. Fill the
entries greedily up to one, padding by zeros. This stays a
decreasing list. For every prefix of length j its sum is

    min(j, sum_(i=1)^j b_(i+1)^2/lambda_*^2 + delta).

The prefix sum of the actual squared normalized excited spectrum
is bounded by j and by
(D+b_1^2+sum_(i=1)^j b_(i+1)^2)/a_1^2 - 1.
Both bounds imply weak majorization by the greedy list. Apply
the increasing convex power q/2 to obtain a bound on R_h.
Use the exact b_i or directed bounds on the prefixes jointly
so that the stated total budget is respected. The exact-input
bound recovers (1) with L replaced by lambda_* when the budget
fits in the first entry. With enough zero coordinates it is
sharp for unrestricted positive matrices. Give A top
eigenvalue lambda_*, use the filled list for its excited
eigenvalues, and compress each eigenvector against a separate
zero vector to attain the required b_i.

## An interacting control by hand

YM-R418-one-site-su2-purity.md (last edit eda09aee5), sections 1–4,
supplies the eight center masks and bounds the rest of the
spectrum on a periodic one-site SU(2) spatial torus. At spatial
coupling 1/16 and temporal coupling t in {3/16,1/4}, its hand
bounds give vacuum floor L=55/64 and single electric excitation
ratio r<=1/16. Take b=1 in (1). The compression B has its vacuum
entry above L, largest other entry at most r, and retained excited
fourth trace bounded by 3r^4+6r^8+5r^12<1/20000.

R418's off-diagonal block satisfies
ell=||QAP||_HS^2 <= (1/384)(5/4)(9/256)<1/8000.
For the omitted diagonal block, the unprojected single-link
retained second trace is at most X=65/64. Its omitted second
trace is bounded by Y<1/16000, since its first factorial-majorant
term is 9/384^2 and later ratios are at most 1/500. Thus its
three-link omitted second trace is at most
(X+Y)^3-X^3 < 3(33/32)^2/16000 < 1/5000.
Gauge projection only reduces the count. This gives
D<1/4000+1/5000=9/20000 and y+d<1/225.
The last increment in (1) at q=4 is bounded by
2(y+d)d<1/250000. Since L^4>1/2, this gives
R_4<1/8000 and K_4<1/4000 for both fixtures. The two couplings
remain distinct at the original q=2 crossover at K=1/45.
This gives an analytic all-sector control. The self-link geometry
and anisotropic couplings are inherited from R418.

## Evidence and finite-control decision

The local git diff and SHA-256 hashes agree with the linked source
record. Three parallel readers checked the theorem, physical
analogues and numerical controls. A second pass checked both
operator bounds, their interval errors and the isomoment example.

A numerical follow-up starts with CPU intervals on SU(2) central
convolution at beta 1, 4 and 16, beta=0, a planted missing sector
and the isomoment pair. The positive Bessel series gives
I_(n+1)/I_n<=beta/[2(n+1)]. The interacting reference is R418,
with R459 as the prior directed four-period comparator. R418's
blocks also give ||A^2-B^2||_1 <= 2 ell+H+2(||B||_HS+sqrt(H))sqrt(ell)
by block expansion and the HS Cauchy–Schwarz bound. Require
directed coverage and rejection of an incomplete sector
declaration. Compare at equal rank and maximum lag. Failed
coverage or dominant approximation error stops scaling.
A GPU test needs a larger certified contraction after these controls.

## Limits

No local Lean replay, numerical run or GPU job was performed.
At the matched physical return, the necessary Wilson deficit,
retained excited sum, exterior trace and neutral-sector bound
remain open. The arithmetic work does not supply the continuum
construction.
