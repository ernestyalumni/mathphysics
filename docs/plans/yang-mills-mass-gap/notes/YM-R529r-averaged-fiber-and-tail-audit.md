# YM-R529r. Audit of the averaged fiber and its conditional tails

## Result

The R529 compact inverse, exact Haar factor, relative plaquette
bound and recentered quadratic excess survive the paper audit.
Two scope corrections were needed in the first version. The
weight must satisfy \(0\le\lambda<1\), and the time-reflection
variant needs a shared spatial tree template. The revised
version adds both. The positivity claim applies to the algebra
whose anchor and active fine paths stay on one side.

Hexagon v7 already proves the global inverse, singular-value
window and product inverse-Haar Jacobian for its smooth projected
average. Its relative-global results include the flat-fiber
case of the energy comparison as a direct consequence. The
remaining distinction examined here is the whole-fiber excess
about the actual stationary minimum at small *nonzero* coarse
curvature and the specified time-reflection-compatible path
choice.

R530's whole-exterior weighted comparison and annulus selection
pass the audit. Its full-chart translation hypothesis is
independent of the stated local Hessian continuity in the
perturbation step.

## Labels

**Conjectured.** Same-family proof review of R529 and R530. The
mathematical checks are paper-only. **Source-claims** for the
named propositions in the v7 comparison, with the stated
deductions distinguished from the source statements.

## Evidence

### 1. Inverse, gauge and Haar signs

Write \(V_j=Ae^{t x_j}\) at a common crossing \(A\). The relative
logarithm is \(t(x_j-x_0)+O(t^2)\), so the right-inserted
derivative of the output is
\((1-\lambda)x_0+\lambda\sum_{j>0}\omega_jx_j\). Under
source and target root gauges \((g_a,g_b)\), each relative is
conjugated by \(g_b\), giving \(B\mapsto g_a B g_b^{-1}\).

The map \(V_0\mapsto W\exp(-\lambda F(V_0))\) is globally
\(\kappa\)-Lipschitz in round distance. Complete compact group
geometry gives one fixed point. In the derivative of
\(B(V_0)=V_0e^{\lambda F(V_0)}\), the derivative holding the
exponential fixed is a translated isometry and the additional
term has norm at most \(\kappa\). The inverse function theorem
and compactness give the smooth inverse and uniform derivative
bounds for each fixed choice of map parameters. A literal
condition \(\lambda<1\) would allow \(\lambda=-2\). With one
follower equal to identity and \(V_0=\exp(xE)\), the output on
that subgroup then has angle \(x+2f(x)\). Its derivative
changes sign between the \(f'=1\) and \(f'=-1\) pieces of an
allowed tent, giving a failure of injectivity for small enough
support that the angle does not wrap. The revised nonnegative
weight range excludes this example.

From the rooted tree edges to the gauge frames, successive
left translations or inversions preserve normalized Haar.
Conditioned on these frames, every remaining link is an
independent Haar variable before applying the action. After
the change to \(W,z\) the derivative in the anchor variables
is block diagonal, and its other diagonal block is the
identity on \(z\). The density at fixed \(W\) is therefore
\(e^{-\beta H(U(W,z))}\prod_b J_b^{-1}\) against product Haar
in \(z\). Its action includes \(+\beta^{-1}\sum_b\log J_b\).
For a sign check where every follower is \(A\) and
\(V_0=Ae^x\) lies in the log part of the cutoff, the output is
\(Ae^{(1-\lambda)x}\). With \(r=|x|\), its Haar Jacobian is
\[
             (1-\lambda)
                   \left[\frac{\sin((1-\lambda)r)}{\sin r}\right]^2.
\]
This also checks the three-dimensional determinant in the flat
limit.

### 2. Relative comparison and the full-ball estimate

For any chosen internal tree, root two comparison paths in the
same lifted cell or two-cell brick. A swap of adjacent
perpendicular steps cancels the common suffix of the two
words and leaves one oriented plaquette conjugated by the
shared prefix. If it starts at a different corner than the
same-base positive convention, put the extra boundary prefix
of bounded length into the conjugator. Comparing that factor
at two configurations costs one plaquette distance plus
\(C\epsilon\) times its conjugator distance at a comparator
plaquette of angle at most \(\epsilon\). The constant follows
by subtracting the quaternion identity before changing
conjugators. At a two-cell periodic seam the brick is lifted
through the chosen interface and uses no link through the
opposite interface of that same pair. Thus the loop fillings
remain contractible, distinct positive crossing groups remain
disjoint, and the template overlaps are bounded.

For fixed \(W\) and small comparator curvature the anchor
relation bounds the anchor difference by its weighted
relative-word differences. The other crossings, including
zero-weight ones, are controlled by their own relative words
and the anchor. Equation (4) has the correct uniform
absorption. A second derivative at the reference gives a
strictly positive quadratic form in the free coordinates.
The stationary equation uses a finite-range reference
Hessian inverse with an exponentially decaying Neumann
series. Finite range and uniform third derivatives give its
sup-norm contraction on the proposed reference ball.

For the full-ball extension, the difference of Wilson
excess and the relative plaquette energy pairs each varying
plaquette difference with the fixed comparator plaquette
minus identity. Its second derivative has sparse absolute
block row and column bounds \(O(\epsilon)\) on the entire
product principal balls. Adding \(\beta^{-1}\sum_b\log J_b\)
has block bounds \(O(\beta^{-1})\) there. The first derivative
of this *sum* vanishes at the full-energy stationary point.
Individual local action or Jacobian derivatives need not
vanish there. Integration along the principal segment and
the relative lower bound prove the displayed quadratic
excess. The argument bridges the small stationary chart to
the full fiber by a uniform bound on this difference.

At the copied crossings \(V_j=W_b\) there is also a stronger
local Jacobian fact. The pair of root gauges
\((W_b g W_b^{-1},g)\) keeps \(W_b\) fixed and transforms each
follower's relative coordinates by \({\rm Ad}_g\). The
Jacobian is invariant under this transformation. Its gradient
at the copied input is an invariant linear form on a direct
sum of adjoint triples, hence zero. This lets the reference
gradient bound omit the term \(O(\beta^{-1})\) when seeking a
stationary displacement, while the Hessian comparison still
uses large \(\beta\).

### 3. Reflection and exact overlap with v7

For temporal paths use a spatial tree in the source even
slice, the two time steps on the selected strand, and the
inverse tree in the target even slice. A common spatial tree
template on all even slices makes reflection send a chosen
strand to the reverse strand with the same label. The former
non-tree step can become the other step under reflection,
which poses no issue because the binary map depends on the
whole rooted path. The oddness and equivariance of the
relative logarithm imply \(B(V^{-1})=B(V)^{-1}\) for the
componentwise inverses of the ordered list. The reflected
spatial paths agree in order without inversion.

Without the shared spatial template, one slice can reach
\((1,1,0)\) along the \(x\)-then-\(y\) tree and another along
\(y\)-then-\(x\). A single nonidentity \(x\)-edge at the latter
root, with the crossing and return tree equal to identity,
makes the two path values differ. This breaks the
intertwining of an anchor crossing at \(\lambda=0\) and by
continuity at small positive weights. The revised template
assumption is sufficient.

For a fixed integer-time reflection, condition on the
spatial links in its two boundary slices. Each Wilson
plaquette is in one closed half or the boundary. The fine
half factors are reflected copies and the conditional
expectation of a reflected product is a squared modulus.
At even planes the supported bond paths may lie on a
boundary even slice or in its half. At odd planes the
temporal bonds straddling a boundary are outside the algebra.
This proves the specified reflected-square inequality in the
pushforward without deriving a Markov transfer or a
spectral bound.

The unprojected cutoff form in v7 Eq. (35) uses a common gate
on the maximum relative path displacement. It folds at a
bad interface in Proposition 414. In contrast, v7 itself
also gives the smooth projected average in Definition 438
and Proposition 440. For SU(2) its projection is the
imaginary quaternion part. Theorem 441 gives the global
\(7/8\) contraction, the singular-value interval
\([1/8,15/8]\), the positive determinant bounds, and the
global inverse. Proposition 444 gives the full product
diffeomorphism, the inverse-Jacobian conditional Haar
density, and the local \(+\sum_b\log J_b\) energy term.
Those results overlap R529 §§1–2. The fixed-point argument
uses the same weighted form. The two paths at each
transverse position of the v7 average may have different
internal legs, so identifying them with the interface
crossings directly gives equal algebra on the identity-internal
slice if one replaces the radial cutoff by \(f(r)=\sin r\).
R529 instead prescribes a per-relative taper with an exact
logarithm near zero and allows a different rooted path list
and weights.
[v7 Eq. (35), p. 193](https://hexagonmath.org/pdf/2610.00341v7#page=193)
[v7 Propositions 414 and 440, pp. 227 and 243](https://hexagonmath.org/pdf/2610.00341v7#page=243)
[v7 Theorem 441 and Proposition 444, pp. 244 and 246](https://hexagonmath.org/pdf/2610.00341v7#page=244)

For the projected average, Proposition 440(ii) already
controls the global squared distance from the copied lift
by \(1344Q(U)\). When \(W\) is flat this is an excess bound
from a zero-action field. Theorem 441(ii) has its Jacobian
minimum when all the relative paths are identity, as at the
copied lift. Thus v7 also yields global quadratic lower
excess for its flat Jacobian-included fiber by adding the
nonnegative log-Jacobian difference. The corresponding
Taylor upper estimate follows from global bounded local
second derivatives and a stationary center. Proposition 447
extends the local chart Hessian, weighted covariance and
finite-window Peierls estimate to the projected average.
I did not find a relative global excess comparison at the
true *nonflat* constrained stationary point in this treatment.
The same relative-loop argument in R529 §3 can use the v7
paths: its relative path words are bounded brick loops in
the rooted gauge, and the internal legs between a path word
and its private crossing are already controlled by the
internal-loop estimates. Remark 448 leaves other projected-map
iteration results outside those one-step statements.
[v7 Proposition 440(ii) and Theorem 441(ii), pp. 243–244](https://hexagonmath.org/pdf/2610.00341v7#page=243)
[v7 Proposition 447 and Remark 448, pp. 247–248](https://hexagonmath.org/pdf/2610.00341v7#page=247)

### 4. R530 weighted reset and its hypotheses

If the mixed block bound is \(Ce^{-\alpha d(e,b)}\) for
\(e\in Q,b\notin Q\), division of the \(b\)-column by
\(e^{-\alpha d(b,Q)/2}\) leaves a block bounded by
\(Ce^{-\alpha d(e,b)/2}\). Both row and column sums are
uniform by polynomial ball growth, so the Schur bound
controls the mixed contribution by the geometric mean of
inside energy and weighted exterior energy. The numerator and
denominator comparisons use the same exterior and pay the
same weighted exterior term with the signs shown in (3)–(4).
The Haar powers cancel by integration on the small inside
balls below and by Gaussian integration above.

If \(b\in Q_{j+k}\setminus Q_{j+k-1}\), the triangle
inequality gives \(d(b,Q_j)>(k-1)R\). The least maximizer
of \(A_j/\delta^j\) exists after saturation and bounds all
later energies by \(A_j\delta^k\). Thus Abel summation
really bounds the whole weighted exterior by
\(A_j(\delta-1)/(1-r\delta)\). It also gives
\(A_j\ge\delta^j A_0\). Polynomial volume growth lets the
conditional comparison be summed over the deterministic
sets \(Q_j\). I found no gap in the annular estimate or
the large-\(\beta\) normalization. The global action
and Hessian hypotheses play separate roles.

In the perturbed-action assertion, the extra entire-chart
translation regularity does not follow from bounded Hessian
and a near-center modulus. For a one-link example, set
\(H_n(e^y)=1-\tau(e^y)+a_n^2\chi(y_\perp)
\psi((y_1-y_0)/a_n)\), where \(a_n\downarrow0\), \(y_0\)
is fixed in \((0,1)\), \(\chi\) is a nonnegative smooth
cutoff equal to one near zero, and \(\psi\) is a nonnegative
smooth bump in \((-1/4,1/4)\) with \(\psi''(0)\ne0\).
The cutoff is supported inside the principal ball. The
action has the global quadratic excess, uniformly bounded
Hessian and the same near-zero derivatives as the base action.
Independent site copies retain these properties on tori.
Translation by \(a_n\) in the first direction removes the
bump from the neighborhood of \(y=y_0e_1\), so the second
derivative of the translated difference there is
\(-\psi''(0)+O(a_n)\), rather than \(O(a_n)\). This checks
the need to verify the additional modulus in that argument.
R530 states it separately.

V7 Proposition 374 and Corollary 375 control the mass of a
bad plaquette and an off-chart event in a window with a calm
completion, with a curvature condition and entropy cost
depending on that window. Proposition 447(iv) transfers
the Peierls comparison to the projected average. This is
relevant prior tail work but does not supply the R530
bound on the exponential moment of the scaled energy of
every deterministic marked set under its global centered
hypotheses. The weighted matrix estimates also overlap in
method with the Schur arguments of v7 Lemmas 368 and 459.
[v7 Proposition 374 and Corollary 375, pp. 209–210](https://hexagonmath.org/pdf/2610.00341v7#page=209)
[v7 Lemmas 368 and 459, pp. 204 and 251](https://hexagonmath.org/pdf/2610.00341v7#page=251)

## Not done / not checked

This is a same-family audit. It establishes neither a
general priority claim about group averages nor the
hypotheses of either result for repeated physical-scale
blocking. The author's branches were left to their owner.
No measurements were made.
