# YM-GLUE6 — Global quotient transport implies clustering through finite update range

**Status:** independent conditional paper argument, December 23, 2026.
Read by two independent Codex-family readers. Cross-family mathematical
review requested. Inputs: the structural block schedule of YM-GLUE4
and the global cost \(\rho_T\) in YM-GLUE5 §2, at 68731f9f9. No physical
Wilson contraction estimate or new measurement is obtained here.

The global quotient transport coefficient itself is sufficient for a
lattice transfer gap. The proof uses independence of the random seeds
in disjoint update cones and stationarity. It does not require a
weighted transport comparison on dynamics with a frozen slice. It
also applies to bounded continuous group metrics and gives uniqueness
of infinite-volume gauge-invariant local Gibbs expectations under the
same uniform contraction input.

## 1. Assumptions and coefficient

On a rectangular torus use oriented links anchored at their positive
initial vertex. Fix a periodic deterministic schedule of conditional
Wilson block updates, with independent draws for disjoint blocks in
each stage, no plaquette meeting two updated blocks in a stage,
and all links covered in a round. Write \(Q=P^T\) for \(T\) rounds.
Let \(R=rT\), where \(r\) is the sum per round of
\(1+\operatorname{diam}(W_i)\) in maximum-norm anchor distance.

Take a bounded bi-invariant one-link metric \(b\) on the gauge group,
of diameter \(D_b\). For Hamming, \(b(u,v)=1_{u\ne v}\) and \(D_b=1\).
The gauge quotient cost is

\[
 d_b(U,V)=\min_g\sum_e b(U_e,(gV)_e).
\]

The minimum exists, for Hamming by lower semicontinuity on the
compact product of site gauge groups, and for continuous metrics by
continuity. It is a pseudometric on configurations, invariant under
the separate gauge actions on its arguments. The Wilson update is
gauge covariant and preserves its Gibbs probability \(m\).

Assume the following estimate uniformly over compatible rectangular
tori beyond a fixed minimum side length, over configurations \(U\),
and over one-link replacements \(U'\) at \(l\):

\[
 W_{d_b}(Q(U,\cdot),Q(U',\cdot))\le
 \rho b(U_l,U_l'),\qquad 0\le\rho<1.                     \tag{1}
\]

Here \(W_{d_b}\) is infimum expected cost over coupled output laws.
For Hamming this is precisely a uniform upper bound on GLUE5's global
\(\rho_T\). This condition need not be established using a common
history, nor using a gauge supported in an update cone. A finite
local-history estimate \(R_T<1\) with the repaired extension property
is one sufficient way of obtaining (1).

Every bounded gauge-invariant test is Lipschitz for the Hamming
quotient, with Lipschitz constant at most its oscillation. For the
continuous metric use bounded Lipschitz gauge-invariant tests.

## 2. Lipschitz contraction and localization

For any such \(f\), (1) gives the one-link inequality
\[
 |Q f(U)-Q f(U')|\le\rho\,\operatorname{Lip}_{d_b}(f)
                         b(U_l,U_l').
\]
Use gauge covariance to align an arbitrary pair by a minimizing gauge;
change its differing links one by one and add this inequality. This
gives directly
\[
 \operatorname{Lip}_{d_b}(Q^j f)\le\rho^j
                                      \operatorname{Lip}_{d_b}(f).
                                                               \tag{2}
\]
The proof only needs the pointwise Lipschitz inequality, without a
measurable family of pairwise optimal transport plans.

Represent every block draw by a measurable function of its pin
configuration and an independent seed. Such a representation exists
for standard Borel spaces. Each stage expands the backward dependence
of a coordinate by at most \(1+\operatorname{diam}(W_i)\). Include
the whole block and its joint draw when any output coordinate of a
block is needed. For a test supported on link set \(S\), \(Q^j f\)
depends only on the deterministic \(jR\)-neighborhood \(A_j(S)\) of
\(S\). A representative link of every relevant seed is also in this
neighborhood.

For arbitrary \(U,V\), splice the values of \(V\) on \(A_j(S)\) into
\(U\). The spliced configuration agrees with \(V\) there, hence gives
the same value of \(Q^j f\). Its distance from \(U\) is at most
\(D_b |A_j(S)|\), using the identity gauge. Thus
\[
 \operatorname{osc}(Q^j f)
 \le D_b |A_j(S)|\,\rho^j\operatorname{Lip}_{d_b}(f).       \tag{3}
\]
This bound uses the size of the backward support, which is polynomial
in \(j\) for a fixed support, and avoids a total-volume factor.

## 3. Covariance from disjoint backward seeds

If two supports \(S_f,S_g\) are separated in the circular anchor
distance by more than \(2jR\), their backward block-seed sets over
\(j\) rounds are disjoint. For if a stage's block supplied coordinates
to both, its representative anchor would be within \(jR\) of both
supports. Conditional on the entire initial configuration, the
terminal tests are functions of independent random seeds. Therefore
\[
 Q^j(fg)=(Q^j f)(Q^j g)
\]
pointwise. Using stationarity for \(fg,f,g\) gives the exact identity
\[
 \operatorname{Cov}_m(f,g)
 =\operatorname{Cov}_m(Q^j f,Q^j g).
\]
For real random variables the absolute covariance is bounded by
one quarter of the product of their oscillations. Equations (2)–(3)
yield
\[
 |\operatorname{Cov}_m(f,g)|
 \le \frac{D_b^2}{4}|A_j(S_f)|\,|A_j(S_g)|\,
       \rho^{2j}\operatorname{Lip}_{d_b}(f)
                     \operatorname{Lip}_{d_b}(g).          \tag{4}
\]
The actual update-noise representation is used for this independence;
the couplings used to bound (1) may be entirely different.

For spatial slice tests at time separation \(t\), let \(V_s\) be the
number of spatial sites in a slice and time period be \(p\ge2t\).
Each \(A_j\) has at most \(4 V_s(2jR+1)\) anchors, counting four link
orientations. Take \(j=\lfloor(t-1)/(2R)\rfloor\) for \(R>0\).
The covariance is bounded by a fixed constant times
\[
 V_s^2(2jR+1)^2 \rho^{2j}
       \operatorname{Lip}(f)\operatorname{Lip}(g).          \tag{5}
\]
The finite-volume normalized Wilson transfer operator is compact and
positive, with simple vacuum. Send the time period to infinity at
fixed spatial torus, through schedule-compatible periods. For a
centered real gauge-invariant spatial test \(f\), its time correlation
is the positive spectral integral of \(\lambda^t\) for the normalized
transfer. The exponential rate of the bound (5) in \(t\) is
\(\log(1/\rho)/R\). Thus the spectral measure for any such \(f\)
has no mass above \(\exp[-\log(1/\rho)/R]\). Bounded invariant
tests are dense for Hamming. For a continuous chord/geodesic metric,
smooth approximation followed by gauge averaging gives a dense
Lipschitz test set. The fixed-volume positive vacuum multiplier
identifies these with a dense set of vectors. This proves, uniformly
over allowed spatial volumes,
\[
 \boxed{\ \text{elementary lattice gap}\ \ge
                    \frac{\log(1/\rho)}{rT}\ }.           \tag{6}
\]
If \(\rho=0\), (4) gives zero covariance for sufficiently separated
supports after one update; the centered normalized transfer spectrum
is then contained in \(\{0\}\). The gauge quotient is global in (1);
no locality of the minimizing gauge or common-history constraint
enters (2)–(6).

The uniformity over tori in (1) is indispensable. A bound on a single
finite torus gives finite-ring estimates there, not (6) after taking
the time return. A certified finite-box bound on a stronger local
coupling cost may establish (1) using the appropriate embedding.

For normalized transverse averages of bounded gauge-invariant loops
of a fixed short winding length, each link affects a bounded number
of summands. The quotient Lipschitz bound is \(O(1/V_s)\) for fixed
short period, by aligning the optimal gauge and telescoping one link
at a time. Both factors \(V_s\) in (5) then cancel. Consequently the
finite-ring variance of the temporal average tends to zero uniformly
in transverse volume as the time period grows. This is the actual
finite-ring clustering conclusion, beyond a bare vacuum spectral gap.

## 4. Uniqueness of gauge-invariant local Gibbs expectations

On the infinite lattice, define \(Q\) by the same finite-range
parallel updates, using independent seeds. Any Gibbs probability
for the Wilson specification is invariant under a finite collection
of noninteracting block updates. The parallel stage on a local
observable involves only finitely many relevant blocks, so all
stages preserve its expectation as well. For fixed \(j\) and fixed
local gauge-invariant \(f\), the entire backward support embeds in
a sufficiently large compatible torus. Extend the restricted initial
configurations arbitrarily to that torus; locality and (3) give the
same oscillation bound on the infinite system. Thus for any two
Gibbs probabilities \(\mu,\nu\),
\[
 |\mu f-\nu f|=|\mu Q^j f-\nu Q^j f|
 \le D_b |A_j(S)|\,\rho^j\operatorname{Lip}(f)\longrightarrow0 ,
\]
because the neighborhood has polynomial volume growth. This proves
uniqueness of local gauge-invariant expectations conditional on (1).
It is enough here to assert this physical-sector statement, without
making an additional continuum claim.

## 5. An enlarged finite local coupling test

One may establish (1) by a test more permissive than coupling all
common *outcomes* identically. For one differing start link \(l\),
choose a finite deterministic set \(B\) of block-seed nodes within
the \(T\)-round schedule. It may include some nodes outside the
structural forward cone of \(l\). Share all seeds outside \(B\);
conditional on their relevant values, couple the seeds in \(B\)
with each conditional marginal the product of their independent
seed laws. This preserves both actual marginal heat-bath histories.

The possible terminal differences lie inside the structural forward
descendants of the initial link and altered seed nodes. Include
their full terminal gauge collar and backward dependency closure.
For a finite local coupling calculation, all needed shared seeds
and starting values now live in that enlarged box. All other seeds
may be sampled identically afterwards. The coupling therefore extends
to any large enough period-compatible torus. Counting terminal
mismatch cost after a gauge supported in the finite collar gives
an upper bound on global quotient cost. A strict supremum bound
below one for this local test (normalized by changed-link distance
for continuous metrics) proves (1). This enables the choice of
couplings that modify some outcomes formerly classed as common.

For example, if the representative anchors of all chosen seed
nodes lie within \(2R\) of \(l\), the union of possible terminal
anchors is within \(3R\), its gauge collar within \(3R+1\), and the
backward ancestry within \(4R+1\) in anchor distance; endpoints are
within \(4R+2\). Periods at least \(8R+8\) allow a safe nonwrapping
embedding. This is a sufficient test design, not a verified Wilson
bound. A fixed sampling representation might be discontinuous in
the input, so no automatic finite grid error in the starts is claimed.

## 6. Physical target

For a continuum trajectory one would need a uniform positive lower
bound on \(\log(1/\rho(a))/(a\,r(a)T(a))\), along with the construction
and transfer to the reconstructed theory. At a fixed coupling the
essential missing input is already (1) for one finite compatible
schedule and all starting pairs and permitted tori. No such estimate
at \(\beta=11949/5000\) is established here. The global formulation
does allow a broader choice of finite coupling test and supplies a
direct physical consequence once a rigorous contraction is found.


## 7. Independent review record

Two Codex-family readers independently reconstructed the finite-seed
covariance argument, the quotient Lipschitz estimate, the local
support splice, the infinite-volume invariance under a parallel stage,
and the enlarged collar. They accepted (1)–(6) and §§4–5, with the
following precisions now explicit:

- Every application of \(Q\) comprises \(T\) rounds, so \(j\) applications
  are \(jT\) rounds. The schedule is deterministic, with fresh independent
  seeds per block at every stage and across applications.
- For the enlarged seed test, the terminal gauge support is exactly
  restricted to endpoints of potentially differing terminal links;
  include all links incident to those sites when computing cost.
- The infinite-volume statement uses the polynomial support growth of
  the lattice and the product configuration space to splice arbitrary
  initial restrictions into a periodic torus.

Kimi K3.1 Pro independently reviewed the abstract finite-range
Markov version through a tool-free prompt, without any project files
or data. It accepted the oscillation factor, disjoint-seed covariance,
rate \(\log(1/\rho)/R\), and uniqueness of local expectations when
all Gibbs laws are invariant under the infinite-volume update.
Its qualifications are the same explicit product-space, invariance,
independent seed, polynomial-growth and dense physical transfer-test
assumptions above. This is a cross-family check of the abstract core.
No numerical implementation or Wilson contraction input was acquired.


Claude's independent actual-note review YM-GLUE6s at c55a45aeb
accepts §§2–5, the uniform lattice rate and the finite-ring clustering
statement, as conditional results. It also checked a finite Ising-ring
covariance identity numerically. The separation in (4) refers to the
anchors of the full supports in the circular distance (both arcs).
The coefficient (1) is a supremum over compatible tori, so cannot be
inferred from an isolated finite-torus diagnostic. The finite sufficient
tests are the repaired local coupling of YM-GLUE4/5 and the enlarged
test of §5. The independent review recommends using (6) in place of
the weighted spectral step in GLUE4, after bounding global rho via its
finite-history extension. The Wilson input remains open.
