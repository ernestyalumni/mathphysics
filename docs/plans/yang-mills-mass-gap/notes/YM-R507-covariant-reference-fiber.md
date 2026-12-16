# YM-R507. A covariant reference field for the ordinary one-step residual

R506 can be strengthened using a reference fine field
built from the prescribed coarse links themselves. The
small-field condition then concerns coarse plaquette angles,
without a small-link gauge for the whole patch. Together
with the ordinary one-face curvature tail this gives an
exponential error in beta for the residual of bounded
fine marks with a uniform chart Lipschitz bound after one exact straight factor-two observation.

Use the untwisted ordinary SU(2) Wilson law in dimension
three or four, even fine extents at least four, R83d's
one-face curvature bound, and R501's finite-product-ball
weighted covariance argument. Work in the R483 rooted
forest variables at fixed coarse \(W\). Constants below
are independent of volume and coarse holonomy.

## 1. A coarse-covariant lift and its flat plaquettes

For an oriented positive fine link \(e=(x,x+\hat\mu)\)
write \(a(x)\) for its coarse cell root. Define
\(U^\circ_e=1\) when its endpoints are in the same coarse
cell and \(U^\circ_e=W_{a(x),\mu}\) when it crosses the
corresponding coarse edge. This respects every prescribed
half-edge and every forest link. The prescription is
covariant under arbitrary changes of coarse root gauges,
with the root gauge lifted constantly within a cell.

For a fine \((\mu,\nu)\)-plaquette, the reference
holonomy is identity if the plaquette crosses zero or
one of the two coarse cell boundaries. With both
boundaries crossed it is the corresponding positively
anchored coarse plaquette. The four lifted factors give
this by cancellation, even for noncommuting links.
One fixed coarse-link near-identity condition is
therefore unnecessary. Let \(\varepsilon\) bound the
relevant coarse plaquette angles, so it also bounds the
reference fine plaquette angles on the interaction patch.
Include every face used in a path comparison below, even if
only its conjugating path meets the perturbation support.

In the rooted forest section write \(U_e=e^{y_e}U^\circ_e\).
The free coordinate \(y_e\) transforms by conjugation
at the initial coarse root. The radius constraints
\(|y_e|\le r_0\) are gauge invariant. Haar density for
\(y_e\) has the original single-link log Jacobian
independent of the value of \(U^\circ_e\).

## 2. Curvature control of the conditional Hessian

For a free perturbation \(v\) supported in \(Q\), set
\(U_e(t)=e^{t v_e}U^\circ_e\), keeping all links outside
\(Q\) at their reference values. Let \(C^\circ v\) be the
collection of left velocities of the resulting
plaquette words at \(t=0\). All adjoint transports in this
operator are orthogonal. We claim a uniform lower
bound
\[
                       \|C^\circ v\|_2 \ge c_d\|v\|_2
                                                        \tag{1}
\]
for sufficiently small \(\varepsilon\).

Use the same two fine paths for each free link as in
R483b. Their quotient in the rooted frame is
\(U_e(U^\circ_e)^{-1}\): the chosen comparator uses forest
links and the prescribed positive two-link product
only, or just forest links for an internal edge.
Sliding one path to the other expresses this quotient
as an ordered product of at most \(C_d\) conjugated
oriented fine plaquettes. The comparison includes only
bounded lengths and stays within a brick of bounded
diameter, also at a periodic seam. At the reference
the product is identity. To differentiate a conjugated
factor \(Q(t)=B(t)P(t)B(t)^{-1}\), its left velocity is
\[
     \dot Q Q^{-1}
       =(I-\operatorname{Ad}_{Q})\,\dot B B^{-1}
                       +\operatorname{Ad}_B(\dot P P^{-1}).
\]
For an inverted plaquette velocity use its negative
orthogonal transport. At \(t=0\) the first term has
norm at most \(C\varepsilon\) times the sum of
\(|v_\ell|\) in the conjugating path. For the second
term the norm is the relevant \(|(C^\circ v)_p|\).
The derivative of the full product on the left is
\(v_e\). Summing squared estimates over \(e\in Q\)
and using bounded overlap gives
\[
                  \|v\|_2
              \le C_d\|C^\circ v\|_2+C_d\varepsilon\|v\|_2.
\]
Plaquettes in the comparison disjoint from \(Q\)
have zero perturbation velocity. Absorb the last
term to obtain (1).

For each plaquette write \(A_p=\dot P_p P_p^{-1}\)
and work at \(t=0\). The second derivative of its Wilson
cost is
\[
          -\tau\big((\dot A_p+A_p^2)P_p\big)
             =|A_p|^2\tau(P_p)-\tau(\dot A_p P_p).
\]
For SU(2), \(A_p^2=-|A_p|^2 I\) in the unit
quaternion metric. Each factor velocity along the
link variation is constant before the adjoint product
rule. Differentiating the displayed product transports
gives \(|\dot A_p|\le C\sum_{\ell\in\partial p}|v_\ell|^2\).
It is traceless, so its scalar pairing with \(P_p\)
is at most \(C\varepsilon\sum_{\ell\in\partial p}|v_\ell|^2\)
in magnitude. The factor \(\tau(P_p)\) differs from one
by \(O(\varepsilon^2)\). Summing and using (1) yields
a positive Hessian lower bound at the reference
independent of \(Q\) and of the values of the coarse
links. The reference need not be stationary.

Each Hessian block is a bounded smooth function of a
bounded number of link arguments in the compact group.
Varying all interior and boundary \(y_e\) in small radius
\(r_0\) changes the interior block row and column sums
by at most \(C_d r_0\). Thus the same positive coercivity
holds throughout the product chart. The finite-range
convex-wall proof of R501 applies also here: the
linear term in its degree-two Taylor extension is
allowed because it changes no Hessian. This gives
the same distance-decaying conditional covariance
bound and uniform boundary sensitivity.

## 3. Removal of the local cutoff in the ordinary law

Take a radius-\(R\) fine patch \(Q\) around the full
rooted support of \(f\), with a fixed-width enlargement
for its boundary, prescribed coarse links and all the
local path comparisons. Take \(Q\) to fit in the
periodic torus. Define a good event by requiring the
relevant coarse plaquette angles \(\le\varepsilon\)
and \(|y_e|\le r_0\) on \(Q\cup\partial Q\).
As an event in the original unconditioned law it
contains the event of fine plaquette angles
\(\le\theta_*\) on the enlarged patch, for a sufficiently
small fixed \(\theta_*>0\). For the coarse condition
use the four-plaquette word of a coarse square.
For the fine-link condition use the path comparison of
§2 before differentiation. In every link comparison the
distance from \(U^\circ_e\) is at most the sum of the
angles in a bounded set of fine faces. Thus the total
bad-event probability is
\[
                     q\le C R^d e^{-b\beta}.             \tag{2}
\]
This uses only the marginal tail of the **ordinary**
neutral Wilson plaquette. No simultaneous small-link
gauge, background partition ratio or flat conditional
moment for the ordinary field is needed.

Define \(F^\circ_Q(W)\) as the bounded conditional
predictor from the finite integral over the small
\(Q\)-balls with the exterior free boundary held at
\(U^\circ(W)\). Set it to zero when the relevant
coarse curvature test fails. Use the exact Wilson
action restricted to the plaquettes meeting \(Q\).
The reference lift, the coarse curvature test and
the integral are gauge covariant, so the predictor is
a gauge-invariant function of the coarse observations
in the enlarged patch. It satisfies
\(\|F^\circ_Q\|_\infty\le\|f\|_\infty\).

Condition on all of \(W\) and on the free links outside
\(Q\). In the local good event, interpolate its small
boundary logarithms to zero in the shifted chart while
leaving \(W\) fixed. The derivative is the conditional
covariance of \(f\) with boundary terms of Lipschitz
norm \(C|y_b|\) supported within a fixed distance of
the exterior boundary. Applying §2 and R501 gives
a change of mean at most \(C L_f R^d e^{-cR}\).
On the complementary event the error in the observable
is bounded by \(2\|f\|_\infty\). R506's conditional
expectation argument now gives
\[
 \left\|{\mathbb E}\big[f-F^\circ_Q(W)
                  \mid W,\ \text{free links outside }Q\big]\right\|_1
 \le C R^d\left(L_f e^{-cR}+\|f\|_\infty e^{-b\beta}\right).
                                                        \tag{3}
\]
Both exact law and predictor in (3) refer to the
same ordinary Wilson input. In particular the bias
term holds uniformly over arbitrarily many faraway
large-field regions and uses no estimate of a global
coarse angular budget.

## 4. Fixed-band consequence and scope

Use the reflected marked slab construction in R506 for
the bounded gauge-invariant residual \(f-F^\circ_Q(W)\).
Place both the fine mark and predictor in the same
future slab, and use the actual reflected word at the
opposite slab. Positivity of the ordinary transfer
gives the nonnegative centered spectral reading after
the fixed-transverse temporal vacuum limit. At a coarse
gap \(k=\lceil C_3 R\rceil\), choose the placement so
the opposite fine support lies outside \(Q\). Equation
(3) bounds this autocovariance by its right-hand side
times \(4\|f\|_\infty\). Thus the residual weight on
\([0,h]\) in coarse step energy is bounded by that
quantity times \(e^{h\lceil C_3R\rceil}\).
At \(R\asymp\beta\) and any sufficiently small fixed
\(h>0\), this is \(C e^{-b'\beta}\) for bounded marks
or marks with only polynomial norm growth in beta.
The allowed lattice sizes must grow enough for this
patch. For a fixed physical band \(h=2a\Lambda\),
the physical time thickness of the mark tends to zero
if \(a\beta\to0\).

The exponentially small residual term leaves the
physical spectrum of \(F^\circ_Q(W)\) as a separate
estimate. Also \(e^{-b'\beta}\) can only be used after
a renormalization if the corresponding square of the
normalization is dominated by the available exponent.
No value large enough for inverse-spacing powers has
been obtained on the proposed logarithmic tuning. The
argument is one step in the original Wilson model, and
further steps need comparable estimates for the actual
induced action, using a block map with the required
multiscale composition.

Coarse-covariant lifts, finite-range fluctuation
estimates and local effective observables in small fields
are part of Bałaban's renormalization analysis. See
[Propagators and renormalization transformations II](https://doi.org/10.1007/BF01240221)
and
[Renormalization group approach I](https://doi.org/10.1007/BF01215223).
Here the reference is the direct copied crossing field
for the prescribed straight paths, with local
ordinary-law event removal and a bounded-mark residual
estimate. The straight-path Haar fiber and its local
comparison also appear in
[Bhattacharjee, Bhattacharya, Lockwood and Romanov, §12.2](https://hexagonmath.org/pdf/2610.00341v5#page=81).

## Relation to published work

The straight-path lift, including its copied fine plaquettes, appears in [One Cube Estimate, v7](https://hexagonmath.org/2610.00341v7), §XII B just before Lemma 346 and Proposition 525(i). Lemma 570 gives the covariant plaquette variations. This note uses these constructions for a bounded residual estimate in the ordinary fine Wilson measure, with its stated support and coarse-curvature restrictions.
