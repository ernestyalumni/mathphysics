# YM-R543. Time-local removal of the Wilson chart on controlled sections

Use the exact straight one-step Wilson fiber at uniformly small
coarse plaquette curvature and center the free logs at its
stationary field. Assume R516 and the arbitrary-exterior
local-reset and convex-chart comparison from R524/R530/R533.
The coarse background need not be time-static.
Write \(V\) for the transverse fine site count. For sufficiently
small \(\theta>0\), large \(\beta\) and
\(\log V\le\theta\beta\), the removal of the small Wilson chart
has a candidate decomposition into terms supported on time
windows across the entire spatial section. Their local coarse
directional Hessian norms are bounded by \(Ce^{-b\beta-cr}\)
for time radius \(r\). The bound concerns the exact Wilson
normalization at fixed \(W\).

## 1. Arbitrary partial cutoffs and positive time bridges

Use principal log coordinates with their exact single-link Haar
factor. A partial cutoff restricts any deterministic subset \(S\)
to radius-\(r_0\) balls and leaves the other links in radius-\(\pi\)
principal balls. The energy and its centered global quadratic
excess are the same for every such domain. The local-reset
conditional proof still applies: its lower normalizing balls
of radius \(\beta^{-1/2}\) fit all allowed radii, and its
upper comparison may integrate over the larger Euclidean space.
The fixed-threshold arbitrary-exterior proof of R524 only needs
a deterministic finite number of shells when an interior
link is at a fixed positive bad radius. Its bound therefore
holds uniformly over the partial cutoffs, including after
conditioning on endpoint layers sufficiently far in time.

The same argument applies to an energy obtained by convexly
interpolating two centered finite-range energies with uniform
global quadratic excess, a common small-chart Hessian floor
and uniformly bounded local derivatives. It applies in
particular to cutting a time cylinder by replacing the
centered \(H(y)\) with \(H(y_Q,0)+H(0,y_{Q^c})-H(0)\).
The latter has quadratic excess by applying the original
bound to each disjoint set of variables. Its Hessian at zero
uses principal blocks, so it has the convex chart floor
after shrinking the chart if needed. The interpolation has
these bounds as well. A confined Wilson center with copied
exterior has the same global quadratic excess on its own
variables: use the R516 comparison on two fields agreeing
outside the cylinder, with the global small-curvature copied
lift as exterior. The restricted stationary field stays
uniformly close by R532. Interpolating restricted centered
models is therefore also permitted.

Group individual variables into time layers of thickness at
least the interaction range. The product Haar base and local
finite-range action then give strictly positive kernels
between adjacent layers, with time-dependent allowed domains.
No self-adjointness is assumed. The full-layer TV comparison
of R533 Section 1 applies in each time window of length
\(2k\), with \(k=\lceil A\beta\rceil\): the proof uses only
the arbitrary-exterior tail, the fixed chart convexity,
and layer and slab sizes \(O(V)\) and \(O(kV)\).
It gives a midpoint comparison law independent of both
endpoints, with diameter bound
\[
                    2\delta\le C V(k+1)e^{-b_0\beta}
\]
for sufficiently large \(A\). Endpoint conditioning places
no constraint on whether those endpoints themselves are
in the small chart. Outside the cutoff set, choose the
same strong convex restriction for the comparison integral
only after charging its probability cost. The local
normalization argument includes whatever hard restrictions
were already imposed.

As in R535 the fixed-terminal Markov chain composes these
bounds on disjoint time windows, including both arcs of a
circle. For two groups of a fixed finite number of support
bands, with every band of one group at time distance \(D\)
from each band of the other, the bounded covariance satisfies
\[
           |\operatorname{Cov}(f,g)|
                 \le C_m\|f\|_\infty\|g\|_\infty
                                e^{-c(D-C_0\beta)_+}.             \tag{1}
\]
For several bands, condition on the whole first group.
The gaps between its bands are independent Markov bridges
once the endpoints are fixed. In each gap with second-group
marks, compare the joint law at those marks while changing
the two endpoints separately. Good-window contraction to
the earliest or latest second-group band, followed by
the other transitions, gives (1) by summing over the
bounded number of gaps. The allowed section threshold can
be chosen so \(2\delta\le e^{-b_1\beta}\).

## 2. Rare indicators with localized normalized derivatives

As in the Gaussian R542, use any deterministic order and
let \(p_e\) be the probability of the bad event at one
link with all predecessor links restricted to the chart.
The local-reset joint moment bound, with those domains,
gives \(p_e\le Ce^{-b_2\beta}\). It is uniform over all
the interpolations above. The exact chart-removal
contribution to the pressure is
\[
     J_{\rm Wilson}(W)=-\log\nu_W(\text{all links good})
                                  =-\sum_e\log(1-p_e).
\]
Thus \(F_{\rm full}=F_{\rm chart}-J_{\rm Wilson}\), with
the same cutoff and center at each \(W\).

The derivatives of a normalized probability yield cumulants
of this bad indicator with derivatives of the action.
In centered frames each local \(W\)-score, including up
to two \(W\)-derivatives in sup-unit directions, is
bounded by \(C\beta\) in absolute value: the full principal
chart is compact, the word derivatives are bounded and
R532 gives uniform stationary-field derivatives. The Haar
density and all radius cutoffs in the centered variables
are fixed. For any cumulant with one bad indicator and
a fixed number \(m-1\) of such local scores, the moment
polynomial immediately gives
\[
                   |\kappa|\le C_m\beta^{m-1}e^{-b_2\beta}.
\]
Across the longest edge of a minimum spanning tree of
the anchor times, (1) instead gives
\(C_m\beta^{m-1}e^{-c_m(D-C_0'\beta)_+}\),
where \(D\) is the time diameter. The factorization is the
same cumulant subtraction as in R541. Combine these bounds
by a geometric mean with sufficiently small positive
weight on the time bound, depending on \(m\). It yields
\[
                   |\kappa|\le C_m\beta^{m-1}
                                      e^{-b_3\beta-c_m' D}.      \tag{2}
\]
The initial time shift of order \(\beta\) is paid by
part of the rare-event exponent. Summing the score anchors
uses a factor at most \(C_m V^{m-1}\) and convergent
temporal exponential sums. There are only finitely many
orders here, at most the bad mark, two directional sources
and one interpolation source. Shrink \(\theta\) to
absorb these transverse factors, and a part of the
remaining exponent absorbs the polynomial in \(\beta\).

## 3. Local approximation in time

At anchor \(e\), choose the whole-section cylinder \(Q_r(e)\)
of time radius \(r\). Interpolate the cut just described,
inserting only wall-local terms into the normalized derivative
formula for \(p_e\). By (2) the \(p_e\) error and its first
two coarse derivatives are \(O(e^{-b\beta-cr})\).
The inside cut model still uses the original global center.
Replace it with the centered model at the confined
Dirichlet stationary field. The action differences and
their coarse derivatives in each local term are
\(C\beta e^{-c\,d_{\rm time}(p,Q_r^c)}\) at an anchor \(p\),
by the R532 local stationary estimate and its complex
derivative comparison. They are uniformly bounded on the
full principal balls by the bounded group word derivatives.
Interpolate again, using the positive quadratic excess of
both ends. For an inserted correction term far from \(e\)
pay the time separation in (2); for one near \(e\) pay its
coefficient smallness. The exponential convolution gives
the same error with two coarse derivatives. Any change of
local frame is done in the energy coefficients on the fixed
domains, not by moving the indicator boundary.

The local probability uses only coarse data in the thickened
time cylinder and predecessor restrictions inside it.
For all these models it is below \(1/2\) at large beta.
Composition with \(-\log(1-p)\) and telescoping over time
radii therefore give the stated decomposition, using the
full-period expression at saturation. Gauge invariance
follows from covariance of the two stationary constructions
and the radius balls in centered Haar frames.

Together with R541 and R542, this identifies the exact
one-step pressure and its determinant on the admitted
transverse sections, with a time-local exponentially small
chart-removal Hessian. The chart-removal terms can depend
on the full spatial section. This does not give the spatial
locality required in the full scale defect or an estimate at
infinite transverse volume for fixed beta. Independent review
is pending.
