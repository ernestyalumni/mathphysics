# YM-R533r. Separate audits of the hard-fiber gap and the local determinant

## Verdicts

**R533.** The bridge argument supports the stated conditional
transfer gap for time-static spatial coarse observations of
small curvature and identity temporal observations, assuming
the stated R516, R524 and R501 bounds. The exact quotient
construction requires the static and temporal-identity hypotheses.
It does not require the spatial coarse links to lie near identity.
There is no need to restrict the argument to the flat fiber.

**R532.** The local decomposition of the classical action and
one-step determinant follows from the stated R516 stationary
branch and the uniform complex chart argument. The determinant
must use tangent frames centered at each solved field. The
proof gives exact equality and bounds attached to the
individual local terms on the small-curvature domain.

Both are paper-only same-family audits. An independent model
family has not reviewed these verdicts.

## R533. The actual endpoint bridge

### Plane coordinates and positive transfer

Time is direction zero in the first-lowest-parity forest.
At even time a link path from any spatial site to its marked
coarse root stays in that even plane. At odd time the first
parent step removes the odd time bit, attaching the odd site
to its even predecessor by a vertical forest link. Hence in
the rooted chart the first temporal links of the two-step
slab are identity. The second temporal links at marked
spatial sites are the fixed temporal observations, which
are identity here. The other second temporal links are
independent Haar integrations before adding the action.

On an even time plane let \(\rho_{W_s}\) be its product
Haar disintegration at the prescribed spatial coarse
products. The unmarked site gauge group fixes all coarse
roots. It preserves \(\rho_{W_s}\) for any such \(W_s\).
For a prescribed spatial product the intermediate gauge
factors cancel and the endpoint gauges are identity. The
rooted spatial forest selects one representative of each
orbit under that group. The projected plane is the
space of the remaining rooted spatial free links. There
is no extra averaging over the marked root gauges in
this identification.

Include half the even-plane spatial cost on each adjacent
slab. In the odd plane keep the ordinary spatial Haar
measure and its spatial cost. Before integrating the
remaining second temporal products the two crossed
temporal kernels are adjoints, because the two ends
use the same \(W_s\), the same boundary half weights and
the real Wilson temporal plaquette cost. If \(A\) is the
crossed operator including the half weights, the
unaveraged slab kernel is \(A^*A\). The second temporal
products implement the unmarked-site Haar projector
\(\Pi\) on the end plane. Simultaneous covariance of the
crossed action makes \(A\) intertwine the unmarked site
actions, so \(A^*A\Pi=\Pi A^*A\Pi\). This is precisely the
positive \(K\) on the quotient used by R488 and R505.
R505's angular-budget hypothesis is used for that note's
tail estimates. The above transfer identity uses none of
that budget. The topology of prescribed spatial paths
and the measure invariance hold with arbitrary spatial
coarse winding.

At each finite transverse section, the kernels of the
crossed factors are bounded and continuous, and the
integrands defining the boundary gauge averages are
strictly positive. Thus the resulting quotient kernel is
continuous, strictly positive and trace class. Its
nonzero eigenfunctions lie in the projected range. The
Perron eigenfunction has a positive minimum at each
fixed section and \(\beta\). The proof requires no uniform
lower estimate for that minimum as the section grows.

### Arbitrary endpoint conditions and full-plane support

Fix a coarse time period greater than \(4k\) and keep one
stationary center for that periodic realization. Let \(D\)
consist of the free variables of the open slab between
the even endpoint planes at \(-k,k\), excluding their
spatial free plane coordinates. The rooted action in \(D\)
agrees with the exact conditional action of those slabs.
Away from the endpoint planes its plaquettes are
unchanged by what is fixed in the outer complementary
slabs. Conditioning first on the full exterior \(D^c\)
and then forgetting everything except the endpoints is
valid.

Choose the central slab \(Q\) so both its interaction
walls lie at time distance of order \(k\) from the center
and from \(D^c\). The stationary center and curvature
bound are those of R516 for the full periodic fiber.
For each link of \(Q\cup\partial Q\), its fixed-radius
neighborhood required by the R524 threshold tail fits
in \(D\) for all sufficiently large \(k\). The bound
holds for every pair of endpoint values because it holds
for every exterior of \(D\), and these tail bounds can be
averaged before applying the union bound. The number of
links in \(Q\cup\partial Q\) is \(O(V(k+1))\), and the
number of links in either interaction wall is \(O(V)\).
Periodic transverse seams do not affect these counts.

Given the exterior of \(Q\), restricting the interior
to the small log balls has TV cost exactly the conditional
mass discarded. The expectation of that mass is the
ordinary good-event error from R524. On the event of a
bad exterior boundary, charge its probability directly.
Thus the total TV cost is at most \(CV(k+1)e^{-a\beta}\)
uniformly over endpoints.

For the remaining comparison, take any bounded central
plane test \(f\) with \(|f|\le1\). Inside the restricted
\(Q\)-law, its conditional mean with the central plane
integrated depends only on its interaction neighbors.
Each derivative of this mean is bounded by \(C\beta\)
by the covariance identity with a bounded local score.
There are \(O(V)\) such coordinates, so its Euclidean
Lipschitz norm is \(O(\beta\sqrt V)\). The interpolated
exterior score is a sum of the boundary log vectors
times the local energy derivatives. Each interior
derivative of this score receives \(O(1)\) terms by
bounded incidence, so its norm is \(O(\sqrt V)\).
Its support is an inner wall of \(Q\), separated from
the support of the central conditional mean by \(ck\).
Since it is measurable outside the central plane, its
covariance with \(f\) equals its covariance with that
conditional mean. R501's covariance estimate contributes
\(C V e^{-ck}\), and differentiation of the Gibbs density
adds one factor \(\beta\). The resulting common-law TV
comparison has precisely the two terms of R533 (3).

### What removes the floor

For the normalized ground-state Markov kernel, the
central conditional law given \(x,y\) has density in \(z\)
proportional to \(K^k(x,z)K^k(z,y)\). All ground-state
factors telescope. In the exact periodic trace
representation the complementary segment contributes
only \(K^{M-2k}(y,x)\), which is independent of \(z\)
and cancels on conditioning. Thus the two bridge
expressions agree. The chosen period can remain fixed
in this comparison. Independence of the stationary center
across different periods is unnecessary.

Integrating the common-law approximation over the far
endpoint drawn from the forward Markov kernel makes
each \(k\)-step row at most \(\delta\) from the same law.
The row diameter is at most \(2\delta\), so the
oscillation operator norm is at most \(2\delta\). For a
nonvacuum eigenfunction \(h\) of \(K\), the ratio
\(h/\psi_0\) is bounded on the compact quotient and is a
nonconstant eigenfunction of the Markov kernel. This
implies the \(k\)-th power spectral bound. The argument
also works from an almost-everywhere bridge version,
using the essential row diameter and oscillation. Set
\(k=\lceil A\beta\rceil\) and use \(\log V\le\theta\beta\)
as in R533 to get \(2\delta<1\) and the stated uniform
per-step exponent. Iterating the resulting operator
bound removes the fixed-\(\beta\) distance floor at
each allowed section. The comparison pays for \(V\)
in its entirety and gives no fixed-\(\beta\) infinite
transverse-volume conclusion or ordinary Wilson gap.

## R532. Determinant frames and periodic localization

### The centered frame is essential

At a real solution \(U^*\), define \(D\) by the second
derivative of the action with increments
\(U_e=\exp(v_e)U_e^*\) in orthonormal imaginary quaternion
generators. Right increments yield an orthogonally
conjugate matrix. The restricted operator \(D_Q\) uses
exactly the same convention at its own restricted
solution, with the exterior at the copied lift. At a
stationary point these are Hessians in product Haar
tangent frames.

If instead one differentiates twice in the old copied
log variables at \(y^*\), the matrix is \(S^{\mathsf T}DS\)
for the block diagonal differential \(S\) of the copied
coordinate map into the centered tangent frames. It is
a distinct determinant. For example with one link let
\(H(U)=1-\tau(Ue^{-rE})\). The centered Hessian at
\(U^*=e^{rE}\) is identity. In log coordinates at the
identity its Hessian at \(rE\) has determinant
\((\sin r/r)^4\), as the exponential has one radial
singular value 1 and two transverse singular values
\(\sin r/r\). In that chart the Haar density includes
the factor \((\sin r/r)^2\), which cancels the extra
determinant in the Gaussian integral. The R532 choice
of fresh centered frames keeps the intended determinant
without this change-of-coordinates factor.

### Holomorphic continuation and comparison on a patch

On \(SU(2)\) the trace is real. The holomorphic Wilson word
uses its ordinary half-trace on \(SL(2,\mathbb C)\). Inverse
letters continue as inverses. With fixed imaginary
quaternion generators the centered derivative of this
holomorphic action provides the complex matrix entries.
A reference short word has unitary factors at the real
base point. Small complex logarithms in the sup norm
keep every factor and inverse in a uniformly bounded
region. Each local derivative is therefore uniformly
bounded and each block row and column contains a
bounded number of terms. This directly gives the
complex perturbative bound in the sup and Euclidean
operator norms without invoking a norm proportional to
the number of coarse links.

For the localized Newton solve the real reference
principal submatrix has a uniform spectral floor and
the finite-range Neumann inverse. Use this fixed real
inverse as preconditioner at the complex base
neighborhood. The sup ball contraction persists with
uniform polydisk radius, and its holomorphic iterates
converge uniformly there. The difference equation
between local and whole centers uses the averaged
inside Hessian on their straight log segment. Only
an exterior layer of fixed thickness contributes to
its right side, because the gradients are finite
range. The matrix is a small operator-norm perturbation
of the real positive reference submatrix. Its inverse
has exponential block decay by the same finite-range
Neumann expansion. Summing those entries over the
exterior layer is bounded by the geometric distance
tail even on narrow or rectangular periodic tori.
This proves the desired interior comparison independent
of the boundary size.

### Local invariant terms and saturation

At real gauge transformations the copied lift is
covariant and each free log is conjugated by the gauge
at its source coarse root, for the convention of left
increments. Zero exterior corresponds to the copied
lift and is preserved. The stationary centers
transform by uniqueness. Each centered Hessian
therefore transforms by blockwise orthogonal
conjugation, leaving each diagonal block trace
invariant. The action support of the patch equations
makes these traces functions of the stated finite
thickening of the patch, on the small-curvature
domain.

In both log matrix series, any contributing path of
length \(n\) started at \(e\) stays within graph radius
\(O(n)\) in the periodic graph. When this is below
\(r/2\), the compressed calculation has the same
diagonal block and the local versus full coefficient
error is controlled by the exponential center
comparison. The compression inherits the uniform
operator norm bound \(\theta<1\) for the rescaled
matrix. The remaining powers form the geometric
log-series tail. These arguments are uniform on the
complex polydisk and apply across all torus seams.

The differences between consecutive radii telescope
exactly, because at finite volume the balls
eventually saturate and then each patch uses the
whole stationary center. For that terminal radius,
the sum of all diagonal block traces is the exact
real log determinant. Cauchy estimates of the
holomorphic differences along two sup-bounded coarse
log directions keep the exponential radius decay.
For a fixed coarse link the number of centers whose
supports contain it is at most polynomial in the
radius, including saturated tori, which gives the
local summability. The classical plaquette terms work
with the same center comparison and finite supports.
The proof controls these two local contributions
and leaves the full induced-action remainder open.

## Not done / not checked

Neither paper argument was kernel-checked or reviewed here
by a different model family. No measurements were needed.
R533 concerns a fixed-coarse conditional transfer, while
R532 concerns two separate contributions to one blocking
step.
