# YM-R539. Local invariant terms beyond the one-loop determinant

Use the small-curvature straight SU(2) Wilson fiber with the
constrained stationary field of R516, the centered Haar frames
and local Dirichlet comparison of R532, and the first pressure
coefficient of R521. Put \(D=D(W)\) and \(G=D^{-1}\).
Let \(X\) be the centered Gaussian in the normal-coordinate
free variables with covariance \(G\). Write \(H_3,H_4\) for
the homogeneous cubic and quartic coefficients of the energy
at the saddle, including their Taylor factorials. Write
\(J_2=\tfrac13\sum_e |X_e|^2\) for the quadratic coefficient
of minus the log Haar factor. Then the coefficient
\[
       A_1(W)=\tfrac12\operatorname{Var}_G(H_3)
                                 -\mathbb E_G(H_4+J_2)            \tag{1}
\]
has an exact gauge-invariant local potential decomposition.
On the stated real small-curvature class the Hessian of
each term is bounded by \(C e^{-c r}\) in its local coarse
log frames, where \(r\) is the support radius up to a fixed
thickening. Each fixed higher *formal* Gaussian pressure
coefficient has the same property, with its own constants.
The higher formal statements give no uniform error bound
for truncating the exact pressure.

## 1. Centered coordinate diagrams

The terms \(H_{3,p},H_{4,p}\) in each fine plaquette action
are polynomials on the fixed nearby free variables. The
same holds on an arbitrary Dirichlet region \(Q\) at its
restricted saddle, for plaquettes whose free variables and
action support are inside \(Q\) with a fixed border.
Their coefficients have uniform sup bounds on the complex
neighborhood used in R532. Real coarse gauge changes rotate
the log increments by unitary adjoint transformations in
their own tangent frames. The corresponding Gaussian
propagator transforms by the same block rotations.
Thus every scalar Wick contraction of such tensors is
gauge invariant, also at a Dirichlet center. For complex
\(W\) the Wick expressions are their holomorphic continuations;
there is no complex Gaussian probability normalization
in the estimates.

The mean of each cubic polynomial is zero by parity.
In every Wick pairing of \(H_{3,p}H_{3,q}\) at least one
edge connects the two vertices. The propagator \(G\) is
exponentially local on the same complex neighborhood by
the Neumann series and finite range. Hence each paired term
is bounded by \(Ce^{-c d(p,q)}\). Assign half of the
cubic pairing sum with first vertex \(p\) to \(p\) itself.
Add the quartic one-vertex contraction at \(p\) and the
Haar one-vertex contraction at its own link \(e\), with
the signs in (1). The finite sums over anchors give (1)
exactly, with the ordered-pair and factor-\(1/2\) convention
unchanged. In particular, one must retain Wick pairings with
both self-contractions and a single cross-contraction.

## 2. Approximating each anchored pressure density

For an anchor choose the radius-\(r\) patch in the rooted
variables, and set all outside logs to zero at the copied
lift. Use the restricted saddle and \(G_Q=D_Q^{-1}\).
Keep other vertices only where their full local support is
inside this patch. An equivalent convention is to drop any
nonanchor vertices outside radius \(r/2\). Fix one of these
correct local conventions at all radii. At saturation use
the full-period expression; in particular a radius cutoff
must eventually include the entire period before the sequence
is declared constant.

For an any fixed Wick graph, if a vertex is outside
the radius \(r/2\) neighborhood, a path of covariance
edges and finite-range offsets joins it to the anchor.
Spend part of the propagator decay along that path and
sum the other vertices using a spanning tree.
This gives an \(O(e^{-cr})\) bound for the omitted and
outer-part contributions. The same bound holds for those
terms computed with \(G_Q\), by its uniform local estimates.
For vertices well inside the patch, (1) of R532 lets
one replace local derivatives at the confined saddle by
their full-period counterparts with exponentially small
error. The entries of \(G_Q-G\) with both ends in the inner
patch have the same small bound. For this last assertion,
use the Neumann series of Section 2 of R532 without the
factor \(1/n\): low powers stay in a region with exponentially
small Hessian difference, and the higher powers have a
uniform geometric norm tail. The number of inner vertices
and their polynomial coordinate factors can be paid by
reducing the exponent. Thus each anchored density is
approximated with exponentially small absolute error on the
complex polydisk uniformly in volume.

Take differences of consecutive local approximations at
each anchor. They are exactly gauge invariant and concisely
supported. They sum to the actual anchored density by
telescoping. Two-variable Cauchy estimates in coarse
log directions of sup norm at most one give the asserted
exponential local Hessian bounds. On the whole lattice,
the weighted sums over all centers whose supports contain
a given bond are bounded by geometric series times a
fixed polynomial. This is the same local summability as
in R532 for the determinant itself.

## 3. Formal order and relation to renormalization

At a fixed formal order in the Gaussian pressure expansion,
there are finitely many degrees and a fixed maximum number
of vertices in each graph. The logarithm of the Gaussian
exponential gives joint cumulants of local Taylor
polynomials. Expanding each cumulant in Wick pairings
cancels all pairings whose graph of vertices is disconnected:
for a given pairing, the partition formula sums over all
partitions coarser than its connected-component partition,
yielding zero unless it has one connected component.
Thus for each remaining pairing anchor one distinguished
vertex, for example the first in its fixed ordered list,
using the original coefficient of that list. The preceding
connected-graph comparison works with constants depending
on the order only. Even Haar factors are local single-link
vertices. This proves the formal localization claim.

For the actual first post-determinant coefficient the
pressure approximation is R521, with its own hypotheses
and remainder. In the induced action it carries the
explicit factor \(\beta^{-1}\), so (1) contributes
\(O(\beta^{-1})\) to any fixed exponentially weighted
local Hessian norm of this decomposition. This is the size
required of some terms in a relative scale comparison.
It does not bound the remaining part of the one-loop
coefficient, the full nonperturbative remainder, or the
uniform norm under repeated scale changes. See R517 and
[One Cube Estimate, v7, Corollary 663](https://hexagonmath.org/2610.00341v7).
The local effective-action and connected-diagram approach
has precedent in [Bałaban's renormalization group analysis](https://doi.org/10.1007/BF01239022).
This note specifies the potential construction for the
given straight-fiber expansion. Independent review is pending.
