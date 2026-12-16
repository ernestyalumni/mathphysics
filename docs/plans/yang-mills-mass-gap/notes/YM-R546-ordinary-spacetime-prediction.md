# YM-R546. Ordinary local coarse prediction through annular bridges

Use the ordinary untwisted SU(2) Wilson law, its exact straight
factor-two observations \(W\), and the uniform ordinary joint
coarse curvature input R509 (4). Use the relative saddle
comparison of R516 and the local reset and convex chart
comparison of R524/R533. For a bounded mark \(f\) on a fixed
local fine stencil, let \(F_R(W)\) be its ordinary conditional
mean given the coarse observations in a box of radius \(R\),
with a fixed-thickness enlargement. The fine shape to be used
below is the centered box of radius \(R\), in the local lifted
cell coordinates. Require the box and its enlargement to fit
in the torus without wrapping around itself. Use the common
rooted tree gauge for free variables.

There are constants \(g,C,C_0,\theta>0\) such that at large
\(\beta\), for \(\log(1+R)\le\theta\beta\),
\[
 \left\|\mathbb E\left[f-F_R(W)\mid
                       W,\ \text{free variables outside the box}\right]
     \right\|_{L^1(\nu)}
             \le C\|f\|_\infty e^{-g(R-C_0\beta)_+}.             \tag{1}
\]
The fine support of \(f\) lies in a fixed central neighborhood.
The constants are independent of the total transverse size.
The proof candidate pays for the radius of a local spacetime
box, rather than for an entire transverse section as in R535.

## 1. Localized saddle and arbitrary annular exterior

This is the localization needed from R516. Let \(I\) be any
set of fine free variables in a local lifted brick, including
an annulus with a hole. Fix all exterior free variables at
the copied lift. Assume the coarse plaquettes are small on
a fixed thickening of \(I\). The stencil list includes the
relative path faces, including fixed spectator faces whose
conjugators move, and every action plaquette with a variable
link, including those crossing a wall. The reference fine
plaquettes in that list are small. Smallness of coarse plaquettes
in the hole or beyond that thickening is not required.

The R516 relative link-to-plaquette comparison only sums
the fixed words for displaced free links. For an \(I\)-link,
each word and its conjugators stay within bounded distance
of the link. Contributions from exterior displacements
are zero for the comparison of two fields with the same
exterior. Thus a small-curvature comparator on the thickened
\(I\) gives the relative chordal lower bound on displacements
inside \(I\). At the copied reference this gives the uniform
relative Hessian lower bound, and the actual Hessian differs
by small reference plaquette curvature on the action stencils.
The reference gradient on \(I\) is small. The local,
finite-range positive reference Hessian inverse and Newton
argument of R516 produce a uniformly nearby constrained
stationary field. Its comparator plaquettes in the same
thickening are small. The Taylor subtraction of R516 §3
requires stationarity only for the displaced variables in
\(I\), since all other increments are zero. It gives the
global centered quadratic excess on \(I\) with its copied
exterior. The constants do not depend on the hole, shape
or size of \(I\).

Center the coordinates of \(I\) at this *artificial* stationary
field, leaving the true conditional boundary arbitrary. For
a single-site fixed-radius bad event far inside \(I\), use
the local-reset regions of R524. Resetting to the center with
the exterior at the center uses the quadratic excess just
proved. The mixed action comparison with the true exterior
has the same finite-range bounded derivatives everywhere in
the principal log products. The first-good-shell argument
for a fixed threshold uses only a fixed number of layers,
so all reset regions may be chosen within \(I\). This gives
the same \(Ce^{-b\beta}\) bound for each sufficiently interior
link, uniformly in the true fine exterior of \(I\). There
is no need to match the artificial exterior to the actual
one. In a subregion with good inside and good boundary
logs the small-chart convexity and weighted covariance
follow from the stationary Hessian on \(I\) and its
uniform local variation, as in R533.

## 2. Radial bridge

Partition the local box into concentric layers of fixed
thickness, measured by the integer sup distance of cell
coordinates from its center. Choose the thickness at least
the range of any action interaction in these coordinates.
Group also all free-link directions at each layer. At
fixed \(W\) the ordinary rooted disintegration is a product
of local Haar bases times the exponential of the action.
No term touches layers separated by an intervening layer.
It follows that conditional on the outer boundary the
sequence of whole layer variables is a one-dimensional
chain of positive kernels. Its innermost end has a fixed
core weight, determined by the same local \(W\), independent
of the exterior. This factorization concerns the conditional
probability, with no assertion of reflection positivity
for radial kernels.

Take an annular window of \(2k\) layers, with
\(k=\lceil A\beta\rceil\), and leave fixed padding of
interaction width on either side when selecting windows.
Call it good if the coarse plaquettes in the stencil
thickening of its inside are small. Apply Section 1 to its
inside \(I\), and take \(Q\) to be the central narrower
annulus. The midpoint layer \(J\) and each interaction wall
have at most \(C(1+R)^{d-1}\) free links. The good comparison
region has at most \(C(k+1)(1+R)^{d-1}\) links.
Every link in \(Q\) and its walls is far enough from the
arbitrary inner and outer endpoints for the tail in
Section 1. Paying each such link once by a union bound,
and using the central-slice smoothing argument of R533 in
the good chart, gives a common midpoint comparison law
with TV error
\[
   \delta_R\le C(1+R)^{d-1}
                  [(k+1)e^{-b\beta}+\beta e^{-c k}].             \tag{2}
\]
The support separation in that argument is at least order
\(k\) in the ambient lattice metric, because the radial
distance is Lipschitz. No property of a flat side wall
is needed. Both endpoint layer configurations can be
arbitrary.

Propagate from outside to inside. For an annular window,
first condition on its far endpoint on the inward side.
By (2) the midpoint conditional law is within \(\delta_R\)
of the same comparison law for all input and far
endpoint values. Integrating the far endpoint against
its distribution with the fixed inner core weight does
not change the bound. Thus the row TV diameter at the
midpoint is at most \(2\delta_R\), and subsequent
conditional transitions preserve that contraction.
A bad window gets coefficient one. On disjoint padded
windows the transition kernels compose at the same inner
core weight. The oscillation of the final core
expectation over all outer boundary configurations is
therefore at most \(2\|f\|_\infty \prod_j c_j\), where
\(c_j=2\delta_R\) on good windows and \(c_j=1\) on bad
windows. This uses a path from the outer boundary to
the core, not a periodic arc comparison.

## 3. Averaging the bad windows and choosing the coarse predictor

Choose the disjoint padded windows so their coarse plaquette
tests are disjoint, with a fixed gap between their
thickenings. Each window tests at most
\(C(k+1)(1+R)^{d-1}\) coarse plaquettes. The joint tail in
R509 (4), choosing one distinct witness per bad window,
then bounds the probability that \(s\) specified windows
are all bad by
\[
       \big[C(k+1)(1+R)^{d-1} e^{-b'\beta}\big]^s .
\]
No independence is assumed. Expanding the product of
\(2\delta_R+\boldsymbol1_{\rm bad}\) as in R535 pays the
bad probability and gives exponential smallness in
\(\beta\) times the number of windows. For
\(\log(1+R)\le\theta\beta\) with sufficiently small
\(\theta\), that per-window bound is \(e^{-b''\beta}\).
There are at least
\(\max(0,\lfloor(R-C_1)/(C_2(k+1))\rfloor-1)\) windows.
This gives the right hand side of (1).

For fixed local coarse observations, the core expectation
conditional on all coarse data and the free exterior
depends only on those local coarse observations and
the fine interaction boundary. In particular the radial
kernels and the inner core weight are the same for all
completions with those local observations. Its oscillation
over all possible fine exteriors is controlled by the
preceding product. The conditional mean given only the
local coarse observations is an average of these core
expectations, so it lies in their range. Integrating the
oscillation proves (1). To define the local coarse
observation list, include every coarse link in any action
term touching the box, every coarse plaquette stencil tested
by the windows, and every coarse input of the rooted mark
itself. A fixed enlargement suffices.

## 4. Consequence for native readings

If \(h\) is bounded and measurable in all \(W\) and in the
free exterior of the box, then
\(|\mathbb E[(f-F_R)h]|\) is at most the error in (1) times
\(\|h\|_\infty\). Telescope products of finitely many
separated native insertions or their reflected adjoints,
using disjoint boxes and this estimate at each insertion.
The other fine marks are outside the tested box, and the
predictions are all \(W\)-measurable.

At fixed physical periods select \(R\) of order
\(\beta+\log(1/a)\) with sufficiently large constants.
For logarithmic bare tuning the local radius condition
holds at every sufficiently fine cutoff, and the
physical buffer width tends to zero. If the native norm
bounds, including the terminal and threshold factors
in R545, grow at most polynomially in \(1/a\), the
finite-period replacement errors tend to zero. This
particular reduction does not require the whole
physical transverse section to satisfy the size
restriction of R535. It does require the supplied
ordinary curvature tail on those boxes, the exact
normalized marks, and the native cutoff followed by
outer return. The resulting coarse-only physical shell
is the missing infrared estimate. The radial
localization and its application to native marks are
pending independent proof review.
