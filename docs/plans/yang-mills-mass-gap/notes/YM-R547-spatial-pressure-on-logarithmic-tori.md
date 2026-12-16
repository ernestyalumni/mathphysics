# YM-R547. Spatial pressure locality on logarithmically tuned tori

Use the straight Wilson fiber at uniformly small coarse curvature.
Assume the centered and confined energies of R516/R532, the
partial-cutoff comparison of R543, and the annular comparison
of R546. Let \(N_f\) be the number of free links and \(L_{\min}\)
the shortest side. Fix \(\log N_f\le B\beta\) and take a cap
\(r_*=\min(\lfloor e^{\theta\beta}\rfloor,\lfloor L_{\min}/C_0\rfloor)\)
with the annular parameters. In the regime where \(r_*\) grows
exponentially in \(\beta\), the exact Wilson chart removal has
local Hessian norms \(Ce^{-b\beta-cr}\) through radius \(r_*\),
with an exact global residual whose absolute Hessian row sums
are at most \(CN_f^K e^{-b\beta-cr_*}\).

## Capped mixing under partial cutoffs

The partial cutoffs, action cuts, and confined-centered
interpolations in R543 have centered global excess, finite
range, bounded local derivatives and a common small-chart
floor. These are the deterministic energy inputs to the radial
bridge of R546. No bad coarse window is charged when those
inputs hold throughout. For a union of a fixed number of test
supports use distance to that union to define layers. The
layer count is \(O((1+R)^{d-1})\) for radius \(R\), by summing
over the finitely many centers, including after clipping to
a Dirichlet region. Layers may be disconnected. Finite range
still gives positive kernels with a common inner core weight.
The annular midpoint estimates depend only on the support
counts and the stationary and local convex bounds.

Compose the good windows out to the smaller of half the
distance \(D\) to the exterior tests and \(r_*\). The resulting
covariance bound for bounded groups has distance factor
\(C e^{-c(\min(D,r_*)-C_1\beta)_+}\). This holds for the
partially constrained and interpolated models as well.
The bound is capped and is not infinite-volume mixing at
fixed \(\beta\).

## Normalization and local approximation

Use the ordered single-link bad probabilities \(p_e\) of
R543. Their rare indicator moments retain \(e^{-b\beta}\)
under each partial cutoff by the local reset. A joint
cumulant involving one such indicator and a fixed number of
bounded local scores has that small factor by its moment
polynomial. Alternatively use the capped covariance estimate
across the longest edge of a minimum spanning tree of the
anchor supports, as in R541. A geometric mean with sufficiently
small weight of this second bound absorbs its initial length
of order \(\beta\). The result for \(m\) anchors is
\(C_m\beta^{m-1}e^{-b'\beta-c'\min(D,r_*)}\).
Summing extra score anchors at uncapped distances has a
geometric bound with polynomial counts. At capped distances
pay \(N_f^{m-1}\) choices against \(e^{-c' r_*}\).

Cut the action on a radius-\(r\) patch and replace the
inside centered model by the R532 confined model in its own
fixed log variables. A cut inserts boundary-local score
terms. A center replacement inserts terms with the R532
coefficient depth decay, also after two coarse derivatives.
The diagram sum pays either the coefficient smallness or
the distance from the central bad indicator. The \(p_e\)
error and its first two sup-unit coarse derivatives are
therefore bounded by
\[
            C e^{-b'\beta-cr}+C N_f^{K_1}e^{-b'\beta-cr_*}.
\]
The same holds for \(-\log(1-p_e)\) since all probabilities
are uniformly small. Difference local approximants through
radius \(r_*\) and keep the exact remainder after that
radius. If \(r_*\) grows exponentially in \(\beta\), the
retained local bound absorbs \(N_f^{K_1}\) at a reduced
exponent \(c\). Sum the exact residual over anchors.
A bound on the Hessian in sup-unit log directions bounds
absolute rows by testing a single coordinate against a
sign direction. This gives the stated residual estimate.
The patch potentials are gauge invariant by the confined
center, fixed zero copied exterior and rooted chart covariance.

Combined with R541 and R542 this is a candidate spatial
comparison of the exact small-curvature one-step pressure
to its classical and determinant contributions. It retains
a finite-torus global error, pays for the small-curvature
background, and does not prove the nonflat relative scale
defect or stability of repeated blocking. Independent
proof review is pending.
