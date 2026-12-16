# YM-R542. Local removal of the harmonic chart cutoff

Use the positive constrained Hessian \(D(W)\) of R516 on the
small-curvature straight Wilson fiber, in centered unit Haar
frames. Let \(\gamma_W\) be the Gaussian on the full free
Euclidean space, with covariance \((\beta D(W))^{-1}\).
For a fixed product-ball radius \(r_0>0\), set
\[
    J_\beta(W)=-\log\gamma_W\{|y_e|\le r_0\text{ for every }e\}.
\]
Using R532 and R538, this Gaussian cutoff contribution has
an exact local invariant decomposition with local coarse Hessian
norms at most \(C e^{-b\beta-cr}\), with support radius \(r\)
up to fixed thickening. The constants are independent of the
volume and coarse holonomies. This concerns the harmonic
Gaussian, including its normalization.

## 1. Factor the cutoff probability into single-site ratios

Order the free links by any fixed deterministic order. For
each \(e\), let \(S_e\) be its predecessors and let \(p_e(W)\)
be the probability of \(|y_e|>r_0\) for the Gaussian conditioned
on the balls at \(S_e\). Then exactly
\[
                        J_\beta=-\sum_e\log(1-p_e).
\]
The order changes the local terms, not their sum. Each
intermediate restriction is a product of centered balls
and unrestricted coordinates. It is a convex domain and
the measure is even under \(y\mapsto-y\). For any unit
coordinate direction \(u\), its scalar mean at zero tilt
vanishes. At any real tilt the variance is at most
\(1/(m\beta)\) by conditional Gaussian convexity. Integrating
the second derivative of the log moment generating function
twice gives a sub-Gaussian bound. In particular
\[
                  p_e(W)\le 6e^{-m\beta r_0^2/6}.
\]
The same reasoning holds for local Dirichlet quadratic
forms, direct cuts and convex interpolations of these
positive matrices. The moments of any fixed product of
\(\sqrt\beta y_e\) are uniformly bounded in these measures.
Thus even in the partially restricted models a fixed
\(L^l\) norm of the bad indicator is exponentially small
in beta.

## 2. Localize the rare normalized ratios and their Hessians

The R538 maximal correlation proof applies to these mixed
Gaussian domains: the walls at the constrained blocks are
diagonal convex walls and unrestricted blocks require no
walls. The range and spectral floor come from \(D(W)\) or
the corresponding positive interpolated matrix. The
anchored cumulant estimate of R541 follows here as well.
Each direction derivative of the quadratic form in
\(W\) is a sum of finite-range score terms with bounded
moments, since a term is \(\beta\) times a quadratic
product and the centered Hessian jets have bounded
coefficients. Consequently \(p_e\) and its first two
directional derivatives are \(O(e^{-b\beta})\),
uniformly in the order and in sup-unit directions.
Differentiating a normalized probability inserts the
quadratic scores into a cumulant with the bad indicator,
so the exponential rarity factor is retained.

Take a radius-\(r\) patch \(Q\) about \(e\). First cut
the original Gaussian precision to the direct sum of
its two principal blocks inside and outside \(Q\),
interpolating linearly between the matrices. The
interpolation score lives on the interaction boundary.
Keep the same product restrictions at every step.
The resulting variation of \(p_e\) and its first two
directional \(W\)-derivatives is
\(O(e^{-b\beta-cr})\) by the anchored cumulant bound:
one mark is at \(e\), another at a boundary of \(Q\),
and the bad mark always carries a small \(L^l\) norm.
Summing the finitely many extra score anchors and the
boundary layer fits in the exponential.

Next replace the \(Q\) principal block at the global center
by the local Dirichlet Hessian \(D_Q\) at the confined
center of R532. Both operators have the positive floor.
The difference in a local coefficient and its first two
coarse derivatives is exponentially small in distance
to \(Q^c\), by the uniform local comparison of R532.
Interpolating this replacement yields the same error
\(O(e^{-b\beta-cr})\): terms near \(e\) carry the
coefficient smallness and terms near the boundary carry
the covariance smallness. The sum uses exponential
convolution, and every anchored cumulant contains the
rare indicator. The local \(p_{e,r}\) now uses only \(W\)
in a fixed thickening of the patch, with predecessor
restrictions \(S_e\cap Q\).

For \(\beta\) large, all these probabilities are less
than \(1/2\). Composing with \(-\log(1-p)\) preserves
the smallness of the differences and their first two
derivatives. Difference consecutive radii and use the
full Gaussian when the patch saturates. This gives the
local telescope, invariant under coarse gauges since
the Haar frames transform by block rotations and each
ball or unrestricted domain is invariant under these.
Any fixed support polynomial times a sufficiently small
exponential radius weight is summable.

## Consequence for R541

The harmonic chart pressure in R541 equals the full Gaussian
pressure with its classical value and constant Haar factor,
plus \(J_\beta\) as above. Therefore the exact convex-chart
Wilson pressure minus its classical value and full one-loop
determinant has a local invariant remainder with the
\(O(\beta^{-1})\) weighted coarse Hessian bound in R541.
Removing the *Wilson* chart is a separate problem: the
quadratic measure used here stays convex under all partial
cutoffs and interpolations. No such convexity statement is
made outside the small Wilson chart. The complete scale defect
and infrared gap remain open. Independent review is pending.
