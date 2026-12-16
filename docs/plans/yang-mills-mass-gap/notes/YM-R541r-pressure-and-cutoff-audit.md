# YM-R541r. Audit of the chart pressure and both cutoff corrections

## Result

R541 at `11004177` retains its \(\beta^{-1}\) factor through two coarse derivatives and the comparison between full and confined stationary centers.
R542 at `a9b5d3d3` gives exponentially small local derivatives of the normalized Gaussian cutoff factor.
R543 at `ad7d4951` passes for uniformly small-curvature backgrounds on the stated transverse sections.
Its reset argument applies uniformly to partial cutoffs. The time Hessian bound uses all transverse sites, with the section restriction absorbing that cost.
The three estimates combine with the signs \(+J_{\rm Gaussian}-J_{\rm Wilson}\) in the negative log partition function.

## Labels

**Checked, conditional.** Independent same-family paper audit under the stated pinned inputs.
The Wilson chart-removal terms are local only in time across the entire section.

## Evidence

Read the following pinned notes with `git show <pin>:<path>`.

- `mathphysics@11004177:docs/plans/yang-mills-mass-gap/notes/YM-R541-local-convex-pressure-remainder.md`.
- `mathphysics@a9b5d3d3:docs/plans/yang-mills-mass-gap/notes/YM-R542-local-gaussian-chart-removal.md`.
- `mathphysics@ad7d4951:docs/plans/yang-mills-mass-gap/notes/YM-R543-wilson-chart-removal-in-time.md`.
- `mathphysics@4680c708:docs/plans/yang-mills-mass-gap/notes/YM-R532-local-determinant-potentials.md`, Section 1 for the confined center.
- `mathphysics@c8838709:docs/plans/yang-mills-mass-gap/notes/YM-R538-maximal-correlation-in-convex-fiber.md` and its audit at `2d3baeb1`.
- `mathphysics@db10a0f0:docs/plans/yang-mills-mass-gap/notes/YM-R516-small-curvature-saddle.md`, Sections 2–3.
- `mathphysics@742fc687:docs/plans/yang-mills-mass-gap/notes/YM-R518-conditional-local-surgery.md`, Sections 2–3, and `mathphysics@04a2a62f:docs/plans/yang-mills-mass-gap/notes/YM-R524-conditional-boundary-influence.md`, Section 1.
- `mathphysics@afc408a4:docs/plans/yang-mills-mass-gap/notes/YM-R533-hard-fiber-transfer-gap.md`, full-plane bridge estimate. The inhomogeneous version is `4812f7db`, audited at `4d526c70`.

### 1. R541 centered power counting and patch replacements

Use \(F=-\log Z\) and incorporate the constant \(j(0)\) on every free link in the harmonic chart pressure.
The residual Haar potential is \(-\log(j(y)/j(0))=O(|y|^2)\).
In centered Haar frames the product balls and that factor are fixed as \(W\) varies.
For each plaquette subtract its own constant and linear Taylor terms.
The sum of linear terms is identically zero on the stationary branch.
Put the sum of quadratic terms in \(\frac{\beta}{2}y^{\mathsf T}D(W)y\), and subtract the local quadratic term from each anchored remainder.
These subtractions are identities at each \(W\), so their differentiated versions remain identities.

On the fixed small product balls the centered Wilson and harmonic energies, their interpolation, and the cut and confined interpolations have uniformly bounded local Hessians, a uniform positive floor, and zero gradient at zero.
Dividing the total potential by \(\beta\) makes its local Hessian bounds uniform. One can use Lebesgue base on the balls and include the residual log Haar density in this potential.
The R518/R530 ratio proof then applies with lower integration balls of radius \(\beta^{-1/2}\), upper integration over Euclidean space, and the same first-good-shell comparison.
In particular all fixed moments of \(\sqrt\beta y_e\) are uniform.
The moment input requires this centered normalization argument even though the small-chart Hessian also provides Poincaré.

For each fixed finite local support, local Taylor orders therefore give the following orders in every fixed \(L^q\) norm.

- \(\beta H_{3,p}\) and \(B_p\) are \(O(\beta^{-1/2})\).
- \(\beta H_{\ge4,p}\) and the residual Haar term are \(O(\beta^{-1})\).
- Every local score from the first two coarse derivatives of the potential is \(O(1)\), as it is a \(\beta\)-scaled term of at least quadratic order. The same applies to cut and recentering scores with the coefficient bounds given below.

The first two coarse derivatives of the test marks retain their original orders since the Taylor subtractions commute with those derivatives in the fixed centered domain.
The even harmonic chart has zero mean for each cubic. Differentiating the negative log normalization in the interpolation parameter and integrating each cubic mean from zero gives R541 (2).

For fixed \(m\) marks, their anchor diameter is at most \(m-1\) times the longest edge of a minimum spanning tree of the anchors.
Deleting that edge separates the two groups by at least its length.
R538 and Hölder bound the error of factoring each mixed moment across the split by \(C_m e^{-c_mD}\prod_i\|G_i\|_{2m}\), allowing a fixed support thickening.
The factored cumulant vanishes because it is the cumulant for independent groups.
A derivative of a normalized cumulant differentiates each test in turn and inserts the potential derivative once with a minus sign.
This identity follows by using one formal parameter for each test and differentiating the generating polynomial through the required order.
A second derivative also introduces the second potential derivative or two first-order scores.
Thus each anchored cumulant includes either one \(O(\beta^{-1})\) mark or both \(O(\beta^{-1/2})\) marks of the cubic correction.
No inserted coarse score changes that factor.

In cutting \(Q\) away from its exterior, each mixed removed term vanishes when either side of the cut is zero.
The interpolation score is therefore quadratic or higher at zero, supported near the cut, and is \(O(1)\) locally in scaled moments.
Keeping the pair anchor within \(r/3\) gives separation of order \(r\) to the cut. Use a fixed patch thickening to contain the supports at small radii.
Summing score and omitted pair anchors uses the polynomial ball bound and a fraction of the exponential in the cumulant diameter.

For the confined comparison apply R532 (1) in the common uniform complex coarse polydisk.
Group word derivatives with respect to the fine increments are locally bounded, so the coefficient and fine Taylor jet differences are \(O(e^{-c d(p,Q^c)})\) for a term at \(p\), with bounded distances absorbed in the constant.
Taylor subtraction to the corresponding order is carried out at each model's own center in its own fresh Haar logs, with the vector variables then identified.
Cauchy in two sup-bounded coarse directions, and Taylor's remainder in the finitely many fine variables, preserve both that small coefficient and the quadratic, cubic, or quartic order being compared.
The residual Haar correction is identical.
Consequently the interpolation between the two positive centered potentials uses a score of order \(O(e^{-c d(p,Q^c)})\) in scaled moments.
Terms near the anchor pay this coefficient factor and terms far away pay the cumulant diameter.
Test-mark differences have the same Taylor orders by the same comparison.
This proves the claimed two-derivative \(\beta^{-1}e^{-cr}\) error and the exact radius telescope at saturation.

### 2. R542 rare Gaussian score localization

In the deterministic cutoff order, every predecessor restriction is a product of centered balls, with no restriction at the tested link.
The tilted Gaussian remains strongly log-concave on this convex domain. Its scalar variance for any unit coordinate direction is bounded by \((m\beta)^{-1}\), for every real tilt.
Evenness gives zero mean at zero tilt. Integrating the variance bound for the log moment generating function gives a Gaussian tail.
The three-coordinate union bound at threshold \(r_0/\sqrt3\) yields \(6e^{-m\beta r_0^2/6}\), uniformly for the comparison precision matrices.
It gives uniform scaled local moments as well.

The bad mark has \(L^q\) norm \(p_e^{1/q}\) in each partially restricted measure.
The precision derivatives are \(\beta\) times quadratic terms and have \(O(1)\) scaled moments.
The mixed-wall R538 proof applies since restricted coordinates receive only diagonal convex walls and quadratic positivity is unchanged.
The derivative cumulants therefore pay both their exponential separation and the \(L^q\) rarity factor.
At the cut the added mark is at the boundary of the patch. At confined precision replacement its coefficient carries the exponential distance to that boundary, as in R541.
Computing all normalization ratios with the same predecessor sets until the cut makes the outside factors cancel after disconnecting.
The decomposition of \(-\log\gamma(\text{all good})\) follows from the conditional product identity.
Composition with \(-\log(1-p_e)\) is uniformly smooth once \(p_e<1/2\), so it preserves the one- and two-derivative difference bounds.

### 3. R543 partial cutoffs, arbitrary exterior, and time locality

For any deterministic partial cutoff, the lower normalization balls in R518 are inside the allowed domains when \(\beta^{-1/2}\le r_0\).
The upper numerator can still integrate over all Euclidean space using a uniform Haar bound.
One must retain the same arbitrary exterior on both sides of the normalization comparison.
The first-good-shell proof is then unchanged.
At fixed bad threshold \(r_0\), failure of the first \(j\) possible cuts forces squared norm at least \((1+\eta)^j r_0^2|S|\). The absolute cap is \(C(1+j)^d|S|\) inside the corresponding neighborhood.
Thus the first good shell is within a fixed number of steps whenever that neighborhood fits the integrated region.
A point adjacent to an arbitrary fixed boundary generally has no such bound. For instance \(H(x,z)=\tfrac12(x-z)^2+\tfrac12 z^2\) has a positive global Hessian and center zero, but conditioning on \(z=1\) forces \(x\) to concentrate at one.

For the confined stationary point, compare a variable fine field with the confined point extended by the copied exterior.
The two fine fields are in the same prescribed fiber and agree on the exterior.
The comparator's fine plaquettes are uniformly small by R532 and the copied-lift estimate.
The linear remainder in R516 Section 3 vanishes in the varied coordinates since the confined point is stationary on \(Q\).
This gives the uniform global quadratic excess on those variables. Global stationarity of the extended comparator in the exterior is unnecessary.
The cut model inherits quadratic excess by summing the two restrictions to zero exterior. Its near-zero Hessian is the direct sum of principal blocks.
Convex interpolation of these already centered potentials preserves the two-sided quadratic comparison, the near-zero Hessian floor, and the finite-range mixed derivative bounds.
The reset proof therefore applies throughout the interpolations, including when the starting domains are only partially cut.

Form time layers with thickness at least the interaction range and at most a fixed constant. Absorb any short final layer into its neighbor, and treat circles shorter than a layer bound by the trivial estimate.
At fixed \(W\), the centered potential is local in the fine variables and the layer densities are positive on the interiors of their allowed domains.
For a \(2k\)-window, place the central comparison slab and its walls sufficiently inside the endpoint layers for the fixed-threshold bound.
Union cost for the interior and walls is \(CV(k+1)e^{-a\beta}\).
Charge this cost before restricting to the all-good conditional chart.
Inside that chart, the bounded-layer conditional mean has Euclidean Lipschitz bound \(C\beta\sqrt V\), and the spatially extensive boundary interpolation score for the energy has Lipschitz bound \(C\sqrt V\).
R501 gives \(C\beta V e^{-ck}\) for the chart comparison after differentiating the density.
The conditional midpoint estimate is uniform in its two endpoint values, including those outside the small balls, and in the original partial cutoff order.

For the groups of bounded time-band marks, condition on the full layers occupied by the first group.
The gaps are independent bridges. In each gap compare the far group jointly by changing one endpoint while holding the other fixed.
A row contraction before the earliest far mark bounds the effect from the left on the entire vector of far marks, because the subsequent transition kernels with that terminal condition agree.
Use the latest far mark in reverse for the other endpoint.
Sum over the bounded number of gaps. This uses both arcs when the time domain is a circle, and the analogous two ends of an interval in a confined comparison.

With \(k=\lceil A\beta\rceil\) and a sufficiently small section exponent, the row diameter is exponentially small in \(\beta\).
The resulting distance bound for a cumulant of fixed order \(m\) is \(C\beta^{m-1}e^{-c(D-C_0\beta)_+}\).
The moment expansion also gives \(C\beta^{m-1}e^{-a\beta}\) directly, because one factor in every term contains the bad indicator.
For \(0<\eta<1\) small enough that \((1-\eta)a-\eta cC_0>0\), their geometric mean is bounded by
\[
  C\beta^{m-1}\exp\bigl(-[(1-\eta)a-\eta cC_0]\beta-\eta cD\bigr).
\]
There are at most four marks in this procedure, including the bad indicator, two coarse sources, and one interpolation source.
Summing the other anchors costs at most \(CV^{m-1}\) times exponential time sums.
Shrink \(\theta\) in \(\log V\le\theta\beta\) to absorb this factor and a portion of the remaining rate to absorb the polynomial in \(\beta\).
The coefficient comparison at confined centers pays \(e^{-c\,d_{\rm time}(p,Q^c)}\) for a source at \(p\); the time cumulant pays \(e^{-c'd_{\rm time}(p,e)}\).
Their convolution keeps the exponential in the time radius, including the sums over the other score anchors.
The cutoff sets and Haar factors are fixed in the common centered log variables throughout.

If \(F_{\rm harm,full}\) includes the classical term and constant Haar factor, the identity is
\[
       F_{\rm full}
       =F_{\rm harm,full}
         +(F_{\rm chart}-F_{\rm harm,chart})
         +J_{\rm Gaussian}-J_{\rm Wilson}.
\]
The first cutoff correction is spatially local in the stated sense. The second uses whole-section time windows, and its Hessian control spends the transverse area in the beta exponent.

## Not done / not checked

No different-family review, numerical measurement, or formal verification.
These statements concern one hard straight-path step on the specified small-curvature backgrounds.
Uniform spatial locality of the unrestricted Wilson correction, multiscale stability of the actual induced action, and the ordinary physical infrared estimate remain open.
