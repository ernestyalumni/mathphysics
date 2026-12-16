# YM-R541. Local Hessians of the exact convex-chart pressure remainder

Use the one-step straight SU(2) Wilson fiber at sufficiently small
coarse curvature, centered at the stationary field of R516. Restrict
its principal logs to the same small fixed product balls as in
R501. Let \(F_{\rm chart}\) be the exact pressure on this chart
and \(F_{\rm harm,chart}\) the classical value plus the pressure
of the Gaussian with Hessian \(D(W)\) on those same balls, with
constant Haar density. Under R532 and R538 the difference has a
candidate local invariant decomposition
\[
 F_{\rm chart}-F_{\rm harm,chart}=\sum_{p,r}\Psi_{p,r}(W),\qquad
              \|\nabla^2\Psi_{p,r}\|\le C\beta^{-1}e^{-cr}.       \tag{1}
\]
The support radius is \(r\) up to a fixed thickening, and the
constants are independent of volume and coarse holonomy.

## The parity identity keeps the small factor local

Interpolate the centered potentials
\(V_s=\frac{\beta}{2}\langle y,Dy\rangle+sB\).
Each plaquette remainder in \(B\) subtracts its own constant,
linear and quadratic terms, the total linear term vanishing
by stationarity. Include the exact log Haar correction in \(B\).
Write \(B_p=C_p+E_p\), where \(C_p=\beta H_{3,p}\) is the
homogeneous cubic and \(E_p\) is the rest. Haar anchors have
\(C_p=0\). The \(s=0\) chart and law are even, so individual cubic
means vanish there. Twice using differentiation of a normalized
integral gives the exact anchored formula
\[
 F_{\rm chart}-F_{\rm harm,chart}
  =\sum_p\int_0^1\!\left[\langle E_p\rangle_s
       -\int_0^s\sum_q\operatorname{Cov}_u(C_p,B_q)\,du\right]ds .
                                                                    \tag{2}
\]
All these interpolations have a common convexity floor of order
\(\beta\), finite range and stationary zero. The R530
normalization-ball argument also works on this product chart once
\(\beta^{-1/2}\le r_0\), so the moments of every \(\sqrt\beta y_e\)
are uniform. The local scaled moments of \(C_p,B_p\) are
\(O(\beta^{-1/2})\), and those of \(E_p\) are \(O(\beta^{-1})\).
The same holds for their first two coarse log derivatives in
directions of sup norm at most one. This follows from the finite
Taylor subtractions and uniform derivatives of the stationary field
in R532. Each local coarse derivative of \(V_s\) starts
quadratically in \(y\) and hence has moments \(O(1)\).

## Anchoring and localization

For any fixed number \(m\ge2\) of local tests \(G_i\),
R538 bounds their cumulant by
\(C_m e^{-c_m D}\prod_i\|G_i\|_{2m}\), where \(D\) is
the diameter of their anchors. Cut a longest edge of a
minimum spanning tree. Across the cut the two clusters are
separated by at least \(D/(m-1)\) minus the bounded support
diameters. In the cumulant polynomial replace mixed moments by
the factored moments, using the maximal correlation bound on
products and Hölder for each replacement. The factored
cumulant is zero. This proves the bound, using the trivial
moment bound for nearby anchors. Differentiating a cumulant
in \(W\) differentiates its marks and inserts one additional
score mark from \(\partial_W V_s\). Thus each of the first two
coarse derivatives of (2) is again an anchored sum of finitely
many types of cumulants, with the same \(O(\beta^{-1})\)
product of small factors and no volume cost from the scores.

Approximate an anchored term \(p\) on a ball \(Q\) of
radius \(r\), keeping pair anchors in a neighborhood of radius
\(r/3\) until saturation. Omitting the other pair anchors
costs \(O(\beta^{-1}e^{-cr})\) including two derivatives.
Cut the interaction across \(Q\) by a convex interpolation
from \(V_s\) to \(V_s(y_Q,0)+V_s(0,y_{Q^c})\); the zero
constant is harmless. The latter uses principal Hessian
blocks, so the two endpoints and their interpolation have
the same convexity floor and centered moment bounds.
The interpolation score is a sum of boundary terms of
order-one scaled moments, by local quadratic subtraction.
Applying the anchored cumulant bounds with this extra mark
pays the distance to the boundary, with the small factor
unchanged. Two \(W\)-derivatives add only finitely many more
order-one score factors.

The inside of this cut model still uses the global saddle.
Replace it by the local Dirichlet saddle of R532, in the
respective centered logs. The corresponding local coefficients
including their first two \(W\)-derivatives differ by at most
\(Ce^{-c d(p',Q^c)}\) at anchor \(p'\), with the same
scaled-moment order as the original mark. This is (1) of R532
and the uniform complex comparison for the coefficients,
followed by Cauchy estimates. The two centered potentials
and their convex combination retain stationary zero and
the convexity and moment bounds. Interpolate once more.
A changed coefficient near the anchor is exponentially small
and a changed coefficient near the boundary pays the separation
in the inserted cumulant. This gives the same
\(O(\beta^{-1}e^{-cr})\) error for the anchored density and
its first two directional \(W\)-derivatives, including changes
to its own test insertions. Only the finite-local dependence
on the *fine variables* is used for the cumulant estimates;
dependence of the coefficients on \(W\) is controlled by the
stationary comparison.

The resulting local anchored density is invariant under
coarse gauges by covariance of the confined center, the
zero exterior and the product of balls in Haar frames.
Difference consecutive radii and use the full expression
with all pair anchors at saturation. This is an exact
telescope. The uniform estimates on the two coarse
derivatives of the differences give (1). All fixed polynomial
support factors are summable with a sufficiently small
exponential radius weight.

## Scope

This is the normalized non-Gaussian contribution of the actual
integral on the convex chart, compared with the Gaussian on
the same chart. Removing either cutoff with a matching local
Hessian bound is a separate step, as is the scale comparison
for the determinant itself. The bound does not address
the nonperturbative large-field pressure or prove the
whole-tower comparison of
[One Cube Estimate, v7, Corollary 663](https://hexagonmath.org/2610.00341v7).
Local effective-action methods have precedent in
[Bałaban's RG II](https://doi.org/10.1007/BF01239022).
Independent review is pending.
