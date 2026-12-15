# YM-R493. Uniform local Wilson fiber response at sparse nonflat data

Assume R483b and the flat-fiber moment and entropy
bounds R487 and R487b. Fix a finite set \(S\) of
coarse edges. Allow noncommuting coarse observations
\(W\) that differ from one only on \(S\). Require
\(\max_E\operatorname{dist}(W_E,1)\le\epsilon_S\) for
a sufficiently small constant depending on \(|S|\).
For a fixed-degree polynomial local mark of the
\(\sqrt\beta\)-scaled fine logarithms centered at the
constrained minimizer, its Wilson and Gaussian
expectations differ by \(O(\beta^{-1/2})\) uniformly
in the total volume. The estimate is uniform over
positions of finitely many marked links.

## 1. Centered change of measure

Let \(H_0(y)\) be the energy at flat coarse data and
\(H_W^c(y)=H_W(e^y u_W^*)-H_W(u_W^*)\), in the
same right-translated Haar log coordinates. Write
\(\Phi=H_W^c-H_0\) and
\(Q_\Phi(y)=\tfrac12 y^\mathsf T(D_W-D_0)y\).

Interpolate the sparse coarse change along short group
geodesics. The stationary derivative solves a local
Hessian equation with source supported in a bounded
neighborhood of \(S\). R483b gives uniform positivity
and an exponentially decaying inverse at every nearby
stationary field, using the same finite-range Neumann
series and the uniform Hessian bounds. Hence the sum
of linkwise changes in the moving minimizer is bounded
by \(C|S|\epsilon_S\). Plaquette derivative bounds and
vanishing of the centered linear terms yield
\[
 |\Phi(y)|+|Q_\Phi(y)|\le\sum_e a_e |y_e|^2,\qquad
 |\Phi(y)-Q_\Phi(y)|\le\sum_e a_e|y_e|^3,\qquad
 \sum_e a_e\le C|S|\epsilon_S .                         \tag{22}
\]
Here \(a_e\ge0\), uniformly in volume. Enlarge the
bound by a dimension-dependent constant to cover the
absolute sum of scalar matrix coefficients of \(Q_\Phi\).
The estimates hold throughout the product log chart
of radius \(\pi\), using the small changes in the
background plaquette derivatives.

For \(X=\sqrt\beta y\), the true and Gaussian laws at
\(W\) are the tilts of their flat laws by
\(e^{-\beta\Phi(y)}\) and \(e^{-Q_\Phi(X)}\), respectively.
For \(0\le b_e\le c_d\), independent Bernoulli selectors
with means \(b_e/c_d\) and Jensen give from R487 (18)
\[
 \mathbb E_{\nu_0} e^{\sum_e b_e|X_e|^2}
 \le\prod_e[1+(e^{C_d}-1)b_e/c_d].
                                                        \tag{23}
\]
The Gaussian version follows by the uniform covariance
spectrum and the Gaussian quadratic moment formula.
Consequently a bounded coefficient sum and sufficiently
small coefficient sup norm give bounded \(L^p\) norms
for both weights, for any fixed prespecified \(p\).
The normalizations are bounded below by Jensen and
the uniform scaled second moments.

Equation (22) bounds the difference of the two weights
by \(\beta|\Phi(y)-Q_\Phi(y)|\) times their sum.
Hölder, (23) and the scaled local powers make the
expectation of that difference times any fixed-degree
monomial \(O(\beta^{-1/2})\) under the flat Wilson law.
This includes the constant polynomial.

## 2. Transfer the quadratic weight through the flat patch entropy

Expand \(e^{-Q_\Phi(X)}\) in its power series and then
in scalar monomials. Let \(A\) bound the absolute
coefficient sum of \(Q_\Phi\). For an initial degree
\(r\) monomial, the \(k\)-th power has coefficient sum
at most \(A^k\) and resulting degree \(D=2k+r\).
Each such term involves at most \(D\) link variables.
Their flat local marginal entropy is bounded by
\(CD/\beta\) from R487b. Cauchy--Schwarz with the
Hellinger difference bounds the expectation discrepancy
by \(C\sqrt{D/\beta}\) times the sum of its two \(L^2\)
norms. By Hölder and the uniform sub-Gaussian moments
of individual scaled links, these \(L^2\) norms are
at most \((C\max(1,D))^{D/2}\). Position repetitions
do not affect the argument. For \(D=0\) the discrepancy
is zero.

Divide by \(k!\) and take \(A\) sufficiently small in
(22). The discrepancy series is dominated by
\[
 C_r\beta^{-1/2}\sum_{k\ge0}(k+1)^{(r+1)/2}(C A)^k .
\]
It is finite. Absolute summability of the two series
individually follows from the same moment bound or (23).
This compares the quadratic reweighting of the flat
laws on all specified local polynomial marks, including
their normalizations. Together with the first comparison
and the normalization lower bounds, it proves the
claim for the actual and Gaussian nonflat laws.
The coefficient sum need only be small for the
prescribed finite \(S\), with no shrinking restriction
as the ambient torus grows.

## 3. Pressure and derivative consequences

With \(F_\beta=-\log Z_\beta\) and \(H_*(W)=H_W(u_W^*)\),
the ratio of the two normalization comparisons yields
\[
 \left|F_\beta(W)-F_\beta(1)-\beta[H_*(W)-H_*(1)]
       -\tfrac12\log\frac{\det D_W}{\det D_0}\right|
                   \le C_S\beta^{-1/2}.                \tag{24}
\]
To compare first and second derivatives with respect
to any fixed finite set of additional coarse edges,
differentiate in the right-translated Haar frame.
Stationary responses and the quadratic and cubic
Taylor remainders of the differentiated centered
energies have summable envelopes by the same inverse
bound as in (22). Use the monomial comparison of
degrees two and four for the quadratic means and
variances, and Hölder with (23) for the sixth moments
in the scaled cubic \(L^2\) bound. The exact derivative
identities include the covariance term at order two.
They give \(O(\beta^{-1/2})\) for both derivatives of
the centered pressure discrepancy, with constants
depending on the fixed support and bounded source
velocities. This argument covers nearby non-Abelian
data with the same small sparse support assumptions.
It supplies no uniform estimates when that coarse
support is extensive or the one-step observation is
iterated.
