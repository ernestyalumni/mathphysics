# YM-R484b. Relative entropy and a Gaussian coupling for the Wilson fiber

Use the geometry and small-source hypotheses of R483b
and the pressure comparison of R484 (8). Put
\(\delta=1/(d+2)\), \(r=\beta^{-\delta}\), and
\(V_r(y)=\sum_e |y_e|^2{\bf1}_{\{|y_e|>r\}}\).
Let \(\nu_\beta\) be the actual Wilson conditional law of
the logarithms centered at the stationary fiber field,
and let \(\gamma_\beta\) be the centered Gaussian on
\(\mathbb R^{3N}\) with covariance
\((\beta D_W)^{-1}\). Up to the Haar-null logarithm branch
boundary, \(\nu_\beta\) is a Lebesgue density supported in
the product of radius-\(\pi\) balls.

## 1. Tilted pressure and tail energy

The upper pressure estimate from R484 holds for
\(H-\lambda V_r\) with the same Gaussian reference
when \(\lambda>0\) is a fixed sufficiently small
constant. In fact the global coercivity stays positive
and \(V_r\) vanishes throughout the small radius-\(r\)
chart. In (10) the tilt is exactly additive over the
brick restrictions. The comparison of the averaged
partition with its unrestricted value therefore has
the same crossing error. The large-field integral still
uses a positive global quadratic lower bound. No
derivatives of the indicator are needed. Comparing to
the R484 lower bound for the untilted fiber gives
\[
 \log {\mathbb E}_{\nu_\beta}\exp(\lambda\beta V_r)
               \le C N\beta^{-\delta},
 \qquad {\mathbb E}_{\nu_\beta} V_r
               \le C N \beta^{-1-\delta}.             \tag{11}
\]
The second inequality uses Jensen. The full
\(\mathbb E\sum |y_e|^2\le CN/\beta\) follows by tilting
with \(\lambda\sum |y_e|^2\). For this latter bound a
coercive product-integral upper bound and the R484
lower bound suffice, since a bounded determinant and
Gaussian prefactors cost at most \(CN\) in logarithm.
Splitting the cubic remainder by \(|y_e|\le r\)
therefore gives
\[
 \beta\,\mathbb E_{\nu_\beta}\sum_e |y_e|^3
             \le C N \beta^{-\delta}.
\]

## 2. Entropy direction and transport

In the actual Wilson law the density ratio to
\(\gamma_\beta\) on the logarithm chart is the
product of \(e^{-\beta(H-Q)}\), the Haar Jacobian
divided by \(c_0^N\), and the Gaussian to actual
partition ratio. The log Haar factor is nonpositive.
Taking expectation under the Wilson law, the cubic
estimate and (8) yield
\[
 D(\nu_\beta\|\gamma_\beta)\le C N\beta^{-\delta}.
\]
Since the largest covariance eigenvalue of
\(\gamma_\beta\) is at most \((2c\beta)^{-1}\),
the standard Gaussian quadratic transport inequality
gives a coupling \((Y,G)\) with
\[
  \frac1N\mathbb E\sum_e |\sqrt{\beta}(Y_e-G_e)|^2
                         \le C\beta^{-\delta}.
                                                        \tag{12}
\]
The covariance-dependent constant follows by linear
transport of the standard Gaussian inequality.
[Michel Talagrand, GAFA 6 (1996), 587–600](https://doi.org/10.1007/BF02249265)

The coupling may be averaged over lattice translations
that preserve both the forest and the prescribed data.
For unit coarse data, there are only
\((d-1)(2^d-1)\) classes of free links. The solution
and Hessian are invariant by translations through two
fine steps. Under the averaged coupling, every individual
link has the same bound in (12) up to that fixed number
of classes. The same holds for any prescribed data of
fixed period with a constant depending on the period.
A fixed finite collection \(S\) of centered scaled
links then has marginal \(W_2\) discrepancy from its
Gaussian counterpart bounded by
\(C\sqrt{|S|}\beta^{-\delta/2}\), uniformly in total volume.
For arbitrary small data, (12) is a spatial average.

These are statements about centered fast coordinates
of a single exact Wilson fiber. Local Gaussian
approximation and a small mean-square coupling alone
do not yield an operator inequality for physical
correlations, a bound on the differentiated pressure,
or repeated blocking estimates.
