# YM-R484c. First derivative of the uniform pressure remainder

Keep the source chart and hypotheses of R483b and the
coupling of R484b. Let \(W(s)\) be a smooth nearby curve
with source speed bounded by one in the link sup norm.
For the centered Wilson energy write
\(H_s(y)=H_{W(s)}(e^y u^*(s))-H_*(s)\), and
\(Q_s(y)=y^TD_s y/2\).
The actual conditional free energy is \(F_\beta(W(s))\).
The derivative of its centered pressure relative to its
Gaussian value is
\[
 \beta {\mathbb E}_{\nu_\beta}\partial_s H_s
       - \beta {\mathbb E}_{\gamma_\beta}\partial_s Q_s.
                                                        \tag{15}
\]
The Haar density in the translated log chart is
independent of \(s\), and the differentiation here is
at finite volume under a compact integral. The top
Gaussian terms involving only beta and the volume
have derivative zero.

Differentiating stationarity and using the uniform
inverse Hessian and its fixed-range locality gives a
uniform bound on \(\partial_s u^*\) in the link sup norm.
The local differentiated Taylor estimate is
\(|\partial_sH_s-\partial_s Q_s|\le C\sum_e|y_e|^3\),
using the zero centered constant and linear terms.
Also \(\|\partial_s D_s\|_{2\to2}\le C\). In the coupling
of R484b,
\[
 \beta\left|\mathbb E Q_s'(Y)-\mathbb E Q_s'(G)\right|
   \le C (\beta\mathbb E\|Y-G\|^2)^{1/2}
          (\beta\mathbb E\|Y+G\|^2)^{1/2}
   \le C N\beta^{-\delta/2}.
\]
Together with the cubic bound this controls (15)
by \(C N\beta^{-\delta/2}\), uniformly in the source
and the volume for bounded-speed curves.

For a source derivative supported on a fixed coarse edge
set at a fixed-period background, both the first
stationary response and the local Taylor coefficients are
exponentially localized by the same inverse matrix
estimate. Apply the symmetrized coupling per link and
sum its errors against these summable weights. The
bound is then \(C_{S,\mathrm{period}}\beta^{-\delta/2}\)
for the unnormalized local derivative. The source path
need not remain periodic away from the evaluation point.

A second derivative adds the discrepancy
\(\beta^2[\operatorname{Var}_{\nu_\beta}(H_s')
-\operatorname{Var}_{\gamma_\beta}(Q_s')]\).
The global mean-cost coupling supplies no summable
variance bound. A toy mixture of two product Gaussians
of variances \(1\pm\beta^{-\delta/2}\) illustrates this
for an extensive quadratic statistic: a common latent
label adds variance of order \(N^2\beta^{-\delta}\)
while the per-link relative entropy and squared coupling
cost are \(O(\beta^{-\delta})\). Truncating both
products to the same growing scaled-coordinate balls
preserves these rates. A small pressure and a small
first derivative also do not bound its second derivative
without uniform analytic width or another structural
argument. For instance analytic gauge-invariant terms
\[
 \frac{\beta^{-\delta/2}}{m_\beta}
       \sum_p[1-T_{m_\beta}(\tau(W_p))]
\]
with \(m_\beta\) growing fast have these two small bounds
and a large Abelian second derivative at the unit field.
The examples are obstructions to deduction from the
stated information, without any assertion about the
actual Wilson remainder.

Independent Codex source audit supplied (15), its
localized variant, and the obstructions. Cross-family
review is pending.
