# YM-R524. Uniform distant-boundary control in the small-curvature fiber

Fix the exact small-curvature straight-path fiber of
R516. In any fine free-link region, prescribe arbitrary
exterior free coordinates in the principal chart.
Conditional probabilities deep in the open region obey
the same scaled log moment estimates as the full
conditional law. Bounded marks of fixed finite support
have a local description in total variation, uniformly
over all values at a distant exterior boundary.

## 1. The surgery localizes to subregions

Let \(D\) be the fine free-link region integrated, and
\(S\subset D\) a deterministic set. Use the \(j\)-step
neighborhood \(Q_j\) of \(S\) in the interaction range
as in R518. If \(Q_j\subset D\), the corresponding
conditional integral over \(Q_j\), holding all other
links fixed, is exactly the one to which R518's local
energy comparison applies. This holds even when some
of the fixed values belong to the prescribed exterior
of \(D\). Its probability upper estimate is uniform in
all those fixed values.

For a fixed-radius bad event at \(S\), the R518 first
good shell has deterministic bounded radius. Hence the
joint exponential rare-event bound of R518 holds when
\(S\) is at a fixed sufficient distance from \(D^c\).
For scaled moments take a number \(J_\beta\) of shell
steps proportional to \(\log(2+\beta)\). In the
argument of R518, put \(X=\beta\sum_{e\in S}|y_e|^2\)
and consider \(X\ge t|S|\), \(t\) above a fixed positive
constant. If every cut fails before step \(J_\beta\),
the squared displacement within the last shell is at
least \((1+\eta)^{J_\beta}t|S|/\beta\).
Its geometric upper bound is \(C(1+J_\beta)^d |S|\).
Choose the logarithmic coefficient large enough that
the lower bound exceeds this geometric upper bound.
Thus under the large-\(X\) event a good cut exists
inside \(D\), provided the entire \(J_\beta\)-neighborhood
of \(S\) is contained in \(D\). The same sum of conditional
probability estimates as R518 gives
\[
 \mathbb E_{W,D}\exp\!\left(c\beta\sum_{e\in S}|y_e|^2\right)
                          \le e^{C|S|}
\]
at this distance from \(D^c\), uniformly in the values
prescribed on \(D^c\).

## 2. Bounded local tests

Take a fixed-size support \(J\) and its radius-\(R\)
neighborhood \(Q\), with a fixed-width enlargement
lying inside \(D\). Choose the enlargement large
enough that every link of \(Q\cup\partial Q\) is
at the fixed distance required in §1 for the
one-link threshold \(r_0\). The probability of
a bad link in \(Q\cup\partial Q\), under the
conditional law on \(D\), is at most
\(C_J(1+R)^d e^{-b\beta}\). This uses the threshold
bound and a union bound, with the same constants
for every prescribed exterior of \(D\).

In the local good event the exact \(Q\)-conditional
measure integrates the product \(r_0\)-balls and has
small exterior inputs on \(\partial Q\).
The candidate common comparison law for \(J\) is
its marginal with those exterior inputs replaced
by the stationary values. For \(|f|\le1\) supported
on \(J\), interpolate the \(Q\)-boundary inputs as
in R501. To use its weighted covariance for a
merely bounded \(f\), first take the conditional
mean of \(f\) in the \(J\)-balls with the rest of
\(Q\) fixed. This conditional mean is a differentiable
function of the \(J\)-interaction boundary, with
Lipschitz norm at most \(C_J\beta\). Indeed each
coordinate derivative is the covariance of \(f\)
with a bounded local action derivative, times
\(-\beta\). Differentiation under the bounded
integral holds for measurable \(f\) as well.
The \(Q\)-boundary score in the interpolation is
supported outside \(J\) when \(R\) is large enough.
Its covariance with \(f\) equals that with the
smoothed conditional mean. The weighted covariance
bound of R501 and fixed-size \(J\) therefore give
an error \(C_J\beta(1+R)^d e^{-cR}\) for the
interpolated mean.

Integrate over the conditional exterior of \(Q\) in
the larger region \(D\), charging the bad event by
twice its probability. The resulting total variation
bound on the \(J\)-marginal, relative to the
zero-boundary comparison in \(Q\), is
\[
 C_J(1+R)^d\bigl(\beta e^{-cR}+e^{-b\beta}\bigr).         \tag{1}
\]
The comparison law is the same for all exterior values
on \(D^c\), at fixed \(W,J,Q\). In particular a depth
of order \(\log\beta\) gives any declared inverse
power precision by choosing its constant sufficiently
large, and a depth of order \(\beta\) gives exponential
precision in beta. If the torus is small, use the
finite-radius statement wherever the required
neighborhoods fit the region.

This is a uniform weak influence estimate at one
small-curvature straight-path step. The second term
of (1) still permits a plateau in the physical
distance at fixed beta. The estimate alone gives
neither a directional summable comparison for the
whole boundary nor a spectral support exclusion.
