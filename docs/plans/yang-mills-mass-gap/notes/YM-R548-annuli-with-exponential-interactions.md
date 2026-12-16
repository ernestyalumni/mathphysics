# YM-R548. Annular prediction with exponentially decaying interactions

This is a sufficient-condition extension of R546 for a
candidate induced action. It does not assert that a
second Yang–Mills blocking step meets these hypotheses.

Suppose the conditional energy has local terms \(\Phi_X\)
on fine variable sets \(X\), using coarse inputs in a bounded
enlargement of the same supports. Assume uniformly summable
absolute interaction and first three derivative norms with
an exponential radius weight on the full product chart.
In a good annulus assume a copied exterior and a centered
conditional solution with global quadratic excess, a
uniform small-chart Hessian floor, and the translated full-chart
bounds of R530. The good-annulus designation must depend
only on the tested coarse values and admit the joint
bad-window witness bound of R546 under the actual coarse
law. Finally assume the uniform centered chart and Haar
coordinates work for the conditional measures being compared.

For a local mark in a radius-\(R\) fitted box, truncate terms
of diameter \(>\ell\), retaining the actual coarse law
for averaging. The conditional fine prediction from that
box has a residual of the form
\[
 C\|f\|_\infty\left[
       \beta(1+R)^d e^{-c\ell}
       + e^{-b\beta\,\max(0,\lfloor R/[C(\beta+\ell)]\rfloor-1)}
                         \right] .                               \tag{1}
\]
Here \(\ell\) is sufficiently large, the window tests stay in
the fitted coarse enlargement, and \(\log(1+R)+
\log(1+\beta+\ell)\) is small compared with \(\beta\).
Constants depend on the assumed interaction and tail bounds.

## Truncating the conditional law

For any fixed fine exterior the terms omitted from the local
conditional integral on the box have absolute sum at most
\(C(1+R)^d e^{-c\ell}\), after canceling the terms wholly
outside. The ratio of the two normalized conditional densities
is between \(e^{-2\epsilon}\) and \(e^{2\epsilon}\), with
\(\epsilon=C\beta(1+R)^d e^{-c\ell}\).
This gives the first TV error of (1) when \(\epsilon\le1\);
a trivial bound handles larger \(\epsilon\).
The truncated energy is a full-chart small perturbation of
the given centered annular one in the gradient and weighted
Hessian norms. The perturbation clause in R530, including the
full-chart translation bound, gives a nearby stationary
center with the same global excess and small-chart Hessian
floor. This argument truncates a specified interaction
representation, so the truncated model still uses only local
coarse inputs in the box and a padding of the truncation
radius plus the fixed stencil enlargement. It need not truncate the actual coarse law.

## Uniform boundary comparison after truncation

The exponential off-diagonal estimates can be used with
constants independent of \(\ell\). For an arbitrary
exterior, repeat R530 with the maximum-growth shell. On a
single-link fixed-radius bad event, the first chosen radius
is bounded uniformly before any distant exterior is reached:
the unweighted energy grows at most polynomially in the
radius by the chart diameter, whereas the maximizing ratio
divides by \(\delta^j\) with \(\delta>1\). Include exterior
values in the test of the total weighted exterior energy.
Thus the deterministic bound on the selected radius and
the weighted-shell comparison still work with its entire
weighted exterior, giving a rare-event estimate for any
link at a fixed interior distance. The normalization balls
all fit the product chart at large beta.

Inside a central subannulus \(Q\), charge the probability
of a bad log there or within a fixed-width neighborhood
of its wall. For the other exterior coordinates, the
derivative and interaction tails make their effect on the
inside Hessian at most \(Ce^{-c\,{\rm width}}\) in row
and column sums. Consequently a fixed large enough width
and the usual small chart radius give the uniform convex
floor along boundary interpolation even with far exterior
coordinates arbitrary.

For a midpoint mark \(f\) supported on \(J\subset Q\),
smooth it to \(m_f=\mathbb E[f\mid J^c]\) in this convex
comparison measure. Its weighted gradient near \(J\) is
bounded by \(C\sqrt\beta\|f\|_\infty\) in \(L^2\) by R538.
Let \(G\) be the action score for interpolating the real
exterior of \(Q\) to the centered exterior. Its gradient
at an inside link is \(O(e^{-a d(i,Q^c)})\) by the
exponential mixed Hessian bound and the bounded exterior
logs. With a smaller exponential weight away from \(Q^c\),
its Euclidean gradient norm is at most \(C\sqrt{\mathrm{area}}\)
for the annular region. The weighted covariance argument
then gives \(C\beta^{-1/2}\sqrt{\mathrm{area}}\,
e^{-c d(J,Q^c)}\|f\|_\infty\) for \(\operatorname{Cov}(m_f,G)\).
The direct term with \(f-m_f\) obeys the same bound by
conditional Poincaré on \(J\) and the small gradient of
\(G\) there. Multiplication by \(\beta\) in the boundary
derivative still leaves an exponential mismatch for a
depth \(k=A\beta\).

Group layers of thickness \(\ell\) to get exact radial Markov
kernels after truncation. Take midpoint windows with
physical lattice thickness \(O(k+\ell)\): this includes
a buffer of depth \(k\) and enough width for the grouped
layers and disjoint coarse witness stencils. The good-window
midpoint comparison then has error exponentially small in
\(\beta\) times factors polynomial in \(R,\beta+\ell\).
By the specified radius condition, the average per-window
factor including the bad-window cost is at most \(e^{-b\beta}\).
Their number gives the second term of (1).
The conditional mean on the local coarse observations lies
in the range of the true conditional means over all
completions as in R546, so the truncation errors at these
means cost at most another constant times the first term.

For logarithmic bare tuning, choosing \(\ell=A'\beta\) and
then \(R=A''(\beta+\ell)\) permits arbitrarily large
declared polynomial normalization exponents, provided
the interaction and curvature hypotheses hold with fixed
positive constants. The residual does not supply those
hypotheses for the induced laws or control the coarse
physical spectrum. In particular the one-step
small-curvature effective action of R547 is not an
all-field exponential interaction theorem. Independent
review is pending.
