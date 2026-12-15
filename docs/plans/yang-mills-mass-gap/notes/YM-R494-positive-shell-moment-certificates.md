# YM-R494. Finite positive shell certificates from ordinary reflected readings

R486 needs a certified upper bound on one physical shell.
Here the input is a finite list of ordinary matched
reflected scalar readings with interval bounds. The
procedure bypasses individual low-energy Ritz
projectors when their only use would have been to bound
that shell. It remains conditional on accurate Wilson
inputs in the native order of limits.

## 1. Positive conversion with both signs of energy difference

Fix the common insertion and reference separated gap
\(d_0\) of R471 (2), and let \(\nu\) be its positive
thermal difference measure. Use an exact arithmetic
time progression \(d_0+jh\) for \(j=-n,\ldots,n\),
admissible for this same insertion on the fixed lattice.
Let \(z=e^{-h\Delta}>0\). Push forward
\(z^{-n}\nu(d\Delta)\) to a positive measure \(\lambda\)
on \((0,\infty)\). Then
\[
 m_j=\int z^j\,d\lambda(z)=C(d_0+(j-n)h),
       \qquad 0\le j\le 2n.                            \tag{25}
\]
The far negative differences are admitted, because
\(z\) is allowed above one. In particular a compact
interval certificate on \([0,1]\) alone would give an
invalid bound for a thermal return.

Enclose the image of the physical shell \([a,b]\)
in a positive rational interval \([r,s]\). Any real
polynomial \(p\) of degree at most \(2n\) satisfying
\[
 p(z)\ge0\quad(z\ge0),\qquad
 p(z)\ge z^n\quad(r\le z\le s)
\]
gives \(\nu([a,b])\le\sum_j p_j m_j\).
If \(\underline m_j\le m_j\le\overline m_j\), use
the upper endpoint for \(p_j\ge0\) and the lower
endpoint for \(p_j<0\). An exact sum-of-squares
decomposition of \(p\) with an optional \(z\) factor,
and of \(p-z^n\) with an optional
\((z-r)(s-z)\) factor, is one way to verify the
required signs. This is a sufficient certificate.
It need not assume exact numerical primal–dual
agreement of an optimization used to suggest \(p\).

## 2. A simple exact filter and its residual

Select any rational comparison roots \(v_i\) outside
\([r,s]\), at most \(n\) in number, and put
\(P(z)=\prod_i(z-v_i)\).
The function \(\log|P(z)|\) on the interval is
concave, since its second derivative is
\(-\sum_i(z-v_i)^{-2}\). Its minimum is attained at
an endpoint. Thus the exact filter
\[
 p(z)=s^n P(z)^2/\min\{P(r)^2,P(s)^2\}                 \tag{26}
\]
has the required signs. Roots may be selected from
an approximate contraction, provided (25) uses
verified intervals and the certified polynomial is
evaluated on the whole positive half-line. All vacuum
and soft-thermal contamination is included in (25).
This procedure can use shorter traces to sharpen the
inputs, but its positivity does not assert that such
traces are already available.

The shell upper limit at native fixed-period and
outer returns may be applied as in R486. The caps on
the scalar errors must be uniform for each chosen
word, shell and required accuracy. At finite degree
(26) generally yields a nonzero upper bound. Its
signed coefficients can amplify moment uncertainty.
Track that loss before interpreting a small fit
residual as a small physical spectral weight.

## 3. Finite exact readings can hide shell mass

Take \(2n+1\) distinct positive support nodes \(v_i\)
outside the shell and positive base weights \(w_i\).
For any internal node \(z_*\), let \(c_i\) be the
Lagrange cardinal weights for evaluating degree-\(2n\)
polynomials at \(z_*\) on the nodes \(v_i\). Then
\(z_*^j=\sum_i c_i v_i^j\) for every reading in (25).
For sufficiently small \(\varepsilon>0\),
\[
 \lambda'=\varepsilon\delta_{z_*}
       +\sum_i(w_i-\varepsilon c_i)\delta_{v_i}
\]
remains positive and has exactly the same readings
\(m_j\). Yet its transformed \(\nu'\) has shell mass
\(\varepsilon z_*^n>0\), whereas the base measure
has none. A sufficient permitted \(\varepsilon\)
is less than \(\min_{c_i>0}w_i/c_i\).
This is a paired finite-moment control on the
interpretation of Wilson readings. It does not
construct a Yang–Mills counterexample.

For an exact flat moment matrix, a positive polynomial
with zero expectation can instead give exact support
information when its zero set is certified. That
degenerate case also explains the sensitivity to
interval-width errors in a finite compression.
