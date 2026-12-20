# YM-N34D. Weekend task for directed cube disk and full-span bounds

## Objective and prerequisites

Obtain a directed finite-coupling enclosure of the open
three-dimensional SU(2) unit-cube auxiliary conditional
variance calculations. Reuse the N34B two-device and
independent CPU scalar results at 72d4e82e4, the exact
sphere/disk formulas of N34b and N34u, and the deterministic
full-span transformation of N34C at 040d28dda. Begin with
rational couplings \(\beta=1/10,1/2,1\) and then
\(11949/5000,3,4\). The target is a rigorous small finite
trial-space enclosure including representation tail,
conditional reciprocal and arithmetic. No continuum
or full-spectrum lower bound is implied.

A possible way to avoid an uncertified floating quadrature
of the conditional denominator is the polynomial
construction below. This is a task specification,
not a result or a numerical registration. Before
running, freeze concrete cutoff/degrees, coefficient
precision, target enclosures and stopping gates, and
use the program's independent reader and device rules.

## 1. Character coefficient enclosures

For fixed rational \(\beta>0\), the coefficients
\(a_n=2I_{n+1}(\beta)/\beta\) and their first two
derivatives have the positive series
\[
 a_n^{(l)}(\beta)=\sum_{k\ge0}
   \frac{(n+2k)_{\underline l}\,
                 \beta^{n+2k-l}}
        {2^{n+2k}k!(n+k+1)!},\qquad l=0,1,2 .
\]
A vanished falling factorial means the corresponding
term is zero. At \(\beta=0\) use the explicit
coefficients already recorded in N34b. For the \(k\)
tail, once the denominator degree dominates, bound
successive term ratios by a fixed rational \(<1\).
For the \(n\) tail a convenient upper majorant
for order zero is
\[
  a_n(\beta)\le
     \frac{(\beta/2)^n}{(n+1)!}
                         \exp[\beta^2/(4(n+2))].
\]
For derivatives, multiply each base term by
\((n+2k)_{\underline l}\beta^{-l}\) and use
\(k\)-moment sums of the exponential majorant
(with rational exponential upper bounds).
The coefficient estimates are uniform in
the group variable. Since
\(|\chi_n(x)|\le n+1\) on \([-1,1]\),
they give uniform rational sup-error bounds
for finite character polynomials approximating
\(A_m,A_m',A_m''\) and their complementary
disk factors. Use exact convolution coefficients
from N34b, differentiating in the common disk
coupling.

The global \(Z,Z',Z''\) can be bounded directly
by the positive character sums and their
derivative products; propagate the subsequent
subtractions by intervals. Require a strictly
positive global variance lower bound before
forming any quotient.

## 2. Reciprocal with a uniform polynomial residual

For \(m=2,3\), the actual unshifted disk partition
satisfies \(A_m(x)\ge1\) by conditional Haar
Jensen (N34r). Suppose a rational polynomial
\(P\) approximates \(A_m\) with uniform error
\(\delta<1/2\). Then \(P\ge 1/2\).
Obtain a rational upper endpoint \(b\) for
\(P\) either from the global coefficient
sum, or a sharper interval enclosure on a
finite subpartition of \([-1,1]\).
Let \(0<a\le P(x)\le b\), using \(a=1/2\)
unless a better lower bound is proved.

For integer \(N\ge1\), define
\[
   p_{N-1}(t)=
     \frac{1-T_N((a+b-2t)/(b-a))/T_N((a+b)/(b-a))}
          {t}.
\]
This is a polynomial: the numerator vanishes
at \(t=0\) identically. Its coefficients are
rational for rational \(a,b\). Since
\((a+b-2t)/(b-a)\in[-1,1]\) for \(t\in[a,b]\)
and the Chebyshev polynomial \(T_N\) has
absolute value at most one there,
\[
 |1/t-p_{N-1}(t)|
     \le [a T_N((a+b)/(b-a))]^{-1}.
\]
The true reciprocal error satisfies
\[
 \sup_x|1/A_m(x)-p_{N-1}(P(x))|
   \le \delta/a + [a T_N((a+b)/(b-a))]^{-1}.
\]
Here \(A_m\ge1\) and \(P\ge a\) justify
the first term. Choose the polynomial degree
by this explicit rational residual. For a
large global \(b/a\) the required polynomial
degree and its composition may be too
expensive at higher coupling; first try
tighter certified interval extrema or small
couplings. An unresolved high-coupling
record is an admissible outcome.

## 3. Exact integration and error propagation

Compose the reciprocal polynomial with the
finite \(A_m\) polynomial. Approximate the
remaining factors in
\[
    A_{6-m}\left(A_m''-\frac{(A_m')^2}{A_m}\right)
\]
by their rational character polynomials
with known uniform errors. The product
error can be propagated by
\(\|fg-\widehat f\widehat g\|_\infty
\le\|f\|_\infty\|g-\widehat g\|_\infty
+\|\widehat g\|_\infty\|f-\widehat f\|_\infty\),
and the reciprocal bound above. This
bounds the integral error because Haar
has total mass one.

Integrate the resulting rational polynomial
in \(x=\Re\operatorname{Tr}(U)/2\) exactly,
using Haar moments
\[
          \mathbb E x^{2j}=\frac1{4^j(j+1)}
                                      \binom{2j}{j},\qquad
          \mathbb E x^{2j+1}=0 .
\]
An alternative exact representation uses
Chebyshev second-kind character
orthogonality and recurrences. Coefficient
growth/cancellation can make the monomial
representation inefficient; use exact
rational arithmetic or another rigorously
bounded basis representation, and retain
signed coefficients. Do not infer
positivity of the coefficients from the
positivity of the original integrand.

Divide by directed positive \(Z\) bounds
to enclose \(D_2,D_3\), and use the
directed derivative sums to enclose the
global \(V_F\). These three intervals
determine \(c,q,r\) exactly by N34u (4).
Require positive denominator intervals,
then enclose both constant-sector roots
using the stable discriminant of the
already frozen N34C postprocessor
(analytically exact square root with
directed interval evaluation). The
minimum sector is known by N34u.
Only conclude an inequality if the
resulting directed interval passes it.

## 4. Suggested task split and gates

One reader can implement the polynomial
reciprocal and exact moment contraction
with rational or interval coefficients.
An independent model family should
implement the same sphere integral with
a directed angular quadrature or a
different rational character basis.
Both should start from the pinned
analytic definitions, retain the
conditional denominator and freeze
independent sources before running.
Before trusting higher degrees, require:

- At \(\beta=0\), exact \(D_2=1/2\),
  \(D_3=3/4\), \(V_F=3/2\) and Ritz
  quotient 3.
- Directed character/convolution
  normalization \(\int A_m A_{6-m}=Z\).
- Certified support, derivative,
  reciprocal and denominator tails,
  with overlapping independent scalar
  and transformed Ritz intervals.
- Numerically stable rational/interval
  error accounting, including all
  signed coefficient sums.
- Preserve unresolved rows and their
  explicit error terms.

This task is a finite positive tensor
variance calibration and rigorous upper
Ritz estimate. Its successful completion
will still leave the full physical
block-gap lower certificate and
continuum problem open.
