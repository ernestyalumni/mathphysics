# YM-R496b. Perimeter coefficient and sharp sampled-path scaling

Use the four-dimensional Gaussian Maxwell control of
R496. Write \(N=sL\) with a fixed integer \(s\ge4\), and
multiply all angular variances by beta, equivalently
use the \(\sqrt\beta\)-normalized field. Let
\(g_3=(2\pi)^{-3}\int_{[-\pi,\pi]^3}
 [4\sum_i\sin^2(p_i/2)]^{-1}\,dp\).
The one-path normalized variance divided by \(L\)
tends to \(4g_3\). The deterministic average's normalized
variance converges to a finite positive number
\(\Gamma_s\). If \(K/L\to\rho\in(0,\infty)\) for
uniform independent sampled paths, the annealed
normalized angular law is asymptotically Gaussian of
variance \(\Gamma_s+4g_3/\rho\).

## 1. One-path perimeter and averaged torus limit

Write \(F_L(p)=|S_L(p)|^2/L\). Its normalized discrete
mass is one by Parseval, and its mass away from zero
tends uniformly to zero by the sine ratio formula.
In the direction-zero contribution, integrate against
\(F_L(p_0)\), leaving the transverse integrand
\(\bigl(2-2\cos(Lp_1)\bigr)/\kappa(p)\).
First remove a ball of radius \(\epsilon\) around
zero transverse momentum. The removed contribution
is \(O_s(\epsilon+1/N)\) uniformly, by bounding the
denominator below by the transverse Laplacian and
using three-dimensional shell counting. The wholly
transverse zero has zero numerator. On the complement
the \(p_0\) concentration can replace its denominator
by \(\kappa(0,p_1,p_2,p_3)\), with an error tending to
zero. In the normalized transverse Riemann sum, the
cosine has values \(\cos(2\pi m_1/s)\). The average
over each group of \(s\) adjacent indices is zero
and the denominator and smooth cutoff vary uniformly
little in such a group. Thus one orientation gives
\(2g_3\) after letting \(\epsilon\) tend to zero.
The second orientation gives an identical contribution.

For the average, fix integer Fourier coordinates
\(m\in\mathbb Z^4\). The normalized square of each
window approaches \(w_s(m_i)=\operatorname{sinc}^2
(\pi m_i/s)\). The normalized direction-zero limit is
\[
 \frac1{s^4}\sum_{m\ne0}
 \frac{w_s(m_0)\,[2-2\cos(2\pi m_1/s)]\,w_s(m_2)w_s(m_3)}
      {(2\pi/s)^2 |m|^2}.                              \tag{33}
\]
It is positive, and the direction-one contribution
equals it. To justify convergence, dominate the
direction-zero integrand as in R496 by the product
of the four squared Dirichlet windows normalized by
\(L^2\), times \(s^{-4}\). On the discrete half-grid
each window is bounded by \(C_s/(1+|m_i|^2)\).
The product is summable over the full integer lattice.
The same applies to the other orientation.

For an optional numerical evaluation of (33), put
\(a^2=m_0^2+m_2^2+m_3^2\). The sum over \(m_1\) can
be done explicitly:
\[
 \sum_{j\in\mathbb Z}\frac{2-2\cos(jx)}{j^2+a^2}
   =\frac{2\pi}{a}
     \frac{\cosh(\pi a)-\cosh((\pi-x)a)}{\sinh(\pi a)}
 \quad(a>0,\ 0\le x\le2\pi).
\]
This is the difference of the periodic massive 1D Green
function at zero and at \(x\), with its usual Fourier
coefficients. For \(a=0\) the zero term is omitted
and the limit is \(2\pi x-x^2\).
The remaining triple sum has a tail bounded by
\(C_s/R^2\) when omitting \(\max(|m_0|,|m_2|,|m_3|)>R\),
using \(C_s/a\) for that summed factor and the squared
window bound.

## 2. Concentration of the random path covariance

Use the Hilbert inner product induced by \(G\) on the
currents. Put \(K_L(r-r')=\langle j_r,Gj_{r'}\rangle\).
Its two-dimensional transverse Fourier transform after
summing the parallel momenta has symbol \(D_L(p_\perp)\).
For nonzero transverse momentum it is bounded above by
\(C_s L/|p_\perp|\), with the norm chosen on the torus
Brillouin zone. For instance, retain Parseval in \(p_0\),
bound \(2-2\cos(Lp_1)\) by four, and use the 1D sum of
\((4\sin^2(p_1/2)+\kappa(p_\perp))^{-1}\), bounded by
\(C/\sqrt{\kappa(p_\perp)}\) by comparison with
\((t^2+\kappa)^{-1}\). The discrete zero term in this
sum obeys the same estimate for nonzero transverse
momentum. At \(p_\perp=0\), the loop difference can
instead cancel its own direction denominator and give
\(D_L(0)\le 2L^2\).

By two-dimensional Parseval and shell counting,
\[
 N^{-2}\sum_r |K_L(r)|^2
    =N^{-4}\sum_{p_\perp}|D_L(p_\perp)|^2
    \le C_s(1+\log L).
\]
Hence this logarithmic bound also holds in expectation
for independent uniform transverse positions in the
\(L\) by \(L\) sampling patch. It holds for the square of
the inner product of one random current with its mean
by Jensen. The constants absorb the fixed factor
\(N^2/L^2\).

Let \(X_i=j_{r_i}-J\) with independent uniform positions.
The variance of the squared Hilbert norm of
\(J+K^{-1}\sum_i X_i\) is \(O_s((1+\log L)/K)\).
For the linear terms, independence gives this bound
from the last inner-product estimate. For the
off-diagonal quadratic terms the kernels are degenerate
because the \(X_i\) are centered, so distinct pairs
have zero covariance and their contribution is
\(O_s((1+\log L)/K^2)\). The diagonal squares
have this logarithmic variance bound as well since
\(\|j_{r_i}\|^2_G\) is constant by translation.
These estimates yield concentration when \(K/L\) tends
to a positive limit. The mean conditional variance
converges to \(\Gamma_s+4g_3/\rho\) by R496 and §1.
Averaging the conditional Gaussian characteristic
functions gives the claimed law.

If \(K/L\to\infty\), the expected squared difference
of the normalized sampled angle and the deterministically
averaged angle is \((\beta v_{\rm line}-\beta v_{\rm av})/K
\to0\). If \(K/L\to0\), every nonzero-frequency
characteristic function of the normalized sampled angle
vanishes by the norm lower bound of R496. Thus the
normalized Gaussian readout has a sharper path-count
scale than the unscaled first character alone indicates.
This result controls a random observation in a Gaussian
calibration and does not identify the distribution of
a non-Abelian coarse channel.

## 3. Exact constant for the transverse average

There is a further simplification of (33) and of the
finite-grid expression. Let \(a_\mu(p)=4\sin^2(p_\mu/2)\).
Since \(|1-e^{i Lp_\mu}|^2=a_\mu(p)|S_L(p_\mu)|^2\),
the sum of the two orientation contributions is
\[
 \beta v_{\rm av}
   =N^{-4} L^{-4}\sum_{p\ne0}
     \frac{a_0(p)+a_1(p)}{\sum_\mu a_\mu(p)}
                     \prod_{\mu=0}^3 |S_L(p_\mu)|^2 .
\]
On the equal-size torus the product factor and nonzero
grid are invariant under every coordinate permutation.
The ratio therefore has averaged sum exactly one half
of the same product sum without the ratio. The product
sum is \(N^4 L^4\) by Parseval. Removing the zero-mode
term subtracts \(L^8\). Hence
\[
               \beta v_{\rm av}
                    =\tfrac12[1-(L/N)^4].             \tag{34}
\]
In particular \(\Gamma_s=\tfrac12(1-s^{-4})\). The analogous
calculation in dimension \(d\ge2\), with \(L^{d-2}\)
transverse translates, gives
\((2/d)L^{4-d}[1-(L/N)^d]\).
The calculation concerns the curl of the uniform box
current and the exact zero-mode deletion. In four
dimensions with \(N=4L\) the constant is \(255/512\).
This identity was derived after the sealed core output
suggested it and before the separately registered
stretch comparison.
