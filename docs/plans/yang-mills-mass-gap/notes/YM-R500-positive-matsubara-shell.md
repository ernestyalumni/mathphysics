# YM-R500. A positive shell filter from ordinary full-period readings

R495 bounds a fixed positive-energy shell from moments at a
short separation window. Negative thermal differences can
amplify that filter. Full-period readings of a mark and its
adjoint give an alternative positive transform of the
absolute differences. The spectral variable lies in \([0,1]\)
at any finite regulator. The finite certificate below uses
the exact lattice time sum.

## 1. Folded measure and the exact temporal sum

Use a positive transfer \(T=e^{-aH}\) on the physical
space, with \(H\ge0\). Let \(A\) be the blocked mark with
matched temporal width \(\sigma\). Use the same native
thermal normalization \(Z(P)\) throughout. Insert fixed
pads \(d_0>0\) on both sides, so that the residual period
\(U=P-2\sigma-2d_0=Na\) is positive. Define the sum of
the two ordinary paired readings of \(A\) and \(A^*\) at
left and right separations \(d_0+t,d_0+U-t\) by
\[
 C(t)=\frac{1}{Z(P)}\sum_{i,j}
 \bigl(|A_{ij}|^2+|A_{ji}|^2\bigr)
 e^{-(d_0+t)E_i-(d_0+U-t)E_j}.
\]
Here \(t=ja\) on the lattice. The formulas extend to
infinite discrete rank whenever \(C(0)<\infty\);
by convexity each intermediate \(C(t)\le C(0)\).
For each pair with \(E_i<E_j\), put
\[
 \frac{|A_{ij}|^2+|A_{ji}|^2}{Z(P)}
       e^{-d_0(E_i+E_j)-UE_i}
\]
of mass at \(\omega=E_j-E_i\) in a measure \(\rho\).
Then \(C(t)=C_{\rm const}+\int
[e^{-t\omega}+e^{-(U-t)\omega}]\,d\rho(\omega)\).
Every one-sided thermal shell mass of the original mark
at an admissible separation is \(\le\rho\) on that shell,
since each orientation has a factor \(e^{-t\omega}\) or
\(e^{-(U-t)\omega}\) bounded by one and a coefficient
included in the sum.

For \(1\le m\le\lfloor N/2\rfloor\), define
\[
 S_m=a\sum_{j=0}^{N-1} C(ja)\cos(2\pi mj/N),\quad
 k_m=\frac2a\sin(\pi m/N),\quad
 u(\omega)=\frac2a\sinh(a\omega/2).
\]
Summing the two geometric progressions and dropping the
zero-frequency constant gives
\[
 S_m=\int \frac{2\sinh(a\omega)(1-e^{-U\omega})/a}
                   {u(\omega)^2+k_m^2}\,d\rho(\omega). \tag{1}
\]
In particular at fixed \(U\) these coefficients approach
the usual Matsubara kernel when \(a\to0\). The continuum
formula in terms of the thermal spectral function is
standard, for example Jakovác, Petreczky, Petrov and Velytsky,
[hep-lat/0611017, §II](https://arxiv.org/abs/hep-lat/0611017).
The assertion here uses the exact sampled Fourier
weights and the two positive orientation marks.

Fix one nonzero anchor \(\kappa=k_{m_0}\).
Put \(z=\kappa^2/(\kappa^2+u^2)\), and let \(\mu\) be
the image of \(\rho\) weighted by
\[
 w_\kappa(\omega)
    =\frac{2\sinh(a\omega)(1-e^{-U\omega})/a}
           {u(\omega)^2+\kappa^2}.
\]
Then \(S_m=\int [1+t_m z]^{-1}d\mu\), where
\(t_m=k_m^2/\kappa^2-1\). The anchor reading is
\(\mu([0,1])\). For each \(\omega>0\),
\(0<w_\kappa(\omega)\le a+1/\kappa\). To see the upper
bound put \(s=\sinh(a\omega/2)\), \(b=a\kappa/2\)
and bound \(a s\sqrt{1+s^2}/(s^2+b^2)\) by
\(a(1+1/(2b))\). Thus every integral above is finite
under the assumed marked norm bound. On any fixed
positive shell \([A_0,B_0]\), this weight has the lower bound
\[
 w_*=\frac{2 A_0(1-e^{-UA_0})}
                {u(B_0)^2+\kappa^2}>0.                  \tag{2}
\]
The cutoff dependence of this factor is explicit.

## 2. Positive rational certificate

Choose a shell \(0<A_0<B_0<M_0\), and set
\(z_g=z(M_0)<r=z(B_0)<s=z(A_0)\).
Let \(d=2n\ge2\). Use the anchor \(t_0=0\) and \(d\)
further distinct transform nodes \(t_i\in[\eta/2,\eta]\),
\(0<\eta\le1\), listed in increasing order.
Define
\[
 Q(z)=\prod_{i=1}^d(1+t_i z),\qquad
 p(z)=(1+\eta)^d
       \frac{T_n(2z/z_g-1)^2}{T_n(2r/z_g-1)^2}.          \tag{3}
\]
On \([0,1]\), \(p/Q\ge0\), and on \([r,s]\) it is
at least one. Thus the following is an unconditional
finite upper bound for the shell:
\[
 \rho([A_0,B_0])\le
 \frac{1}{w_*}\int p(z)/Q(z)\,d\mu(z)
 =\frac{1}{w_*}\sum_{i=0}^d c_i S_{m_i}.                \tag{4}
\]
The partial fraction coefficients are
\[
 c_0=\frac{[z^d]p(z)}{\prod_{i=1}^d t_i},\qquad
 c_i=\frac{p(-1/t_i)}{\prod_{j\ne i}(1-t_j/t_i)}
 \quad (i\ge1),
\]
with the product in the second expression over
\(1\le j\le d\). This remains a positive spectral
certificate on a regulator with high thermal transitions.

On the reference control supported in \(\omega\ge M_0\),
the bound on the integral is at most
\[
 4\,S_{m_0}\exp[-2n(\theta-\log(1+\eta))],\qquad
 \theta=\operatorname{arcosh}(2r/z_g-1).
\]
This follows from \(|T_n|\le1\) on the rescaled support
and \(Q\ge1\). Pick \(\log(1+\eta)<\theta\) for
exponential suppression. The rate is at fixed physical
shell and fixed \(\kappa\), using longer residual periods
to realize the required growing set of frequencies.

## 3. Error and native period choice

For \(d\ge2\), choose nodes separated by at least
\(c\eta/d\) with \(c>0\) absolute. In the partial
fraction formula for \(i\ge1\), multiply numerator
and denominator by \(t_i^{d-1}\). Then
\[
 |c_i|\le
 \frac{2\|p\|_{1,\mathrm{coef}}}{\eta}
  \frac{(d/(c\eta))^{d-1}}{(i-1)!(d-i)!}.
\]
The sum of reciprocal factorial products is
\(2^{d-1}/(d-1)!\). Including \(c_0\), the coefficient
sum is \(\le \|p\|_{1,\mathrm{coef}}(C/\eta)^d\).
The recurrence for \(T_n\) in (3) bounds
\(\|p\|_{1,\mathrm{coef}}\le(C_{z_g,\eta})^d\).
A common absolute error \(\epsilon\) on the ordinary
Fourier readings therefore adds at most
\(w_*^{-1}\epsilon(C_{z_g,\eta,c})^d\) to (4).
Errors \(\xi_j\) in raw \(C(ja)\) allow individual
Fourier error bounds \(a\sum_j \xi_j|\cos(2\pi m j/N)|\).
This uses the entire admissible padded interval.

For fixed \(\kappa_*>0\), choose \(m_0\) nearest
\(U\kappa_* /(2\pi)\) at fine cutoff. For large \(U\),
the frequency spacing on the fixed compact positive
anchor neighborhood is at most \(2\pi/U\).
This follows from the discrete sine formula and its
Lipschitz constant. At each fixed \(U\) and sufficiently
small lattice spacing the neighborhood is below the
maximum mode. Arranging disjoint node cells equally
spaced within \([\eta/2,\eta]\) gives the stated spacing
if \(U\ge C_{\kappa_*,\eta}d\). The selected integer
nodes and pads can be fixed at each outer period,
with cutoff moving nodes for the ordinary readings
before the outer limit. Any application using
convergence of the complete time sum needs uniform
control, or a matched quadrature error, on its padded
interval at each fixed period.

The folded measure still counts high-state pairs whose
energy difference lands inside the tested shell. This is
appropriate in an upper bound on ordinary thermal readings.
Pair subtraction, when needed to improve (4), requires
a certified high-transition correction. Neither compactifying
the transform through \(z\) nor folding the two orientations
asserts that such pairs are negligible. To use R486, the
right-hand side of a full physically matched estimate must
vanish for every unselected word on a common shell, after
taking the native cutoff and outer limits.
