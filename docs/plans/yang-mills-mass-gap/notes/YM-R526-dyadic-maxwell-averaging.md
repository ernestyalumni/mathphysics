# YM-R526. Sharp multiscale smoothing threshold in the Maxwell control

Use the noncompact four-dimensional Gaussian Maxwell
control of R496 on the periodic torus \(N=sL\), \(s\ge4\)
fixed, with square side \(L=2^k\). Loops lie in two
coordinate directions and are translated in the other two.
Average their real angles with a transverse probability
\(\mu\) supported on the \(L\) by \(L\) square of offsets.

List the \(k\) base-two digits in \(\{0,1\}^2\) most
significant first, with independent laws \(p_j\). Put
\(\rho_j=\sum_u p_j(u)^2\). Then
\[
 \beta\operatorname{Var}\left(\sum_z\mu(z)\phi_z\right)
       \asymp_s \sum_{r=0}^k 2^r\prod_{j=1}^r\rho_j.       \tag{1}
\]
The empty product is one. Constants are uniform in all
digit laws. For a common law with collision probability
\(\rho\), the variance is of order one for \(2\rho<1\),
of order \(k+1\) at \(2\rho=1\), and of order
\((2\rho)^k\) above the threshold.

## 1. Covariance of translated loops

Let \(K_L(z)=\beta\operatorname{Cov}(\phi_0,\phi_z)\) and
\(d(z)\) be transverse torus distance in the max norm.
The Fourier expression of R496 and the heat integral for
the inverse lattice Laplacian give
\[
 K_L(z)=2\int_0^\infty A_L(t) B_L(t)p_t^{(2),N}(z)\,dt ,
\]
where \(p_t^{(d),N}\) has multiplier
\(\exp[-t\sum_{\ell=1}^{d}4\sin^2(q_\ell/2)]\), and
\[
 A_L(t)=\sum_{|j|<L}(L-|j|)p_t^{(1),N}(j),\qquad
 B_L(t)=2[p_t^{(1),N}(0)-p_t^{(1),N}(L)] .
\]
Indeed the two in-plane factors are the squared finite
sum of phases and \(|1-e^{iqL}|^2\). Two equal directional
contributions account for the factor two.
\(B_L(t)\) is nonnegative by its Fourier representation.
This gives \(K_L(z)\ge0\) for all offsets.

For \(1\le t\le c_0L^2\), \(A_L(t)\ge cL\) using the
one-dimensional walk displacement variance and restricting
to \(|j|\le L/2\). Also \(B_L(t)\ge c(1+t)^{-1/2}\)
in that range for sufficiently small \(c_0>0\).
The on-diagonal lower bound and off-diagonal polynomial
upper bound for the infinite-lattice kernel give this
after periodization. The latter bounds each shifted image
by \(C(1+t)^{-1/2}(1+|L+jN|/\sqrt{1+t})^{-6}\).
Choose \(c_0\) to make their sum less than half the lower
bound at zero for all large \(L\). For \(d(z)\le c_1L\)
integrate over \([c_2(1+d(z)^2),2c_2(1+d(z)^2)]\)
inside this time range by choosing \(c_1\) small.
The near-diagonal lower bound on \(p_t^{(2),N}\) is then
\(c/(1+t)\), giving
\[
                       K_L(z)\ge \frac{cL}{1+d(z)}
                       \quad(d(z)\le c_1L).             \tag{2}
\]
The heat estimates are the standard continuous-time
nearest-neighbor local central limit and polynomial
bounds. See [Lawler and Limic, chapter 2](https://www.cambridge.org/core/books/abs/random-walk-a-modern-introduction/local-central-limit-theorem/2D2908A7742FFBEF09AFDA3E1F314582).

For an upper bound, use the scalar torus Green kernel
on four-dimensional conserved currents. Its absolute
value is at most \(C[(1+\operatorname{dist}(x,0)^2)^{-1}
+N^{-2}]\). To see the finite-volume term, integrate
the periodized heat kernel through time \(N^2\),
subtracting \(N^{-4}\). The nearest image gives the
infinite-volume distance bound. The other images in
the polynomial heat upper bound are summable and
integrate to \(O(N^{-2})\). For later times the
nonzero Fourier modes give another \(O(N^{-2})\).
For each link in one straight segment, summing this
bound along the longitudinal separations in a parallel
segment costs \(C/(1+d(z))\), plus the constant-volume
term. There are \(O(L)\) choices of the first link
and a bounded number of segment pairs. Thus
\[
                 K_L(z)\le C_s(1+L/(1+d(z))).           \tag{3}
\]

## 2. Dyadic collisions

Let \(Z,Z'\) be independent offsets of law \(\mu\).
At level \(r\) partition into boxes of side \(2^{k-r}\).
Their probability of the same box is
\(\prod_{j=1}^r\rho_j\). Same box implies distance below
its side. Distance below its side implies equal or
neighboring boxes. By Cauchy–Schwarz and bounded
adjacency, the probability of equal or neighboring
boxes is bounded above by a constant times the same
collision probability. There is no wrap ambiguity
for these offsets in the chosen torus.

The kernel \(1/(1+d)\) is comparable to the sum
\(\sum_{j=0}^k2^{-j}1_{\{d\le2^j\}}\).
Use (2) and (3) in the variance
\(\mathbb E K_L(Z-Z')\) and the collision bounds to
obtain (1). For the lower estimate omit the fixed
number of coarsest scales excluded by \(d\le c_1L\).
This costs a constant factor since
\(1/4\le\rho_j\le1\). At the finitely many remaining
small \(L\), the \(q_\perp=0\) modes give a uniform
positive bound for any probability because
\(\widehat\mu(0)=1\).

With independent biased binary choices of parameter
\(p\) in both transverse directions,
\(\rho=(p^2+(1-p)^2)^2\). The threshold in \(0\le p\le1/2\)
is \(p=(1-\sqrt{\sqrt2-1})/2\).
With one preferred digit and mixture weight \(\lambda\)
on the uniform four-digit rule,
\(\rho=1-3\lambda/2+3\lambda^2/4\), so the threshold
is \(\lambda=1-1/\sqrt3\). Slight mixing below these
thresholds also leaves growing variance. Applying
this control to Wilson theory needs a non-Abelian
map, its disintegration and its infrared estimate.
