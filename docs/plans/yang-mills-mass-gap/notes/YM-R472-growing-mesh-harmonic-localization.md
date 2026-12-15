# YM-R472. Harmonic localization on growing spatial tori

In R466 the fast Gaussian at the identity lives on the nonconstant
transverse one-forms of the spatial \(L^3\) torus. Put \(h=u^{-1/2}\).
Even the harmonic trial law gives vanishing mass to every shrinking
pointwise chart when \(h\log L\) stays bounded below. A single
fixed-graph Coulomb chart therefore cannot be used in the same way
along this mesh scaling.

## 1. Quadratic covariance and the global cutoff

Use the unit-quaternion Lie norm. The second-order plaquette cost
\(1-\tau(U_P)\) is \(\tfrac12|(d_1X)_P|^2\). With the constant
modes removed and \(d_0^*X=0\), the Hessian is
\(A=d_1^*d_1\) and its copy on each transverse Fourier mode has
frequency
\[
 \omega(k)=2\left(\sum_{j=1}^3\sin^2(k_j/2)\right)^{1/2}.
\]
The squared fast ground wavefunction has covariance
\(C=hA^{-1/2}/2\) on the transverse space. For three colors
there are \(r=6(L^3-1)\) real degrees of freedom. All covariance
eigenvalues are at least \(h/(4\sqrt3)\). Thus, for a global
Euclidean radius \(R\) and \(t=4\sqrt3R^2/h<r\),
\[
 \Pr(\|X\|_2\le R)\le \Pr(\chi_r^2\le t)
           \le (et/r)^{r/2}.
\]
The first inequality uses an orthonormal eigenbasis. The second
is the exponential Markov estimate optimized at the lower
tail. For \(R=h^\rho\) in R466 this bound tends to zero when
\(h\) is of order \(1/\log L\). It also tends to zero for
fixed \(R\) whenever \(hL^3\to\infty\).
The lattice sums of \(\omega^{-1}\) and \(\omega^{-2}\),
normalized by \(L^3\), are bounded by summing spherical
shells. It follows that \(\|X\|_2^2/(hL^3)\) concentrates in
quadratic mean around a strictly positive limiting constant.
The variance uses \(2\operatorname{Tr}C^2\).

## 2. Pointwise shrinking cutoff

In one color, pack \(M=L\lfloor L/2\rfloor^2\) edge-disjoint
elementary plaquettes of one orientation. Their normalized
edge circulations \(v_p=d_1^*e_p/2\) are orthonormal in the
nonconstant transverse space. The vector of projections
\(\langle v_p,X\rangle\) is Gaussian with covariance at least
\(h/(4\sqrt3)\) times the identity. Split off a common independent
product Gaussian of that variance. Conditional on its residual,
each shifted one-coordinate interval of radius \(2R\) has
probability at most that of the centered interval. Since a
link-coordinate supremum at most \(R\) forces each circulation
to be in that interval,
\[
 \Pr(\|X\|_\infty\le R)
 \le
 \left[1-2\bar\Phi\!\left(\frac{2R}{\sqrt{h/(4\sqrt3)}}\right)\right]^M .
\]
The Gaussian tail yields, for any fixed \(\epsilon\in(0,1)\),
\(\|X\|_\infty\ge(1-\epsilon)\sqrt{h\log M/(8\sqrt3)}\) with
probability tending to one. The union bound with the single-link
variance bound \(Ch\) gives the matching order
\(O_{\Pr}(\sqrt{h\log L})\). The argument uses the actual
transverse covariance, without treating different links as
independent.

## 3. Three-dimensional means and local curvature

For the arithmetic mean of a single link orientation over a cube
of side \(b\), the variance is
\[
 \frac{h}{2L^3}\sum_{k\ne0}\frac{P_{ii}(k)}{\omega(k)}
 \prod_{j=1}^3
       \left|b^{-1}\sum_{\ell=0}^{b-1}e^{\mathrm{i}\ell k_j}\right|^2,
\]
where \(P(k)\) is the transverse projection. The variance is
of order \(h/b^2\) uniformly for \(1\le b\le\eta L\) with
any fixed \(\eta<1\). For the upper bound, below frequency
\(1/b\) use the shell sum and filter magnitude at most one.
Above frequency \(1/b\), \(1/\omega\le Cb\) and Parseval
gives \(b^{-3}\). For the lower bound at small \(b/L\)
use a transverse wedge of order \((L/b)^3\) frequencies of
size \(1/b\) with each argument \(bk_j\) small. The projection
and filter factors are then bounded below. For \(b/L\)
bounded away from zero use a fundamental mode in a direction
perpendicular to the measured component. Its filter is
bounded below by a positive constant depending on \(\eta\).
Multiplying the mean by \(b\), as in the linear coarse link
built from a volume average, restores variance of order
\(h\). A straight-line integral has a different filter and
variance of order \(hb\).

Local Gaussian curvature still has a useful sparse-event
estimate. As an operator on plaquette fields,
\(\operatorname{Cov}(d_1X)\le h\sqrt3\,I\). Compress to any
deterministic list of \(n\) plaquettes, with three components per
face. Its Gaussian squared norm has exponential moment at
parameter \(1/(4h\sqrt3)\) bounded by \(2^{3n/2}\). Thus the
probability that every face in that list has curvature norm
at least \(R\) is at most
\[
 [2^{3/2}\exp(-R^2/(4h\sqrt3))]^n .
\]
Counting a connected set by a fixed depth-first walk on the
bounded-degree face graph bounds the probability of a connected
bad set of size \(n\) by \(CL^3[C'\exp(-R^2/(4h\sqrt3))]^n\).
With \(h\) of order \(1/\log L\) and \(R=h^\gamma\) for
\(0<\gamma<1/2\), the largest connected bad set is at most
of order \((\log L)^{2\gamma}\) with probability tending to one.
This type of local estimate can coexist with the failure of the
global pointwise cutoff.

These are statements about the transverse quadratic probability
law and the R466 harmonic trial, with no inference about the
nonlinear rotor eigenstates. Bałaban's separate large- and
small-field regions provide the established multiscale context.
See J. Dimock, *The Renormalization Group According to Balaban*,
arXiv:1108.1335, for that framework. The circulation and volume
mean estimates were independently derived in a second Codex
calculation. No numeric measurements enter the bounds.
