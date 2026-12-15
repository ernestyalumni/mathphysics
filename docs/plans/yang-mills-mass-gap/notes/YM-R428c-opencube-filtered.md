# YM-R428c L5b. An adaptive subspace with a uniform trace-loss estimate

## Target

This is a conditional consequence of
[L5a](YM-R428c-opencube-gaussian.md). It concerns open
spatial SU(2) Wilson cubes. All transfer powers used
in the construction are **exact**. The result controls
both the whole omitted spectrum and amplification of
a vacuum error under repeated compression. It gives
a bound on total slice rank. It does not bound the
local bond dimension needed to implement the subspace.

Use the physical, color-invariant Hilbert space of L5a
in scaled chord coordinates. On it let K be the Wilson
step at equal beta t, extended by zero outside the chart,
and G the Gaussian transfer after projection. Write
\[
 \lambda_i=\lambda_i(K),\quad g_i=\lambda_i(G)/\gamma,
 \quad \gamma=\|G\|,\quad r_i=\lambda_i/\lambda_0,\quad
 \eta=L^5/\sqrt t.
\]
Use decreasing order with multiplicity, so \(r_0=g_0=1\).
Consider large L, any fixed \(a>0\), real \(p\ge aL\),
and \(\eta\le\eta_a\) for a sufficiently small positive
constant. In particular the following statements apply
along any sequence \(t/L^{10}\to\infty\). The path
integral uses integer p. Real p here denotes spectral
powers of positive operators.

Take the first R color-singlet Gaussian states including
the vacuum. Break ties by any orthonormal basis in the
degenerate eigenspace. Restrict them to the exponential
chart and apply k whole Wilson steps to **each** state,
then take their span \(S_{R,k}\). Orthogonalization is
immaterial to the subspace. If P projects onto this span,
write \(\nu_i=\lambda_i(PKP|_{S_{R,k}})\) and put
\[
 Z=\sum_i r_i^p,\qquad
 \mathcal R_{R,k}=\frac{\sum_{i<R}(\nu_i/\lambda_0)^p}{Z},
 \qquad
 \mathcal O_R=\frac{\sum_{i<R}r_i^p}{Z}.
\]
The numerator of \(\mathcal R\) uses a repeated one-step
compression. By min-max \(\mathcal O_R\) is the best
possible retention among rank R orthogonal subspaces.

There are constants b>0 and \(C_a<\infty\), independent
of R,p,L,t,k in this regime, for which
\[
 0\le\mathcal O_R-\mathcal R_{R,k}
 \le C_a\big[\eta+(p/L)\eta^2 e^{-2bk/L}\big],            \tag{1}
\]
\[
 \left|\mathcal O_R-
 \frac{\sum_{i<R}g_i^p}{\sum_i g_i^p}\right|\le C_a\eta. \tag{2}
\]
In particular one may use
\[
 k=\left\lceil\frac{L}{2b}\log_+(p/L)\right\rceil,\qquad
 \log_+(x)=\max(0,\log x).                              \tag{3}
\]
Even k=0 suffices at bounded p/L for the stated
asymptotics. At longer periods (3) bounds the second
term by \(C_a\eta^2\). This is a sufficient filtering
schedule. It makes no optimality claim on the depth.

## 1. A thermal bound uniform in the propagation time

L5a implies
\[
 \sup_i |r_i-g_i|\le C\eta/L,\qquad
 r_1,g_1\le e^{-b/L}.
\]
Indeed the ordered eigenvalues in units of \(\gamma\)
differ by \(O(\eta/L)\), and the Gaussian gap is
asymptotic to \(2\sqrt2\pi/L\). Fix b smaller than
this coefficient and take L large and \(\eta_a\)
small. For \(q=aL/2\ge2\), L5a also gives
\[
 \frac{\|K\|_q}{\lambda_0}\le
 \frac{\exp(C_a/q)+C_a\eta/L}{1-C\eta/L},
 \qquad
 \sum_i r_i^q+\sum_i g_i^q\le C'_a.
\]
Here and below constants may increase from line to
line. The qth power of the right hand quotient is
bounded since q is proportional to L. Applying the
mean value theorem to all **excited** entries gives
\[
 \sum_{i\ge1}|r_i^p-g_i^p|
 \le Cp(\eta/L) e^{-b(p-1-q)/L}
                  \sum_{i\ge1}(r_i^q+g_i^q)\le C_a\eta.  \tag{4}
\]
This is uniform for arbitrarily large p/L. The
normalized vacuum contributions coincide exactly.
This proves (2) by summation and division by the
two partition functions, each at least one. It
also proves an absolute error bound on the whole
vacuum-normalized trace. In particular
\[
 \left|2\log Z(p)-\log Z(2p)-
  \left(2\log Z_G(p)-\log Z_G(2p)\right)\right|
 \le C_a\eta,
\]
where \(Z_G(p)=\sum_i g_i^p\). No state count
is hidden in the error.

## 2. Chart restriction and powering

Write U for the span of the R selected Gaussian
eigenvectors, X for the orthogonal chart cutoff
and \(P_U\) for the projection onto U. The
vectors are finite Hermite sums times a common
nonvanishing Gaussian. A nonzero combination
cannot vanish on the entire open chart. Thus
\(XU\) has dimension R. The transfer is injective
on physical states inside the chart because the
Wilson temporal eigenvalues are strictly positive
at positive t and both magnetic half weights are
invertible at every fixed finite geometry. All
\(K^k XU\) still have dimension R.

Since \(K=XKX\), for any nonzero v in U,
\[
 \frac{\langle Xv,KXv\rangle}{\|Xv\|^2}
 \ge \frac{\langle v,Kv\rangle}{\|v\|^2}.
\]
For nonzero w inside the chart the Rayleigh
quotient of \(K^k w\) increases weakly with k.
This follows by weighting its spectral distribution
by \(\lambda^{2k}\), an increasing function of
\(\lambda\), or by moment log-convexity. Min-max
on the images of each trial subspace gives
\[
 \nu_i\ge\lambda_i(P_U K P_U|_U),\qquad
 0\le r_i-\nu_i/\lambda_0\le C\eta/L,\quad i<R.          \tag{5}
\]
For the second bound use L5a on both the whole
space and U, whose compressed G eigenvalues are
the first R exact Gaussian eigenvalues. On all
excited indices the same summation as (4), now
using (5), costs at most \(C_a\eta\). This part
works for any finite R, without an isolation
assumption at rank R.

## 3. Vacuum error

Let h be the normalized Gaussian vacuum,
\(A=K/\gamma\), \(r=\langle h,Ah\rangle\) and
\(P^\perp=1-|h\rangle\langle h|\). With
\(\delta=\|K-G\|/\gamma\le C\eta/L\), the off-diagonal
column at h has norm at most \(\delta\), and the
complementary compression has top at most
\(g_1+\delta\). Since \(r\ge1-\delta\), the separating
distance is at least \(c/L\) at small \(\eta\).
The two-block Schur complement at the largest
eigenvalue gives
\[
 0\le\lambda_0/\gamma-r\le C L\delta^2\le C\eta^2/L.
\]
This follows also by maximizing the two-dimensional
quadratic form with diagonal \(r,g_1+\delta\) and
off-diagonal \(\delta\).

Let \(w=Xh/\|Xh\|\). The chart comparison implies
\(1-\langle w,Kw\rangle/\lambda_0\le C\eta^2/L\).
If \(\alpha_i\) are the squared overlaps of w with
the Wilson eigenbasis, its first gap implies
\(\alpha_0\ge1-C\eta^2\ge1/2\). Consequently
\[
 1-\nu_0/\lambda_0
 \le\frac{\sum_{i\ge1}\alpha_i(1-r_i)r_i^{2k}}
          {\sum_{i\ge0}\alpha_i r_i^{2k}}
 \le (C\eta^2/L)e^{-2bk/L}.
\]
Bernoulli's inequality costs at most p times
this quantity for the pth power. Combining with
the excited sum and dividing by \(Z\ge1\) proves
(1). The large time factor occurs only with a
second-order vacuum defect and an explicit filter.

## 4. A rank bound from the thermal tail

For each Gaussian occupation pattern let
\(d=\sum_{k,h}n_{k,h}|k|\), with k the nonzero
spatial multiindex of L5a, h a transverse copy
and \(n_{k,h}\) the total occupation over three
colors. The color projection preserves these
totals. There is an absolute c>0 with
\(L\omega_k\ge c|k|\) for all L. Keeping each
pattern with \(d\le M\) requires at most
\[
 R(M)=\#\left\{(n_{k,h,j}): \sum_{k,h,j} n_{k,h,j}|k|\le M\right\}
\]
unprojected states, where k ranges over the
nonnegative integer octant with at least two
positive components, h over one or two transverse
copies and j over three colors. This finite count
is independent of L. For p>=aL the excluded
singlets have summed weight at most
\[
 e^{-acM/2}
 \prod_{k,h}(1-e^{-ac|k|/2})^{-3}\le C_a e^{-acM/2}.
\]
The top R(M) states can only improve upon this
trial count. Equations (1)–(3) therefore give
\[
 1-\mathcal R_{R(M),k}\le C_a(\eta+e^{-acM/2})
\]
with k from (3). The omitted mass is controlled
over the *whole* singlet spectrum. This is a
sufficient rank guarantee with a named choice of
subspace. The bound does not provide an efficient
tensor representation of the exact filtered vectors.
A practical implementation still needs to control
the approximation to each filtering step.

## 5. The aspect-ratio limit

If \(p/L\to u>0\) and \(\eta\to0\), the complete
normalized trace tends to the singlet Fock sum
with one-quantum factors \(e^{-\pi u |k|}\).
Indeed \(L\omega_k\to\pi |k|\) at each k.
A common finite subset \(d\le M\) has fixed
multiplicities once L is large enough. The preceding
summable tail allows first the limit on this subset
and then \(M\to\infty\), using (4). The sum of
the R largest weights converges too, since its
error under deletion of the tail is bounded by
the sum of the deleted weights, including ties.
Hence the repeated retention at fixed R with (3)
has the limit **sum of the R largest singlet weights
divided by the full singlet sum**.

For example at u=1/2 the limiting trace contains
the vacuum and six excited terms of weight
\(e^{-\sqrt2\pi}\). For the entropy
\(H_p=\log[Z(p)^2/Z(2p)]\), one has
\(H_p\ge\log Z(p)\) since \(Z(2p)\le Z(p)\).
Thus at L=2p growing with \(t/L^{10}\to\infty\),
\[
 \liminf H_p\ge\log(1+6e^{-\sqrt2\pi})>1/45.
\]
This transfers the [R80a](YM-R80a-open-cube.md)
fixed-box obstruction to this simultaneous growth
regime. The condition \(t/L^{10}\to\infty\), the
open boundary and the exact-step hypothesis are
substantive restrictions. The periodic
physical seed remains open.
