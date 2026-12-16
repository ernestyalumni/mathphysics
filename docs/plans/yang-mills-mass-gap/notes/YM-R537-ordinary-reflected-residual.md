# YM-R537. A local coarse prediction for ordinary low-energy vectors

Assume the one-step annealed conditional estimates of R535.
Keep the ordinary positive Wilson transfer on a fixed transverse
section when first taking its temporal vacuum limit. Let \(f\)
be a bounded, real, gauge-invariant spatial plane mark, invariant
under time reflection through its own plane. Write \(a\) for
the fine spacing, so the coarse time step is \(2a\). This
packet concerns admissible transverse sections
\(\log V\le\theta\beta\), with \(\theta\) from R535.

For a window of radius \(R\) coarse steps, let
\(F_R=\mathbb E[f\mid W|_{[-R,R]}]\) in the *ordinary*
Wilson vacuum. It is a bounded coarse-only mark supported in
that temporal window, with the whole transverse section included.
Define the residual \(h_R=f-F_R\). The reflected-slab vector
of \(h_R\) has norm at most
\[
    \|v(h_R)\|^2\le C\|f\|_\infty^2 e^{-c(R-C_0\beta)_+}.       \tag{1}
\]
The estimate has no beta-dependent floor. In particular, increasing
the radius by a sufficiently large multiple of \(\log(1/a)\)
allows a specified polynomial normalization of the mark, when
the transverse admissibility condition still holds.

## 1. Exact residual separation and its local replacement

Work first in a period of \(M>4R\) coarse time steps with even \(M\). Write
\(F_\infty(W)=\mathbb E[f\mid W]\) in that finite-period
ordinary law. Its residual at separation \(r\) satisfies the
exact identity
\[
 \mathbb E[(f_0-F_{\infty,0})(f_r-F_{\infty,r})]
                 = \int \operatorname{Cov}_{\nu_W}(f_0,f_r)
                                                         \,d\bar\nu_\beta .
                                                                    \tag{2}
\]
R535 bounds the absolute right hand side by the sum of the two
arc estimates. Replacing one \(F_\infty\) by \(F_R\) in
each factor changes the mean product by at most
\(2\|f\|_\infty \mathbb E|F_\infty-F_R|\) per replacement.
R535 (4) bounds each difference. At \(r=2R\) the finite
two-arc and window estimates give
\[
 \big|\mathbb E[h_{R,0}h_{R,2R}]\big|
        \le C\|f\|_\infty^2 e^{-b\beta n_R},\qquad
        n_R=\max(0,\lfloor R/(2k+1)\rfloor-1).
\]
Both arcs are at least \(2R\). The proof only uses the
finite-period conditional expectation on the full coarse field.
It does not require existence or reflection positivity of an
infinite-time residual process conditioned on the full history.
Since \(k=\lceil A\beta\rceil\), the displayed upper bound
implies the right hand side of (1) for some \(c,C_0>0\).

At fixed transverse geometry, \(\beta,R\), ordinary bounded
finite-slab laws converge in total variation as
\(M\to\infty\) to the vacuum laws. For example use the
ordinary positive integral transfer, whose largest eigenvalue
is simple, and the trace-norm convergence of powers of the normalized
transfer on the complementary time interval. The operator with a bounded slab insertion
has kernel dominated in absolute value by the insertion bound
times the unmarked slab kernel, so this convergence is uniform
over cylinder tests of norm at most one. The joint laws of
\(f,W|_{[-R,R]}\) and the larger reflected slab also converge
in TV. Conditional expectations against these local coarse
data converge in \(L^1\) in the following sense. For two
finite-window laws \(P,Q\), subtract their signed \(f\)-weighted
coarse marginals, then subtract their ordinary coarse marginals
multiplied by the bounded \(Q\)-conditional expectation.
The resulting signed measure on the coarse window is their
conditional-expectation difference integrated against \(P_W\).
Its total variation norm is bounded by \(2\|f\|_\infty\)
times the norm of \(P-Q\). This transfers the finite-period
residual bound to the vacuum \(F_R\) used above.

## 2. Spectral and physical consequence of the reflected slab

The straight blocking observations in a time window are
measurable within that fine window and transform covariantly
under time reflection. Both the bounded \(f\) and \(F_R\)
are gauge invariant and reflection covariant in the same
sense, since the ordinary measure has these invariances and
conditional expectation commutes with them. Translate
\(h_R\) by \(R\) so it lies in the positive half of the
fine lattice. Its reflected-square Osterwalder–Schrader
inner product is exactly the covariance at center separation
\(2R\) just bounded. It is nonnegative and equal to the
squared norm of its slab vector. This gives (1) using
ordinary Wilson reflection positivity. Gauge-invariant
bounded measurable cylinder marks are allowed by approximation
in the finite-window \(L^2\) norm. If needed, choose the conditional
version by coarse gauge and center-reflection averaging. The mean of \(h_R\) is
zero, so its slab vector is vacuum orthogonal.

For the ordinary coarse-step normalized transfer \(T\), let
\(P_\Lambda=\boldsymbol1_{[e^{-2a\Lambda},1]}(T)\). With the
plane state \(u_f=(f-\mathbb E f)\psi_0\) and \(v(F_R)\) the
centered reflected-slab vector of the coarse prediction in
the same placement, linearity and time translation give
\[
     v(h_R)=T^R u_f-v(F_R).
\]
Thus on the fixed physical band \([0,\Lambda]\),
\[
  \|P_\Lambda u_f-T^{-R}P_\Lambda v(F_R)\|
        \le e^{2a\Lambda R} C^{1/2}\|f\|_\infty
                                e^{-c(R-C_0\beta)_+/2}.           \tag{3}
\]
The inverse power is restricted to the displayed positive
spectral band, where its norm is at most \(e^{2a\Lambda R}\).

If \(a\beta\to0\), take
\(R=\lceil C_0\beta+D\log(1/a)\rceil\). Its physical time
thickness tends to zero. For \(|Z(a)|\le C_Z a^{-s}\)
and uniformly bounded \(\|f\|_\infty\), the squared
normalized error in (3) tends to zero whenever \(cD>2s\).
For a mark supported in a wider fixed coarse-time band,
one can ask for the same bridge bound with the window
buffer outside that band; the plane statement is what is
proved here.

This implements the reflected comparison of R506 and R507
with an adjustable temporal margin on the controlled
sections. The size restriction may exclude a fixed positive
physical transverse volume at the proposed running coupling. For
\(\beta\sim B\log(1/a)\) and fixed positive spatial side, the
size requirement needs \(\theta B\ge3\), with strict inequality
sufficient for the leading terms.
Also \(F_R\) is time-local on the window and depends on
coarse data across the full spatial section. Equation (3)
therefore does not establish a native local physical mass
gap. It identifies only which ordinary low-energy vectors
are approximated by this family of coarse-only observables.
The spectrum of those observables is still the remaining
input. Independent audit is pending.
