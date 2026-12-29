# YM-R471c. The remaining short seam estimate for a smoothed thermal test

## Result

A positive seam smoothing can move the original thermal test to a
small-parameter interval. The unsmoothed test follows from a
one-sided kinetic contrast on that interval, and only on a fixed
active band of thermal costs. Control of every seam time beyond the
natural plaquette scale alone is insufficient. This paper reduction
can be used with Astra's proposed growing-coupling outer estimate
once that estimate is checked. It does not rely on the outer estimate
as an established theorem.

## The signed seam derivative

Fix the Wilson transfer \(T\) at its issued coupling and matched
spatial section. Let \(A\ge0\) be the generator of a proposed
self-adjoint positive semidefinite seam smoothing. Define
\[
 B_t=e^{-tA/2}T^m e^{-tA/2},\quad
 \rho_t=B_t/\operatorname{Tr}B_t,\quad
 K(t)=2\log\operatorname{Tr}B_t-\log\operatorname{Tr}B_t^2 .
\]
Here \(t\) is the seam parameter, not physical Euclidean time.
At \(t=0\), \(K(0)=K_m\) is the original short/cube contrast.
At fixed cutoff \(T^m\) is positive trace class; the contraction
semigroup gives trace-norm continuity at zero by finite-rank
approximation. For \(t>0\), \(Ae^{-tA/2}\) is bounded.
Differentiating \(B_t\) and cycling the factored trace gives
\[
           -K'(t)=2\left[
                \operatorname{Tr}(A\rho_t)
                   -\frac{\operatorname{Tr}(A\rho_t^2)}
                               {\operatorname{Tr}\rho_t^2}\right]. \tag{1}
\]
The traces with \(A\) can be read as nonnegative forms with
\(A^{1/2}\) on the ends. Equation (1) holds without a commutation
assumption on \(A,T\).

Let \(p_i\) be the eigenvalues of \(\rho_t\), counted with multiplicity,
\(p_0\) the largest, and \(P_2=\sum_i p_i^2\). Write
\(a_i=\langle i,Ai\rangle\) for eigenvectors with \(p_i>0\).
The coefficients \(p_i(1-p_i/P_2)\) sum to zero.
For an active cost \(K(t)\le0.061\), \(P_2=e^{-K(t)}>1/2\).
Then \(p_0\ge P_2\), and \(p_i\le1-p_0<P_2\) for every
\(i>0\). Hence the exact signed form and a sufficient bound are
\[
  -K'(t)=2\sum_{i>0}p_i(1-p_i/P_2)(a_i-a_0),\qquad
  (-K'(t))_+\le2\sum_{i>0}p_i(a_i-a_0)_+ .                       \tag{2}
\]
This records the desired excited kinetic excess, with its
multiplicities and common vacuum subtraction. A bound on one
matrix element of the generator gives no bound on this sum.

## The active short interval

Suppose for every fixed \(c>0\) the outer branch of a proof gives
\(K(c/\sqrt\beta)\to0\) on the actual matched sequence.
Use \(u=\sqrt\beta\,t\). It then suffices to prove, uniformly there,
\[
    \frac{(-K'(u/\sqrt\beta))_+}{\sqrt\beta}
                  \le C u^{-\alpha}
   \quad\text{for }0<u\le c_0,\quad 0.0305<K(u/\sqrt\beta)<0.061 ,
                  \qquad \alpha<1 .                            \tag{3}
\]
Choose a fixed \(c>0\) with \(c\le c_0\) and
\(C c^{1-\alpha}/(1-\alpha)<0.0305\).
If the cost started at or above \(0.061\) and ended below
\(0.0305\), its first descent through this band would consume at
least \(0.0305\) of negative variation. This follows by continuity
even if the cost is not monotone. The bound (3) contradicts that
descent. This is the active-band argument of
[YM-R157 §2](YM-R157-signed-wilson-action.md) applied to the
distinct seam parameter and with the corresponding derivative
sign. One only needs a one-sided integrated bound in place of
the displayed power envelope.

For a control let \(P_0\) average the two equally weighted states.
Take \(T^m=P_0+r(I-P_0)\) with fixed \(0<r<1\), and
\(A=\beta(I-P_0)\). The transfer and \(e^{-tA}\) have strictly positive symmetric
Markov kernels at positive time. Then
\[
 K(t)=2\log(1+r e^{-\beta t})-\log(1+r^2 e^{-2\beta t}).
\]
For each fixed \(c>0\), both \(K(c/\sqrt\beta)\) and all remaining
absolute variation tend to zero. Yet \(K(0)\) is fixed and can
exceed \(0.061\). This is a test of the proposed inference for
positive transfers, with no claim about Wilson dynamics.

The open input is the bound (3) on the excess in (2), or another
directed short-seam estimate on
the actual rooted Wilson transfers. A finite certificate must
still be used along its matched ordered return. The companion
[continuum window budget](YM-R471b-continuum-window-budget.md)
gives a separate path that does not require a full short-box seed.
