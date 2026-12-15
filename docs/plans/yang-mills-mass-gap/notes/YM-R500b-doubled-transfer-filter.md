# YM-R500b. Folded shell bound on a doubled transfer space

## Result and labels

The derivation below is **conjectured** pending independent source
review. The positive rational filter of R500 has a direct operator
representation on the doubled transfer space, including the exact
lattice folding weight and both mark orientations. A positive floor
on the inverse denominator gives a regularized comparison with an
approximate transfer. The bias is controlled by the same marks with
one fewer time step in each pad.

## 1. Exact representation

Take \(0\le T\le I\) self-adjoint on the physical space. Work first
in finite dimension. Let \(A\) be the same mark as in R500, with
residual time \(U=Na\), and let each pad \(d_0\) equal \(ba\) for an
integer \(b\ge1\). Keep the ordinary common normalization \(Z(P)>0\)
at the original total period \(P\). Write
\[
 R=T\otimes I,\quad S=I\otimes\overline T,\quad F=RS,\quad
 c=a^2\kappa^2>0,\qquad D=(R-S)^2+cF.
\]
Let \(X=cF/D\) by joint functional calculus on \(D>0\), and set
\(X=0\) where \(D=0\). Then \(0\le X\le I\). Write
\[
 H_N=(R+S)\sum_{j=0}^{N-1} R^{N-1-j}S^j
     =\sum_{j=0}^N h_j R^{N-j}S^j,\qquad
 h_0=h_N=1,\quad h_j=2\ \ (0<j<N).
\]
Every summand is positive.

For an ordered eigenpair with eigenvalues \(x,y>0\), the folded
transform of R500 uses \(q=\min(x,y)/\max(x,y)\).
The folded mass without the mark coefficient is
\((xy)^b\max(x,y)^N\). The multiplier \(X\) at this pair is
\(\kappa^2/(\kappa^2+u^2)\), since
\(a^2u^2=(x-y)^2/(xy)\).
Multiplying \(\max(x,y)^N\) by the anchor kernel gives
\[
 a\frac{(x^2-y^2)(x^N-y^N)}{(x-y)^2+cxy}
   =a(1-X)H_N(x,y).                                      \tag{32}
\]
The first equality follows from clearing the powers of
\(\max(x,y)\) in \((1-q^2)(1-q^N)/(1+q^2-q(2-c))\).
For equal positive eigenvalues \(X=1\), so (32) is zero
and removes every zero difference, including degeneracies.
With exactly one zero eigenvalue the factor \(F^b\) removes the
pair. With both eigenvalues zero, \(D=0\) and the pair again vanishes.

For \(v=\operatorname{vec}A\) in the eigenbasis, summing the diagonal
entries of (32) against \(|v_{ij}|^2=|A_{ij}|^2\) over all ordered
pairs produces \(|A_{ij}|^2+|A_{ji}|^2\) once per unordered
pair. Energies of equal eigenvalue have already been removed.
This counts exactly the folded measure of R500. In particular, if
\(\mu\) is the anchored positive measure and \(f\ge0\), then
\[
 \int f(z)\,d\mu(z)
 =\frac{a}{Z(P)}
    \langle v,F^b H_N (I-X)f(X)v\rangle .                \tag{33}
\]
At \(f(z)=(1+t_m z)^{-1}\), (33) gives the nonzero-mode reading
\(S_m\). At \(f=p/Q\) it gives the positive rational upper
certificate before dividing by the shell weight \(w_*\).
The padded formulas also follow by summing over finite spectral
subsets when the relevant positive marked sums converge.

## 2. Filtering, approximation, and inverse floor

Use \(g(z)=(1-z)p(z)/Q(z)\), and denote its supremum on
\([0,1]\) by \(M_g\). Let \(P_1(z)=(1-z)p(z)\). For positive
contractions \(V,W\) a valid operator Lipschitz constant is
\[
 L_g=\sum_{j\ge1} j\,|[z^j]P_1(z)|
           +\|P_1\|_{\infty,[0,1]}\sum_i t_i .
\]
Indeed, telescope powers in the polynomial and telescope the
product \(Q(V)^{-1}=\prod_i(I+t_iV)^{-1}\) of contraction
resolvents. The resolvent identity on each factor bounds its
difference by \(t_i\|V-W\|\). Thus
\(\|g(V)-g(W)\|\le L_g\|V-W\|\), even when \(V,W\) do
not commute.

Define \(X_\varepsilon=cF(D+\varepsilon I)^{-1}\) for
\(\varepsilon>0\). Replacing \(X\) by \(X_\varepsilon\) in
(33) with \(f=p/Q\) means evaluating \(g(X_\varepsilon)\)
in place of \(g(X)\). The scalar bound
\[
 F^b|X-X_\varepsilon|
       \le (\varepsilon/c)F^{b-1}
\]
follows from \(D\ge cF\). At \(F=0\) the left side is zero.
Use the identity operator for \(F^0\) when \(b=1\).
Writing \(\mathcal I\) for the filter integral and
\(\mathcal I_\varepsilon\) for this replacement gives
\[
 |\mathcal I-\mathcal I_\varepsilon|
 \le \frac{aL_g\varepsilon}{c Z(P)}
    \langle v,F^{b-1}H_Nv\rangle.                        \tag{34}
\]
The right side is a positive sum of ordinary paired mark traces
with one step removed from each pad and the original denominator
\(Z(P)\). In an infinite discrete spectrum this shortened sum must
be finite. In the native limit it needs a bound appropriate to
the requested precision. Regularization can leave a spurious
equal-energy contribution controlled by (34).

Now take a positive contraction \(\widetilde T\) on the same space
with \(\|\widetilde T-T\|\le\delta\). Define the corresponding
doubled operators with tildes and use the same positive floor.
The differences obey
\[
 \|F-\widetilde F\|\le 2\delta,\qquad
 \|D-\widetilde D\|\le(4+2c)\delta,\qquad
 \|X_\varepsilon-\widetilde X_\varepsilon\|
        \le (4+4c)\delta/\varepsilon.                   \tag{35}
\]
For the last inequality, multiply the difference on the right by
\(D+\varepsilon I\) to obtain
\(c(F-\widetilde F)-\widetilde X_\varepsilon(D-\widetilde D)\);
use \(\|\widetilde X_\varepsilon\|\le1\). The inverse norm in
this argument is at most \(1/\varepsilon\).

One can allocate \(j\) of the \(b\) pad steps on each side to
forming the input vector \(\psi=F^{j/2}v\), for
\(0\le j<b\), and compare to a supplied vector
\(\widetilde\psi\) with \(\|\psi-\widetilde\psi\|\le e_\psi\).
This allows the unpadded mark to be outside Hilbert–Schmidt space
if the shortened padded vector is in that space.
Set \(k=b-j\). The regularized quadratic form on \(\psi\) uses
\(K=F^kH_Ng(X_\varepsilon)\). By telescoping positive powers,
\[
 \|H_N\|\le2N,\qquad
 \|F^kH_N-\widetilde F^k\widetilde H_N\|
                 \le 2N(2k+N)\delta .
\]
Thus
\[
\begin{aligned}
 &\big|\langle\psi,K\psi\rangle
          -\langle\widetilde\psi,\widetilde K\widetilde\psi\rangle\big|\\
 &\quad\le 2N M_g(\|\psi\|+\|\widetilde\psi\|)e_\psi
   +2N\|\widetilde\psi\|^2\delta
       \left[(2k+N) M_g+(4+4c)L_g/\varepsilon\right].       \tag{36}
\end{aligned}
\]
The error on the integral from (36) includes the factor \(a/Z(P)\).
If the normalization is computed, its certified interval must
also be propagated. The two pads in (34) offset the small product
of transfer eigenvalues in the inverse estimate. Equation (36)
still needs control of the normalized input norm, approximation
errors and resolvent implementation. In particular \(c=a^2\kappa^2\)
shrinks at fixed physical \(\kappa\).

## 3. Tensor contraction residual

Equation (33) with \(f=p/Q\) evaluates
\(a/Z(P)\) times the squared norm of
\[
 W=\sqrt{g(X)}\,\sqrt{H_N}\,F^{b/2}v .
\]
The square root factor can be replaced in this norm by
\[
 q_n(X)\,Q(X)^{-1/2}(I-X)^{1/2},\qquad q_n(z)^2=p(z).
\]
All factors commute. This gives the actual filtered vector for
which a tensor implementation can certify a joint residual.
For an orthogonal projector \(\Pi\), an approximate vector
\(\widehat W\) in its image, and bounds
\(\|\Pi W-\widehat W\|\le r_{\rm in}\) and
\(\|(I-\Pi)W\|\le r_{\rm out}\), its norm squared is at most
\((\|\widehat W\|+r_{\rm in})^2+r_{\rm out}^2\).
The discarded norm is measured after applying the filter.
If a regularized approximate transfer is used, (34)–(36) are
additional errors. A small discarded weight for the vacuum
or an unfiltered correlation does not supply \(r_{\rm out}\).

## Scope

These identities apply at finite regulator and describe which
errors a tensor calculation must certify. To reach the physical
shell one needs uniform or suitably scaled bounds for these
normalizations, marked norms, and residuals in the native limits.
