# YM-R158 | Four time harmonics control the action response

## Result

Here is a sufficient estimate using four susceptibilities of the **short periodic strip**. Their linear combination cancels the coincident-step variance exactly. A spatial sum with a sixth power of the time distance on that strip controls the combination. It suffices to bound the integral of the square root of this moment by a constant times the mesh denominator, uniformly for arbitrarily large fixed multiples of that denominator. The constant can be arbitrarily large if the same constant works at the larger lengths. There is a separate one-sided improvement using the equality of electric and magnetic means on the cube.

## Labels

**conjectured** for the new paper inequalities and the physical application. Use the paper transfer identification of YM-R149 and YM-R155, the finite growth comparison of YM-R134L and the signed identity of YM-R154. YM-R157 gives a formal version of the latter for the normalized finite integrals. The needed uniform moment estimate is open. The four-mode combination and the electric versus magnetic subtraction arose in a separate Codex calculation.

## Evidence

### 1. The opposite covariance of a single step

Take an even short time \(b\ge512\), all spatial sides \(2b\), \(V=(2b)^3,\ N=6V=48b^3\). Work at a common bare \(t\ge0\). Write \(F_s=e_s\) for the **single-step** price in YM-R155 §1, averaged over the spatial slice. Thus the action is \(N\sum_s F_s\), with each spatial face given half weight on each of the two adjoining steps. We use positivity as an operator at \(t\ge0\), real symmetric marked kernels by step reversal, the Hilbert–Schmidt regularity and periodic trace identities in YM-R155 §1, and \(K'=2Nb(p_C-p_S)\) from differentiating those finite integrals. All individual finite-volume moments in sections 1 and 2 are continuous in \(t\) by compactness and a common bounded integrand on compact parameter intervals. The means are \(p_S,p_C\) on periods \(b,2b\) respectively. Put
\[
 c_d=\operatorname{Cov}_S(F_0,F_d),\qquad
 K=2\log Z_b-\log Z_{2b},\quad Z_m=\operatorname{Tr} T^m .
\]
Use the symmetric step \(T\) and marked step \(B\) there, including the integration over shared time links within each step. With \(J=B-p_S T\), for \(1\le d<b\),
\[
 c_d=Z_b^{-1}\operatorname{Tr}(J T^{d-1} J T^{b-d-1})
     =Z_b^{-1}\sum_{i,j}|J_{ij}|^2\lambda_j^{d-1}\lambda_i^{b-d-1}
     \ge c_{b/2}\ge0 .                                               \tag{1}
\]
Indeed time-link variables of different steps are independent conditionally on the spatial slices. Adjacent marks may share a spatial slice, which is integrated once. Use a real eigenbasis including the kernel, interpret the zeroth power as identity and pair each \(i,j\) with \(j,i\) by arithmetic and geometric means. The Hilbert–Schmidt norm of \(J\) and boundedness of \(T\) justify the sums. We have made no replacement of \(c_0\) by a product of two kernels.

Only positive eigenvalues contribute to the two means. Put
\(\pi_i=\lambda_i^b/Z_b,\ P=\sum\pi_i^2=e^{-K}\) and \(z_i=J_{ii}/\lambda_i\) on this support. Then
\[
 p_C-p_S=\sum_i\pi_i(\pi_i/P-1)z_i,\qquad
 \sum_i\pi_i z_i^2\le c_{b/2},\qquad
 \sum_i\pi_i(\pi_i/P-1)^2\le e^{K/2}-1.
\]
The first formula uses \(\sum\pi_i z_i=0\), and the last uses \(\max\pi_i\le\sqrt P\). Hence with \(\Psi(x)=\arccos(e^{-x/4})\),
\[
 |K'|=2Nb|p_C-p_S|\le 2Nb\sqrt{(e^{K/2}-1)c_{b/2}},\qquad
 |(\Psi(K))'|\le \frac{Nb}{2}\sqrt{c_{b/2}}\quad(K>0).             \tag{2}
\]
One can integrate the second inequality through zeros by first using \(\Psi(K+\epsilon)\). This proof needs no multiple-of-four condition and no basis derivatives. It is the single-step version of the two-step inequality of YM-R155. Both are valid with their own marks.

### 2. A positive contrast of four susceptibilities

Set \(X_s=N(F_s-p_S)\) and on this same short strip define
\[
 H_m=\mathbb E_S\left|\sum_{s=0}^{b-1} e^{2\pi i m s/b} X_s\right|^2,\quad
 G_3=H_0-\tfrac32 H_1+\tfrac35 H_2-\tfrac1{10} H_3 .
\]
These are variances of the modulated total action. Equivalently use the sum of the second directional derivatives of log partition for cosine and sine sources on the steps. For \(m=0\) the sine term vanishes. The coefficient at distance \(d\) is
\[
 w_d=1-\tfrac32\cos q+\tfrac35\cos(2q)-\tfrac1{10}\cos(3q)
     =\tfrac{16}{5}\sin^6(q/2),\quad q=2\pi d/b .
\]
Thus \(w_0=0\), \(w_d\ge0\) and \(\sum_{d=0}^{b-1}w_d=b\). Stationarity and (1) give
\[
 (Nb)^2 c_{b/2} \ \le\ G_3=bN^2\sum_{d=1}^{b-1}w_dc_d
 \ \le\ \frac{768\pi^6}{5b^2}\, A_3,\qquad
 A_3=N\sum_{d=1}^{b-1}\min(d,b-d)^6 c_d .                           \tag{3}
\]
The last inequality uses \(\sin(\pi d/b)\le\pi\min(d,b-d)/b\) and \(N=48b^3\). In particular, with \(D=\pi^3\sqrt{192/5}\),
\[
  |\Psi(K(t))-\Psi(K(s))|
    \le \tfrac12\int_s^t\sqrt{G_3(u)}\,du
    \le \frac{D}{b}\int_s^t\sqrt{A_3(u)}\,du,\qquad s\le t.          \tag{4}
\]
The contrasts need a common ensemble and parameter. A collection of independent upper bounds on the four \(H_m\) does not control the cancellation.

The normalization of \(A_3\) can be read without plane averages. By spatial translation,
\(N c_d=6\sum_y\operatorname{Cov}_S(e_0(0),e_d(y))\)
with the local single-step prices of YM-R155. Positivity in (1) concerns the sum over \(y\). No sign of each term is assumed. The sixth power removes contact sensitivity at small time distance in the rescaled sum. It gives no automatic bound on distances tending to zero in physical units.

### 3. One concrete sufficient estimate with slack in the coefficient

For each regulator \(r\) use \(M=M(r)\to\infty\) and \(\beta=\beta(r)\ge0\), as in YM-R154. For an unbounded set of **fixed** positive integers \(L\), suppose that at \(b=2LM\), on frequent hits for this \(L\),
\[
             \int_0^\beta\sqrt{A_3(t)}\,dt\le C M .                 \tag{5}
\]
The finite \(C\) must be independent of these \(L\) and their hits. It is enough for the right side to be \(C_L M\) with \(C_L/L\to0\) along that set. Choose **one** such \(L\) so \(DC_L/(2L)\le\Psi(1/17)\). From \(K(0)=0\) and (4) we get \(K_b(\beta)\le1/17\) frequently. This is YM-R154 §2 condition 2, implying the six-percent test at some fixed integer multiplier. Frequency here means arbitrarily large returned periods each with arbitrarily fine hits, and the change from bounded physical width to a fixed integer length uses the imported implication 2 to 3 of YM-R154. No intersection over frequent sets is made. Sufficient for a single chosen \(L\) is the stated quantitative inequality with that \(C_L\).

For example if \(M>1,\ \beta>0,\ \beta/\log M\le A\), the pointwise bound \(A_3(t)\le C_0^2 M^{2t/\beta}\) suffices for (5) with \(C=C_0 A\) by direct integration. One can also work with \(A_3\le C_0^2 R(t)^2\) for **any** nonnegative function with \(\int_0^\beta R\le C_1 M\) uniformly. These are sufficient bounds. In particular choosing a linear interpolation of the logarithmic scale has no special physical status.

### 4. A signed improvement from the cube

There is an independent improvement if the opposite covariance matrix is anisotropic. Define \(E\) to be the mean of the three mixed prices and \(M_{\rm mag}\) the mean of the three spatial prices averaged across the two endpoint slices. Put \(F=(E+M_{\rm mag})/2,\ H=(E-M_{\rm mag})/2\). Both are symmetric one-step marks. Let \(h=\mathbb E_S H\), and write \(A,B_0,C\) for the opposite covariances of \(F,F\), of \(F,H\), and of \(H,H\). Permutation symmetry of the isotropic cube gives \(\mathbb E_C H=0\). Applying the diagonal proof of (2) to every real linear combination gives
\[
 \begin{pmatrix}d\\-h\end{pmatrix}
 \begin{pmatrix}d&-h\end{pmatrix}
 \ \preceq\ \xi \begin{pmatrix} A&B_0\\B_0&C\end{pmatrix},
 \qquad d=p_C-p_S,\quad \xi=e^{K/2}-1 .                            \tag{6}
\]
The matrix on the right before multiplication by \(\xi\) is positive semidefinite by (1). If \(C=0\), then \(B_0=h=0\) and use (2). If \(A=0\), then \(d=0\). Otherwise, when \(C>0\),
\[
 h^2\le \xi C,\qquad
 |d+B_0h/C|^2\le(A-B_0^2/C)(\xi-h^2/C).
\]
For example apply (6) to the orthogonalized marks \(F-(B_0/C)H,H\), then use the determinant when \(\xi>0\). The \(\xi=0\) case follows directly. This is a **signed** displacement of the center of the allowed interval for \(d\).

On \(0<K\le1/17\) put \(\xi_0=e^{1/34}-1,\ \rho=h^2/(\xi_0 C)\). An observation with \(\rho>1\) is incompatible with this band. If \(h\ne0\) and \(u=\operatorname{sgn}(h)B_0/\sqrt{AC}\ge0\), then
\[
    (\Psi(K))'\le\frac{Nb}2\sqrt A
       \left(\sqrt{1-u^2}\sqrt{1-\rho}-u\sqrt\rho\right).            \tag{7}
\]
Indeed replace \(\sqrt\rho\) in the bracket first by \(|h|/\sqrt{\xi C}\), then use that the bracket decreases in this variable. In particular \(u^2+\rho\ge1\) forces a nonpositive response under these sign and band assumptions. If \(h=0\), simply use \(\sqrt{A-B_0^2/C}\) in (2). For an uncontrolled sign one can always revert to (2). All quantities in the right side of (7) come from the strip. No general sign assumption is made.

One may use (7) in a sufficient test as follows. Take the positive part of its right side where applicable, use zero for \(A=0\), and use the corresponding nonnegative bounds above in the other cases. Set the bound to zero when \(\rho>1\), which is impossible in the tested band. If the integral of this nonnegative strip bound is **strictly** below \(\Psi(1/17)\), a first hit of the cap cannot occur. Otherwise integrate up to that first hit from the last preceding zero of the cost, taking the lower integration limit from within the positive interval. Continuity gives a contradiction. The strict version avoids any need for control after a hit.

## Not done / not checked

GAP: (5) would require a uniform short-torus estimate of a spatial sum and a time integral of bare action covariances. Limits of selected, normalized, separated point functions alone do not furnish such an estimate. No proof that (7) is substantially smaller than (2) at the required scales. No measured data, kernel check of these reductions or proof of the seed.

## Resume here

Try to control the four-mode contrast before estimating each variance separately. In the spatial sum split the short distances from separations comparable to \(b\), and pay for both. Track any volume-dependent loss in the coefficient of (5).
