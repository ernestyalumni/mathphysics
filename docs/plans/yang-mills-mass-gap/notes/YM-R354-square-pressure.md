# YM-R354 | The Wilson pressure at periods of order the square root of the coupling

## Result

Consider fundamental \(SU(2)\) with periodic Wilson action \(S=\sum_p(1-\operatorname{Re} U_p)\) in unit quaternions and probability Haar. Use the notation and normalizations of YM-R346, in particular
\[
 \begin{gathered}
 N=B=(b,2b,2b,2b)\quad\text{or}\quad N=C=(2b,2b,2b,2b),
 \qquad W=\prod_iN_i,\quad q=9(W-1),\quad L=\log t,\\
 I_N=\int e^{-tS}\,dU,\qquad Z_N=I_N/j(t)^{3W},\qquad
 j(t)=\int e^{-t(1-\operatorname{Re}u)}\,du,\\
 c_H=(2\pi^2)^{-1},\qquad
 B_*(t)=3\log\!\left(\frac{c_H(2\pi/t)^{3/2}}{j(t)}\right)+\beta/t.
 \end{gathered}
\]
Here \(D_N\) is the ordinary scalar Laplacian determinant omitting zero and \(\beta\) is the common coefficient of YM-R340. We propose, for some fixed \(c_0>0\), all sufficiently large \(t\) and all integers
\[
                \sqrt L\le b\le c_0\sqrt t,\qquad d=b^2/t,
\]
that
\[
 \begin{aligned}
 \log Z_N
    &=WB_*(t)+\tfrac32\log W+\tfrac32 L-3\log D_N+\log L
                       +O(1+d\log(2b)+d^2 L),\\
 K_b=2\log Z_B-\log Z_C
    &=\tfrac32 L+\log L+O(1+d\log(2b)+d^2 L).
 \end{aligned}                                                       \tag{1}
\]
The error constants in (1) are uniform down to smaller choices of \(c_0\). The density constant below may depend on that final choice. Thus \(K_b/L\to3/2\) if \(b=o(\sqrt t)\) within the stated range, since \(d\log(2b)+d^2L=o(L)\). These errors need not themselves tend to zero. Decrease \(c_0\) if needed. Even on the upper edge we get \(L\le K_b\le 2L\). With \(b_0=\lfloor c_0\sqrt t\rfloor\), use the same-coupling spatial comparison of YM-R165 to conclude
\[
 \boxed{\displaystyle
        0\le \frac{K(h,n,t)}{(2n)^3}\le C\,\frac{\log t}{t^{3/2}}
                         \qquad (h,n\ge b_0).}                       \tag{2}
\]
Here \(K(h,n,t)\) is the ordinary time-doubling log cost with spatial periods \(2n\) and shorter time \(h\). This is an estimate on a density.

## Labels

**conjectured**. Paper calculation conditional on the averaged chart in YM-R351, including its probability input YM-R350. The other inputs are the variance and Fourier estimates developed in YM-R323, YM-R327, YM-R341 and YM-R348, the angular comparison YM-R326, the bulk coefficient YM-R340 and the scalar determinant and spatial comparisons in YM-R346 and YM-R165. We check the changes in domain and size of remainders here. No numerical or formal test.

## Evidence

### 1. The actual scaled domain

Use the angular tuples \(a\in\mathcal A\) of YM-R351 (1), with fixed small \(\kappa\), and its counting-metric, mean-zero transverse slice \(\mathscr V\). At each such \(a\) set \(S_0=S_a(0),\ Q=S_a''(0),\ G=Q^{-1}\) on the slice and \(\mathcal R(v)=\log(J(a,v)/J(a,0))\), with the constant metric \(\sqrt W\,|da|\). Put \(\lambda=t^{-1/2}\), \(x=v/\lambda\), \([x]_5=W^{-1/5}\|x\|_5\) as in YM-R351. Integrate on the convex domain
\[
      \mathcal H_5=\{x\in\mathscr V:[x]_5<M_5\},
                     \qquad M_5=\epsilon/(\lambda b) .
\]
We will show uniformly in \(a\)
\[
 \log\frac{\int_{\mathcal H_5}e^{-V(x)}\,dx}
               {\int_{\mathscr V}e^{-\langle Qx,x\rangle/2}\,dx}
      =\frac Wt\beta_N(a)+O(F),\qquad
            F=\lambda^4 W L+t^{-10},\qquad
 V=t(S_a(\lambda x)-S_0)-\mathcal R(\lambda x).                     \tag{3}
\]
The \(x\)-scale cancels in this ratio. We need a bound on its logarithm even where \(F\) grows.

Use the polynomials of YM-R341 Section 2, including factorials. With \(C_3=S_3,\ R=S_4-J_2,\ T=S_5-J_3\) from \(S_a,\mathcal R\), define
\[
 \Phi=\lambda C_3+\lambda^2R+\lambda^3T,\qquad
 U_s=\langle Qx,x\rangle/2+s\Phi,\qquad \Delta=V-U_1 .
\]
All interpolations \(U_s,\ U_1+r\Delta\), \(0\le s,r\le1\), have curvature at least \(cD\), where \(D\) is the ordinary positive Laplacian on the slice. Use \(|p|_+=\|D^{1/2}p\|_2,\ |p|_-=\|D^{-1/2}p\|_2\). The quadratic has \(Q\asymp D\). For \(V\) use YM-R351 (2) with \(C\lambda^2 b^2\) small by choice of \(c_0\). For \(U_s\) the action Hessian terms of degrees three, four and five relative to \(D\) cost respectively
\[
 C\|\lambda x\|_4,\qquad C\|\lambda x\|_4^2,\qquad
                         C\|\lambda x\|_4^2\|\lambda x\|_\infty .
\]
Indeed the cubic bound follows from the curl and summation by parts of YM-R351 Section 6. The others use bounded local coefficients and \(\|p\|_4\le C|p|_+\). Here \(\|\lambda x\|_4\le C\epsilon,\ \|\lambda x\|_\infty\le C\epsilon b^{-1/5}\). For \(J_2\) use (2) of that note. For \(J_3\) apply its (16) with three inputs to get
\[
 |\lambda^3 J_3''(x)[p,p]|
     \le C\lambda^2\|\lambda x\|_3\|p\|_3^2
     \le C'\lambda^2 b\epsilon |p|_+^2
\]
by \(\|\lambda x\|_3\le C b^{1/3}\epsilon,\ \|p\|_3\le C b^{1/3}|p|_+\). Fix a positive curvature margin, then take \(\epsilon\) and \(c_0\) small. Convex combinations retain the margin.

### 2. Boundary terms for a fifth moment

The convex variance inequality of YM-R327 gives
\({\rm Var}\,f\le C\mathbb E|\nabla f|_-^2\)
also under added linear tilts. Without tilts every law for \(U_s\) and \(U_1+r\Delta\) is translation invariant: the domain and polynomial terms are invariant, and the pinned Jacobian differs from the mean-zero one by a constant. In particular \(\mathbb E x=0\). Every equivariant slice-valued map has zero mean, including the gradients and \(H u\) used below, since the slice contains no nonzero constant. Integrating the tilted linear variance gives centered sub-Gaussian linear forms in the dual metric, hence \(\sup_i\mathbb E|x_i|^p\le C_p\) for each fixed \(p\) since \(D^{-1}\) has bounded diagonal. This holds for both interpolations and for the full centered Gaussian.

In particular \(m=\mathbb E\big([x]_5\big)\le C\) uniformly, where the expectation is of the scalar norm. Decrease \(c_0\) so \(M_5\ge4C\). The function \([x]_5\) is \(C W^{-1/5}\)-Lipschitz in \(|\cdot|_+\), by \(\|p\|_5\le\|p\|_4\le C|p|_+\). For \(Y=[x]_5-m\), apply the variance bound first to \(Y\), obtaining \(\mathbb E Y^2\le C W^{-2/5}\). Then for \(j\ge2\) apply it to \(|Y|^j\) to get
\[
 \mathbb E|Y|^{2j}\le (\mathbb E|Y|^j)^2+
                   Cj^2 W^{-2/5}\mathbb E|Y|^{2j-2}.
\]
Cauchy bounds the first term by \(\mathbb E|Y|^2\,\mathbb E|Y|^{2j-2}\). This argument uses Lipschitz approximation at zero and gives \(\mathbb E|Y|^{2j}\le C_j W^{-2j/5}\) by induction. Consequently for any fixed even \(p\), with \(\epsilon^{-p}\) included in the constants,
\[
 \Pr\{[x]_5\ge M_5/2\}\le C_p(\lambda b W^{-1/5})^p
                  \le C'_p t^{-2p/5},                              \tag{4}
\]
since \(b\le\sqrt t\). This bound holds on each actual domain. It also bounds the lost Gaussian mass when restricting the full Gaussian.

Take \(p=1024\). In the cubic divergence identities YM-R341 (10) insert a cutoff equal to one up to \(M_5/2\) and zero from \(3M_5/4\) on, a smooth scalar cutoff of \([x]_5/M_5\). Integrate the cutoff vector field by parts before estimating any errors, so there is no domain boundary term. Its cutoff's Euclidean gradient is \(O(W^{-1/5}/M_5)\). On \(\mathcal H_5\), \(\|x\|_2\le C\sqrt W M_5\le Ct\), \(\|G\|\le Cb^2\), and \(W\le Ct^2\). The polynomial bounds of YM-R341 after (10) therefore still apply. In particular the Hessians of \(C_3,R,T\) have norm at most \(t^3\) for large \(t\) by bounded local coefficients and YM-R351 (16). All terms discarded there, including the subtracted mean products and the cutoff gradient, cost at most \(O(t^{100})\) times (4). The unrestricted Gaussian comparisons at \(s=0\) use Cauchy with (4), since Gaussian moments of \(\|x\|_2\) in each fixed order \(p'\) are \(O_{p'}(W^{p'/2})\). Thus the identities with errors \(O(t^{-20})\) and the initial Gaussian moment comparisons hold on this domain.

### 3. The variance estimates at the larger endpoint

Work before any handle weighting. Write
\[
 \begin{aligned}
 H(x)&=C_3''(x),\quad u=G\nabla C_3,\quad
            A_4=\langle\nabla C_3,u\rangle,\quad
            B_5=\langle\nabla A_4,u\rangle,\\
 P_*&=\langle\nabla R,u\rangle,\qquad
            N_*=\langle\nabla T,u\rangle .
 \end{aligned}
\]
Use \(H=H(x)\) when no argument is displayed. Equations (7)–(9) of YM-R348 still hold. The Fourier proof uses \(b\le\sqrt t\) only for \(\log(2b)\le C L\), and the field inputs are translation invariance, removal of constants, the variance inequality and linear moments already established. In particular
\[
 \mathbb E|u|_+^2\le C W,\qquad
 \sup_i\mathbb E |u_i|^4\le C L^2,\qquad
                  \mathbb E|H u|_-^2\le C W L .                    \tag{5}
\]
Equations (11)–(13) of that note use bounded local moments, the closed walk estimates and (5), with no maximum bound on the inputs of the walk once its kernel majorant is given. Indeed at every point of the Taylor segment YM-R351 (15) bounds the differentiated matrix by the same kernel \(Cj\) times the local input factors. The absolute weights of walks of lengths one through four sum at each marked row to \(C,C,C,C\log(2b)\), respectively. Products of at most four field inputs cost a constant in second norm by Hölder, and a field times \(u_i\) costs \(C\sqrt L\) there. Thus for \(f=R,T\) we have
\[
 \begin{gathered}
 \mathbb E\|f''u\|_2^2+\mathbb E|\nabla f|_-^2\le C W L,\qquad
                 \mathbb E |N_*|\le C W\sqrt L,\\
 \mathbb E|\langle\nabla g,u\rangle|\le C W L
                                  \quad (g=B_5,P_*,T),\\
                        \mathbb E|\Delta|\le C\lambda^4 W L .
 \end{gathered}                                                       \tag{6}
\]
For the last line the action uses fixed sixth moments. For \(g=B_5\) the repeated cubic costs at most \(C|u|_+\|u\|_4^2\) by the curl bound and Poincaré, which gives \(C W L\) in mean. All these estimates are uniform on the interpolations.

We need the following replacement of the last row of YM-R348 (10):
\[
 \begin{aligned}
 {\rm Var}\,C_3&\le C W,\qquad
 {\rm Var}\,A_4+{\rm Var}\,R+{\rm Var}\,T\le C W L,\\
 \lambda^2({\rm Var}\,B_5+{\rm Var}\,P_*+{\rm Var}\,N_*)&\le C W L .
 \end{aligned}                                                       \tag{7}
\]
The first line follows from (5), (6), \(Q u=\nabla C_3\) and \(\nabla A_4=2H u\). To prove the second, use throughout the domain
\[
              \lambda\|D^{-1/2} H D^{-1/2}\|\le C\epsilon
\]
from Section 1. For \(f=R,T\), the gradient of \(\langle\nabla f,u\rangle\) is \(f''u+H G\nabla f\). By (6),
\(\lambda^2\mathbb E|f''u|_-^2\le\lambda^2\|D^{-1}\|\mathbb E\|f''u\|_2^2\le C c_0^2 W L\). The second costs \(C\epsilon^2 W L\) in the same units. For
\[
               \nabla B_5=2H(u)u+4H G H u
\]
obtained by differentiating \(B_5=2\langle u,H u\rangle\) with \(u'=G H\) and using symmetry of the polarized cubic in the derivative of \(H\), the last term similarly costs \(C\epsilon^2 W L\) by (5). It remains to estimate \(H(u)u\). For unit \(|p|_+\), the curl representation of \(C_3'''[p,u,u]\) at zero background, and the \(O(1/b)\) coefficient change away from zero, give
\[
 |H(u)u|_-\le C\big(\|u\|_4^2+|u|_+\|u\|_4\big).
\]
Use \(\|p\|_4+b^{-1}\|p\|_2\le C\) when the difference falls on \(u\) or is absent. By (5), \(\mathbb E\|u\|_4^4\le C W L^2\). Since \(A_4=\langle Q u,u\rangle\asymp |u|_+^2\), the first line of (7) and (5) imply
\(\mathbb E|u|_+^4\le C(W^2+W L)\le C'W^2\)
using \(b\ge\sqrt L\). It follows that
\[
 \lambda^2\mathbb E|H(u)u|_-^2
     \le C\lambda^2(W L^2+W^{3/2}L)\le C' W L
\]
since \(\sqrt W\le4b^2\). Apply the variance inequality to obtain (7). A bound \(C b^2 W L^2\) on the last three variances alone would have left an extra logarithm here.

### 4. Logarithm of the transverse integral

Under \(U_s\) put \(D_*=\lambda A_4+\lambda^2P_*+\lambda^3 N_*\). Section 2 gives
\[
 \begin{aligned}
 3\mathbb E_s C_3&=-s\mathbb E_s D_*+O(t^{-20}),\\
 3\,{\rm Cov}_s(f,C_3)&=\mathbb E_s\langle\nabla f,u\rangle
                          -s\,{\rm Cov}_s(f,D_*)+O(t^{-20})
                  &&(f=A_4,R,B_5,P_*,T).
 \end{aligned}                                                       \tag{8}
\]
Here \(\operatorname{div}u=0\) by translation invariance on the mean-zero slice and \(\langle Qx,u\rangle=3C_3\). By (7),
\[
 \sigma_s(D_*)\le C\lambda\sqrt{W L},\qquad
 \sigma_s(\lambda^2 R+\lambda^3 T)\le C\lambda^2\sqrt{W L}
\]
for standard deviation \(\sigma_s\). For \(g=B_5,P_*,T\), \(\sigma_s(g)\le C\sqrt{W L}/\lambda\), so (6) and (8) give \(|{\rm Cov}_s(g,C_3)|\le C W L\). As the starting law is even, integrating \(-{\rm Cov}_s(g,\Phi)\) gives \(|\mathbb E_s g|\le C\lambda W L\). For \(f=A_4,R\), the first term on the right of the covariance in (8) is now one of these means and the second has the same bound by (7). Integration once more gives
\[
       \mathbb E_s f=\mathbb E_{\rm Gauss} f+O(\lambda^2 W L+t^{-10})
                                \qquad(f=A_4,R),
\]
using the full Gaussian at the right by (4).

Consequently the log integral derivative \(-\mathbb E_s\Phi\) is
\[
 \lambda^2\big(s\mathbb E_{\rm Gauss}A_4/3-\mathbb E_{\rm Gauss}R\big)
                                                         + O(F).
\]
Indeed the \(P_*\) and \(T\) means come with \(\lambda^3\), the \(N_*\) mean with \(\lambda^4\). Integrate from zero to one, apply (4) to the Gaussian normalizer and use YM-R340's definition \(W\beta_N(a)=\mathbb E_{\rm Gauss}(A_4/6-R)\). Finally integrate the negative mean of \(\Delta\) along \(U_1+r\Delta\) using (6). This proves (3) without expanding an exponential in \(F\).

### 5. The ordinary integral and the thermal cost

The order of constants is a fixed curvature margin below the uniform background lower bound, then \(\epsilon,\kappa\) small enough for that margin and the cited chart estimates, then \(c_0\) small enough for curvature, \(c_0\le \epsilon/(4C)\) in Section 2 and YM-R351 (4), then \(t\) large. Here \(C\) bounds the first moment using only the fixed margin. All preceding estimates hold with these constants when \(c_0\) decreases, as do the bound 32 and the uniform constants in YM-R340. It gives \(I_{\rm chart}\le I_N\le32 I_{\rm chart}\). This factor suffices even when the probability error in YM-R351 (3) is only a small constant. No handle weight occurs. In \(I_{\rm chart}\) the inner integral by (3), including the constant factors from the integrand, is
\[
 e^{-t S_0}\,J(a,0)\,(2\pi/t)^{q/2}(\det Q)^{-1/2}
                         \exp\big(W\beta_N(a)/t+O(F)\big).
\]
By YM-R340 (1), \(W|\beta_N(a)-\beta|/t\le C d\log(2b)\). This follows from \(|a|\le C/b\) and can grow with \(t\). Bound the exponential above and below by \(\exp(\pm C d\log(2b))\) before integrating. No bounded exponential or linearization of that error is needed.

The angular input YM-R326 (10) concerns precisely \(\int_{\mathcal A}e^{-t S_0} J(a,0)(\det Q)^{-1/2} da\) on this cap and tube with fixed \(\kappa\), without a transverse domain constraint. It assumes comparable periods, \(t\) large and \(t\ge\log^2(2b)\), all satisfied throughout the new range. In that argument the upper comparison pays \(\exp(C\log^2(2b)/t)\) by spending half of \(tS_0\), and the lower comparison uses \(tS_0\le C\) in a subset of the angular tube. Thus the cited two-sided comparison to \(W^{-9/2}D_N^{-3}t^{-3}L\) has bounded constants here. Multiplication by the two pointwise bounds above preserves the sandwich with the displayed log error. The result is
\[
 \begin{split}
 I_N={}&c_H^{3W+1} W^6 (2\pi/t)^{q/2}
       W^{-9/2}D_N^{-3} t^{-3}L\\
 &\hspace{12mm}\cdot\exp\left(W\beta/t+
                    O(1+d\log(2b)+d^2L)\right).
 \end{split}
\]
The factor \(e^{O(1)}\) here absorbs numerical angular constants and the coverage factor of at most 32. Use \(q/2=9W/2-9/2\) and the **exact** \(j(t)\) to get the first line of (1).

The ratio \(D_C/D_B^2=4/(b^2\Phi_b(2b))\) from YM-R346 Section 3 has \(\Phi_b(2b)\asymp1\), uniformly in \(b\). Thus the term from \(W_B^3/W_C^{3/2}=8b^6\) cancels the scalar \(\log b\) dependence. Both \(W B_*(t)\) terms cancel in the time doubling. This proves the second line of (1). Its constants were fixed by upper bounds on \(c_0\) only. Taking \(c_0\) sufficiently small, then \(t\) sufficiently large, absorbs the errors and \(\log L\) into \(L/2\). Finally use YM-R165 (1) at \(b_0\), namely \(0\le K(h,n,t)\le(2n/b_0-1)^3 K_{b_0}\), at fixed \(t\). Since \(b_0\ge c_0\sqrt t/2\), (2) holds with \(C=16c_0^{-3}\).

## Not done / not checked

GAP: Independent review of the averaged chart, its probability input and this pressure argument is required. The \(O(1)\) coverage charge in the logarithm gives no analogous signed insertion. For \(t\asymp\log M,\ h=n=L_0M\) with fixed \(L_0>0\), multiplying (2) by the spatial volume gives an upper bound of order \(M^3\log\log M/(\log M)^{3/2}\), which grows. The large reference cost at \(b\) does not give a lower bound at larger time and space. There is no physical small-cost estimate, construction or mass-gap proof here.

## Resume here

Try to break the uniform variance estimate (7), the treatment of the true log remainder in (6) or the volume normalization in Section 5. Removing the logarithm from the integrated error at \(b\asymp\sqrt t\) requires better control of both the background coefficient in the exponential and the connected remainder, or a direct comparison of the two boxes.
