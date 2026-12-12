# YM-R403 | Signed action and matched slopes on the enlarged cold window

## Result

Use the fundamental four-dimensional periodic \(SU(2)\) Wilson integral with product probability Haar, unit quaternions, and total price \(S=\sum_p(1-\operatorname{Re}U_p)\) counting each elementary face once. Write
\[
   I_N(t)=\int e^{-tS}dU,\quad
   j(t)=\int e^{-t(1-\operatorname{Re}u)}du,\quad
   Z_N(t)=I_N(t)/j(t)^{3W},\quad c_H=(2\pi^2)^{-1}.
\]
All expectations \(\mathbb E_{N,t}\) are for the ordinary Wilson probability \(e^{-tS}dU/I_N(t)\). Put
\[
 L=\log t,\quad \sqrt t\le b\le t^{5/8}/L^6,\qquad
 b\le N_i\le2b,\qquad W=\prod_i N_i,\qquad q=9(W-1).                \tag{1}
\]
Use integer periods and sufficiently large \(t\). Write \(O_*(u)\) for an absolute bound \(C L^C u\) with uniform constants. Every derivative in this note keeps all periods fixed, even when the box in an estimate is chosen as a function of \(t\).

Assume the uniform chart, coverage, transverse and coefficient inputs specified in Section 1. In particular \(\beta,\delta\) are common real numbers for the first and second transverse coefficients. With the bounded \(\gamma_N\) of YM-R162, we propose
\[
 \boxed{\begin{aligned}
   t\mathbb E_{N,t} S
        &=\frac q2+3+\frac{\beta W}{t}+\frac{2\delta W}{t^2}
                       -\frac1{L+\gamma_N}+O_*(t^{-1/16}),\\
   t\partial_t\log Z_N
        &=\frac32+\frac1{L+\gamma_N}
          -(\beta+9/8)\frac Wt-2(\delta+9/16)\frac W{t^2}
                                            +O_*(t^{-1/16}).
 \end{aligned}}                                                       \tag{2}
\]
These are absolute errors. A version for weaker chart coverage is given in Section 4. For \(B=(b,n_1,n_2,n_3),\ C=(2b,n_1,n_2,n_3)\), with integer \(b\le n_i\le2b\), put \(K=2\log Z_B-\log Z_C\). Then
\[
 \boxed{\begin{aligned}
    t K'&=\frac32+\frac2{L+\gamma_B}-\frac1{L+\gamma_C}
                                                    +O_*(t^{-1/16})\\
        &=\frac32+\frac1L+\frac{\gamma_C-2\gamma_B}{L^2}
                                                    +O(L^{-3}).
 \end{aligned}}                                                       \tag{3}
\]
Section 5 gives an explicit shape function \(\gamma(r_1,\ldots,r_4)\), \(r_i=N_i/W^{1/4}\), with \(\gamma_N=\gamma(r)+O(b^{-2})\). Thus a fixed aspect ratio gives a genuine limiting coefficient in the last line. Section 6 records a separate thermodynamic slope implication given an unsigned pressure bound.

## Labels

**conjectured**. Conditional paper calculation. The second coefficient comparison is a separate hypothesis. The proof uses the signed insertion of YM-R399 as well as the local unsigned comparison of YM-R390. No derivative of an asymptotic log error is taken. No measurements or formal replay.

## Evidence

### 1. Inputs and signs

Use the chart
\[
 U_{x,i}=g_x e^{v_{x,i}}e^{a_i}g_{x+i}^{-1},\qquad g_0=1,
\]
on the mean-zero co-closed slice, with counting metric and the metric \(\sqrt W\,|da|\) on the twelve constant coordinates. Use the angular domain
\[
 \mathcal A=\{a:\ \max_i N_i|a_i|<0.55\pi,\quad
                         b\,{\rm dist}(a,\mathcal C)<\kappa\}
\]
with \(\mathcal C\) the collinear tuples. The fluctuation field is split at \(\max_i|1-e^{\mathrm i p_i}|<t^{-1/8}\) and its complement on nonzero Fourier modes. Use the full product domain of YM-R373 with \(b\|v_L\|_\infty<\epsilon_*,\ t^{1/4}\|v_H\|_\infty<d_*\). All chart constants are sufficiently small and fixed.

Let \(H_i\) be the four based straight handles. Choose a smooth class function \(0\le\chi\le1\) with \(\chi(u)+\chi(-u)=1\) supported at angles below \(0.53\pi\). Set \(w=\prod_i\chi(H_i)\), \(w_0=w|_{v=0}\). For each direction one may multiply all wrapping links by the central element \(-1\). This preserves Haar and every price and flips only the corresponding handle. The sixteen translated weights sum to one pointwise. For any scalar test \(f\) of the action we therefore have \(\mathbb E_{N,t} f(S)=16\mathbb E_{N,t} w f(S)\).

Write \(\mathcal U\) for the image of this single chart. Take injectivity from YM-R375, nondegeneracy from YM-R373, and the placement conclusion of YM-R380. In the event of placement no sign change is necessary when \(w\ne0\). Hence with
\[
     \alpha_N=16\mathbb E_{N,t}\big[w{\bf1}_{\mathcal U^c}\big]
\]
one has \(0\le\alpha_N\le1\) and \(\alpha_N\le16t^{-P}\) for each required fixed \(P\), for all sufficiently large \(t\). No disjointness of the signed chart images is required.

At fixed \(a\) put \(S_0=S_a(0)\), \(z=tS_0\), \(Q_a=S_a''(0)\) on the slice and \(J(a,v)\) for the absolute Jacobian in the scaled metric. Let \(\nu_a\) be the full transverse probability at that tuple, with unnormalized density \(e^{-t(S_a(v)-S_0)}J(a,v)/J(a,0)\) on the product domain in \(v\). Let \(\mathcal I_a\) be its normalizing integral divided by \((2\pi/t)^{q/2}/\sqrt{\det Q_a}\). Define
\[
              e_a=\frac Wt(\beta_N(a)-\beta),\qquad
              d_a=\frac W{t^2}(\delta_N(a)-\delta).
\]
We use four uniform inputs.

1. The scalar part of YM-R390 gives
\[
   \log\mathcal I_a=\frac{\beta W}t+\frac{\delta W}{t^2}
                           +e_a+d_a+\rho_a,\qquad
   |\rho_a|\lesssim_* W(t^{-3}+b^2t^{-4})\lesssim_* t^{-1/4}.
\]
2. YM-R387 (2) gives
\[
              |e_a|\le C\left(\frac{b\log(2b)}t+
                                     \frac{b^2}{t^{3/2}}\sqrt z\right)
                       \lesssim_* t^{-1/4}(1+\sqrt z).
\]
3. Assume separately
\[
             |\delta_N(a)-\delta|\le C b^{-1}\log^C(2b).                       \tag{4}
\]
This concerns the coefficient with \(W\delta_N(a)=-\mathbb E_g P_6+\tfrac12{\rm Var}_g\Theta\) of YM-R390 (23), using the actual \(Q_a^{-1}\) in \(g\). In particular \(|d_a|\lesssim_* b^3/t^2\lesssim_* t^{-1/8}\).
4. With \(m_a=\mathbb E_{\nu_a}w\), YM-R399 gives
\[
 \begin{aligned}
       |m_a-w_0|&\lesssim_* t^{-1/8},\\
 \mathbb E_{\nu_a}\!\left[w\left(t(S_a(v)-S_0)-\frac q2
                     -\frac{W\beta_N(a)}t-\frac{2W\delta_N(a)}{t^2}\right)\right]
                  &=\xi_a,\qquad |\xi_a|\lesssim_* t^{-1/16}.
 \end{aligned}
\]
It is essential that \(m_a\), including its full dependence on \(a\) and \(t\), multiplies the extensive terms before averaging the insertion.

### 2. Exact angular law and coefficient errors

Set
\[
 \begin{aligned}
 F_N&=tS-q/2-3-\beta W/t-2\delta W/t^2,\\
 L_a&=W^{3/2}D_N^3 J(a,0)/\sqrt{\det Q_a},\qquad
                 dM=W^3 e^{-z} L_a\,da,\\
 P_N&=16c_H^{3W+1} W^{3/2}(2\pi/t)^{q/2}D_N^{-3}
                                      \exp(\beta W/t+\delta W/t^2),
 \end{aligned}
\]
where \(D_N\) is the ordinary scalar Laplacian determinant omitting the constant mode. Divide \(16\int_{\mathcal U} w e^{-tS}dU\) and \(16\int_{\mathcal U} w F_N e^{-tS}dU\) by \(P_N\) and denote the results by \(D_*,A_*\). With the exact Jacobian one obtains
\[
  \begin{aligned}
      D_*&=\int_{\mathcal A} e^{e_a+d_a+\rho_a}m_a\,dM,\\
      A_*&=\int_{\mathcal A} e^{e_a+d_a+\rho_a}
                   \big[(z-3+e_a+2d_a)m_a+\xi_a\big]\,dM .
  \end{aligned}                                                        \tag{5}
\]
To verify the normalization, link Haar gives \(c_H^{4W}\), the \(W-1\) unpinned gauge integrations give \(c_H^{-(W-1)}\), and the twelve scaled constant entries give \(W^6\). The factors \(W^{3/2}\) in \(P_N\) and \(W^3 W^{3/2}\) in \(dM\) account for that \(W^6\). In particular the chart-weighted angular probability is exactly the positive measure in the first integral divided by \(D_*\). Equation (5) never divides by \(m_a\) and the errors are additive at angles with \(w_0=0\).

Recall the ordinary shifted determinant
\[
 D_N(\theta)=\prod_{k\ne0}\left[4\sum_i\sin^2((2\pi k_i+\theta_i)/(2N_i))\right],
                  \qquad D_N=D_N(0),
\]
where the product is over the Fourier grid excluding the ordinary zero even at nonzero twist. Define
\[
       L_{*,a}=\prod_i{\rm sinc}^2|a_i|\,
            (D_N(\theta)/D_N)^{-2},\qquad \theta_i=2N_i|a_i|.
\]
On collinear tuples this equals \(L_a\) by YM-R162 (6), using independent sign reversals of the twisted grid. The twist estimate there gives \(L_{*,a}\asymp1\) and \(|\partial_{\theta_i}\log D_N(\theta)|\le C|\theta_i|\) on the caps. At the projection \(\tilde a\) to a best line, YM-R326 (2) gives \(|\log L_a-\log L_{\tilde a}|\le C\log(2b)\sqrt{S_0}\). Also
\[
     |\log L_{*,a}-\log L_{*,\tilde a}|
       \le C b^2\sum_i(|a_i|^2-|\tilde a_i|^2)
       \le C'\sqrt{S_0}.
\]
The first inequality follows by the twist derivative and the smooth even sinc factor. For the second, the sum is the squared distance to the collinear tuples, at most \(C\sqrt{S_0/W}\) by the cross-product relation of YM-R387 Section 7. Consequently
\[
         |\log L_a-\log L_{*,a}|
                           \le C\log(2b)\sqrt{z/t}.                                \tag{6}
\]
The logarithms in (6) and in the exponential of (5) can be large pointwise at large \(z\). Their absolute values are bounded by \(O_*(t^{-1/8})(1+\sqrt z)\). Hence each exponential costs at most \(C e^{z/8}\) for large \(t\). For the error of replacing it by one use \(|e^u-1|\le |u|e^{|u|}\).

For any fixed \(c>0,\ j\ge0\),
\[
        W^3\int_{\mathcal A}(1+z)^j e^{-c z}da\le C_{c,j}t^{-3} L.               \tag{7}
\]
Indeed use \(y_i=W^{1/4}\operatorname{Im}e^{a_i}\) on the bounded caps. Then \(W^3da\le C\,dy\), and
\[
                 z=2t f(y),\qquad f(y)=\sum_{i<j}|y_i\times y_j|^2 .
\]
Absorb the polynomial by halving \(c\). For a longest column of length \(u\), its radial integration and the three other longitudinal entries cost \(C u^5du\). The six orthogonal entries cost \(C\min(u^6,(t u^2)^{-3})\) by the terms containing the longest column. Split at \(t^{-1/4}\) to get (7). The cap outside \(\mathcal A\) has \(S_0\ge c'\kappa^4\) by the same distance bound as in (6), so bounded comparison factors there incur an exponentially small integrated error.

Using (5)–(7), the replacement of \(D_*\) by \(\int w_0 W^3 e^{-z}L_{*,a}da\) over the whole cap costs \(O_*(t^{-3-1/8})\). The corresponding replacement of \(A_*\) by the same integral with \(z-3\) inserted costs \(O_*(t^{-3-1/16})\). For the latter, after combining the coefficient errors the pointwise difference is bounded by \(C L^C t^{-1/16}(1+z)^2e^{-z/2}\) times \(W^3da\). This division of the signed and unsigned errors does not amplify either one by \(W/t\) or \(W/t^2\).

### 3. The angular numerator and the sign-cutoff constant

In the \(y\) variables define \(A_N(y)\) inside the cap and extend by zero outside it,
\[
          A_N(y)=\left(\frac{D_N(\theta)}{D_N}\right)^{-2}
                    \prod_i\frac{\chi(e^{N_i a_i})}
                                        {\sqrt{1-|y_i|^2/\sqrt W}} .
\]
Indeed \({\rm sinc}^2|a_i|\) cancels the angular part of the Jacobian in the change to \(\operatorname{Im}e^{a_i}\), leaving the displayed radial factor. The support gap between the handle and chart caps, bounded \(N_i/W^{1/4}\), and the twist derivative give bounded Lipschitz norms and fixed bounded support. Also \(A_N(0)=1\).

The two critical integrals of YM-R162 Section 6 with this uniform amplitude control give
\[
 \begin{aligned}
 \int e^{-2tf}A_N\,dy&=\pi^6(2t)^{-3}\big(L+\gamma_N+O(t^{-1/4})\big),\\
 \int(2tf-3)e^{-2tf}A_N\,dy&=\pi^6(2t)^{-3}\big(-1+O(t^{-1/4})\big).
 \end{aligned}                                                        \tag{8}
\]
Here are details to fix the constant and sign. Write \(y=u\Omega\) with \(\Omega\in S^{11}\) a real \(3\times4\) matrix. The zero set on that sphere is \(\mathcal M=\{n v^T:n\in S^2,\ v\in S^3\}\), with induced volume \(4\pi^3\) by the two-to-one isometric parametrization. The sum of squared minors \(f\) has quadratic part \(|z'|^2\) on the six normal coordinates, as seen at the matrix with first entry one and all others zero. In a fixed tubular neighborhood, rescaling those coordinates by \(\epsilon\) gives for \(0<\epsilon\le1\) and a Lipschitz test \(B\)
\[
 \begin{aligned}
   \int_{S^{11}} e^{-f/\epsilon^2}B\,d\Omega
        &=\pi^3\epsilon^6\int_{\mathcal M}B\,dV+O(\epsilon^7\|B\|_{\rm Lip}),\\
   \int_{S^{11}}(f/\epsilon^2-3)e^{-f/\epsilon^2}B\,d\Omega
        &=O(\epsilon^7\|B\|_{\rm Lip}).
 \end{aligned}
\]
The norm includes the supremum. The Taylor and volume errors after rescaling are bounded by \(C\epsilon\) times a fixed polynomial times a decaying Gaussian. The leading centered Gaussian mean is zero. Off the tube compactness gives exponential decay.

Set \(x=(2t)^{-1/2}\). For the amplitude \({\bf1}_{u\le1}\) substitute \(u=\sqrt x\,s\). The first integral of (8) becomes \(x^6(2\pi^6\log(1/x)+c_*+O(x))\), where
\[
       c_*=\int_0^\infty\!\left[
           s^{11}\int_{S^{11}} e^{-s^4 f(\Omega)}d\Omega
                      -4\pi^6{\bf1}_{s\ge1}/s\right]ds .
\]
The integrand is \(O(s^{-3})\) at infinity. For the centered integral with that same amplitude, integration of \(-\tfrac14\partial_u(u^{12} e^{-u^4f(\Omega)/x^2})\) gives \(-\pi^6 x^6+O(x^7)\) from the upper endpoint. For \(B_u(\Omega)=A_N(u\Omega)-{\bf1}_{u\le1}\) one has \(\|B_u\|_{\rm Lip}\le C u\) up to a fixed outer radius \(R_0\ge1\), and \(B_u=0\) farther out. The region \(u\le\sqrt x\) costs \(O(x^{13/2})\). Above it apply the two normal estimates at \(\epsilon=x/u^2\), integrating the error \(C x^7 u^{-2}du\). Only the first integral has an additional leading term. This proves (8) with
\[
     \gamma_N=\log 2+c_*/\pi^6+
                 \pi^{-3}\int_0^{R_0}\int_{\mathcal M}B_u\,dV\,\frac{du}{u}.
                                                                         \tag{9}
\]
In particular \(\gamma_N\) is bounded and independent of \(t\).

One can check independence of the admissible sign partition directly in (9). For two cutoffs take the difference, so the subtraction at the origin drops out and the difference vanishes near zero. Parametrize the rank-one cone by \(y=n q'^T\), \(q'\in\mathbb R^4\). Integrating out \(n\), the measure \(dV\,du/u\) on functions of the four column lengths becomes \(2\pi\,d^4q'/|q'|^4\). Set \(q'_i=W^{1/4}\sin(\phi_i/N_i)\), \(|\phi_i|<0.55\pi\). Then the product of the four radial correction factors times \(d^4q'\) equals \(d^4\phi\), since \(\prod_i W^{1/4}/N_i=1\). The determinant factor divided by \(|q'|^4\) is
\[
             \frac{16D_N^2}{W\,D_{N,{\rm full}}(2\phi)^2},
\]
where the full product includes the ordinary zero. This identity uses \(|q'|^4=W(\sum_i\sin^2(\phi_i/N_i))^2\) and independent grid reflections. The displayed density is \(\pi\)-periodic in each \(\phi_i\) by reindexing. Each cutoff product, extended by zero beyond the cap, has periodization one under those shifts, by \(\chi(g)+\chi(-g)=1\). The difference has periodization zero and vanishes near the singular lattice, so integration proves independence.

### 4. Remove the chart complement before taking a slope

Combining Sections 2–3 gives
\[
 \frac{D_*}{\pi^6(2t)^{-3}}=L+\gamma_N+O_*(t^{-1/8}),\qquad
 \frac{A_*}{\pi^6(2t)^{-3}}=-1+O_*(t^{-1/16}).                                    \tag{10}
\]
In particular \(D_*>0\) for all sufficiently large \(t\). Exact normalization gives
\[
 \begin{aligned}
  (1-\alpha_N)I_N&=P_N D_*,\\
  \mathbb E_{N,t}F_N
        &=(1-\alpha_N)\frac{A_*}{D_*}
                   +16\mathbb E_{N,t}[w{\bf1}_{\mathcal U^c}F_N].
 \end{aligned}                                                        \tag{11}
\]
The first identity is for the denominator of the signed calculation. No differentiation of it is needed.

For any such complement of weighted mass \(\alpha=\alpha_N\), its last contribution is bounded by
\[
                  C\alpha\big(W+\log(16/\alpha)\big),                          \tag{12}
\]
interpreted as zero at zero. Here is a proof uniform on (1). The elementary estimate of YM-R174 (3) gives \(\mathbb E_{N,t}e^{tS/2}=I_N(t/2)/I_N(t)\le e^{CW}\). For completeness one may put a spanning tree to identity by Haar changes of variables. Restrict the \(3W+1\) remaining links to chord radius \(1/\sqrt t\) about one. Their Haar probability is at least \((ct^{-3/2})^{3W+1}\), and each price is at most \(8/t\) there. This gives the lower integral bound. For the upper bound at \(t/2\), drop all spatial prices and a single layer of crossing prices in an axis of length \(n\). Integrating spatial links along the resulting open chains conditional on temporal links gives \(I_N(t/2)\le j(t/2)^{3W(1-1/n)}\). Since \(j(t/2)\le C t^{-3/2}\) and \(L/n\le C\), the exponential moment bound follows. For positive \(\alpha\), normalize the density \(16w{\bf1}_{\mathcal U^c}/\alpha\) relative to the full law. Jensen applied to \(e^{tS/2}\) bounds the new mean of \(tS\) by \(2(CW+\log(16/\alpha))\). The remaining terms of \(F_N\) cost \(O(W)\), proving (12).

Thus with only a weaker coverage guarantee the first line of (2) holds with the extra error (12), including the effect of \(1-\alpha_N\) in (11). For the displayed accuracy it suffices to take \(P=3\) in Section 1 since \(W\le16t^{5/2}\). The centered angular quotient has value \(-1/(L+\gamma_N)+O_*(t^{-1/16})\) by (10). This proves the raw slope claim.

For the single-link integral with probability Haar one has
\[
      j(t)=\frac2\pi\int_0^2 e^{-tu}\sqrt{2u-u^2}\,du .
\]
Expand \(\sqrt{1-u/2}=1-u/4-u^2/32+O(u^3)\) through \(u=1\) and bound the rest exponentially. Integration with and without the factor \(tu\), using successive gamma moments, yields
\[
 \begin{aligned}
  j(t)&=c_H(2\pi/t)^{3/2}
                    (1-3/(8t)-15/(128t^2)+O(t^{-3})),\\
  -t j'(t)/j(t)&=3/2-3/(8t)-3/(8t^2)+O(t^{-3}).
 \end{aligned}
\]
In the second line the numerator before division by the parenthesis of the first line has coefficients \(3/2,-15/16,-105/256\), by the extra \(tu\). Since \(W/t^3=O(t^{-1/2})\) on (1), substitution into \(t\partial_t\log Z_N=-t\mathbb E_{N,t}S-3W t j'(t)/j(t)\) gives the other line of (2). For (3) the link normalizers cancel exactly. Also \(W_C=2W_B\) and \((q_C-2q_B)/2-3=3/2\). This leaves the stated angular derivatives. More generally a bounded fixed linear combination of log partition functions at common \(t\) with coefficients \(c_j\) satisfying \(\sum_j c_j W_j=0\) has scaled derivative
\[
             \tfrac32\sum_j c_j+\sum_j\frac{c_j}{L+\gamma_{N_j}}
                                            +O_*(t^{-1/16}).
\]
The number of terms is fixed. If also \(\sum_j c_j=0\), the leading displayed inverse-log coefficient is \(-\sum_j c_j\gamma_{N_j}/L^2\), which may itself vanish.

### 5. A limiting coefficient at fixed shape

We make the dependence on the periods explicit. Set \(r_i=N_i/W^{1/4}\), so \(\prod_i r_i=1\) and \(1/2\le r_i\le2\). Uniformly for \(|\theta_i|\le1.1\pi\), we claim
\[
       \log(D_N(\theta)/D_N)=\mathcal L(r,\theta)+O(b^{-2}|\theta|^2).          \tag{13}
\]
To define \(\mathcal L\), insert the four twists successively, in coordinate order. In step \(i\) write \(u=\theta_i\), set \(\bar\theta_j=\theta_j\) for \(j<i\) and \(\bar\theta_j=0\) for \(j>i\). For integer triples \(k\) in the other directions put
\[
 \begin{aligned}
      s_\infty(k)&=\left(\sum_{j\ne i}(r_i/r_j)^2
                                      (2\pi k_j+\bar\theta_j)^2\right)^{1/2},\\
      R(s,u)&=\frac{\cosh s-\cos u}{\cosh s-1}\quad(s>0),\qquad
      F(s,u)=\frac{2(\cosh s-\cos u)}{s^2+u^2},\quad F(0,0)=1 .
 \end{aligned}
\]
Let \(\mathcal L\) be the sum over steps of
\[
      \log\frac{F(s_\infty(0),u)}{F(s_\infty(0),0)}
                  +\sum_{k\in\mathbb Z^3\setminus\{0\}}\log R(s_\infty(k),u).
                                                                         \tag{14}
\]
The series converges uniformly and exponentially in the integer radius. The function \(F\) is smooth and positive on the compact regions used for the zero triple. Indeed the numerator power series is divisible by \(s^2+u^2\) termwise in paired even degrees, and \(|u|<2\pi\).

For the finite product put \(n=N_i\) and
\[
       s(k)=2n\,{\rm arsinh}\left(\sqrt{\sum_{j\ne i}
                  \sin^2((2\pi k_j+\bar\theta_j)/(2N_j))}\right).
\]
The full product along direction \(i\) is \(2(\cosh s(k)-\cos u)\) by factoring the polynomial on the \(n\)-th roots of \(e^{\mathrm i u}\). Hence its twist ratio is \(R(s(k),u)\) at nonzero transverse \(k\). At \(k=0\), omit the ordinary zero index in direction \(i\). The corrected ratio is
\[
   \frac{F(s(0),u)}{F(s(0),0)}
         \frac{F(s(0)/n,0)}{F(s(0)/n,u/n)} .                                  \tag{15}
\]
For \(s(0)>0\) this follows by multiplying \(R(s(0),u)\) by
\((\cosh(s(0)/n)-1)/(\cosh(s(0)/n)-\cos(u/n))\). At \(s(0)=0\) use continuity of the omitted product.

For centered representatives and \(k\ne0\), both \(s(k)\) and \(s_\infty(k)\) exceed \(c|k|\). The transverse shifts are bounded strictly below \(2\pi\) in absolute value. Each nonzero component obeys \(|2\pi k_j+\bar\theta_j|\ge0.9\pi|k_j|\), and the sine is comparable to its argument on these ranges for large \(b\). The Taylor bounds for sine and inverse hyperbolic sine, using the reverse triangle inequality on Euclidean lengths, give
\[
                  |s(k)-s_\infty(k)|\le C b^{-2}(1+|k|)^3 .
\]
This includes \(k=0\). For \(k\ne0\), \(|\partial_s\log R|\le C u^2 e^{-c|k|}\) along the comparison segment by the explicit formula. Summation and the exponentially small omitted outer tail give \(O(b^{-2}u^2)\) for this part. In (15) use smoothness and evenness in \(u\) on compact sets. The logarithm of the first factor differs from the corresponding term of (14) by \(O(b^{-2}u^2)\), since its \(s\) derivative vanishes to second order at \(u=0\). The second factor has log \(O(u^2/n^2)\). This proves (13).

Define \(A_r(y)\) from \(A_N(y)\) in Section 3 by replacing \(N_i|a_i|\) by \(r_i|y_i|\), the four radial denominator factors by one, and the determinant ratio by \(\exp\mathcal L(r,(2r_i|y_i|)_i)\). Use the same zero extension beyond the corresponding caps. This is unambiguous since \(\chi\) depends only on angle. Define \(\gamma(r)\) by (9) with \(A_r\) in place of \(A_N\). On the union of the two supports the angles in both expressions are below \(0.55\pi\) for large \(b\), by the fixed buffer and
\[
            N_i\arcsin(|y_i|/W^{1/4})= r_i |y_i|+O(b^{-2}|y_i|^3).
\]
The radial factor error is \(O(b^{-2}|y|^2)\). The twist derivative, (13), and smoothness of the cutoff now give \(|A_N(y)-A_r(y)|\le C b^{-2}|y|^2\) on a fixed bounded support. Integrating (9) proves
\[
                        \gamma_N=\gamma(r)+O(b^{-2}).                         \tag{16}
\]
The limiting function is continuous on the compact set of allowed shapes by (14), uniform amplitude bounds and dominated convergence in (9). It is independent of the cutoff on those shapes by (16), the finite independence above and approximation by integer periods. In particular for \(B=(b,2b,2b,2b)\), \(C=(2b,2b,2b,2b)\), the second inverse-log coefficient in (3) can be written
\[
                    \gamma(1,1,1,1)-2\gamma(2^{-3/4},2^{1/4},2^{1/4},2^{1/4}).
\]
This describes the constant without evaluating its sign.

### 6. Separate implication for the thermodynamic slope

For the raw pressure \(p(t)=\lim_{\min N_i\to\infty} W^{-1}\log I_N(t)\), assume separately an unsigned estimate, uniform at large \(t\),
\[
 \begin{aligned}
  p(t)&=P(t)+O(t^{-5/2}L^A),\\
  P(t)&=3\log[c_H(2\pi/t)^{3/2}]
                -3\mathfrak d_4+\beta/t+\delta/t^2 ,
 \end{aligned}                                                        \tag{17}
\]
where \(A\) is fixed and \(\mathfrak d_4\) is the infinite-lattice mean log scalar symbol of YM-R371. Only this section uses (17). The analogous implication applies to a fixed-volume raw pressure per site if the same estimate holds in the coupling interval used for the differences. In particular a bound with \(A=25\) would suffice.

The pressure is convex in \(t\) by Hölder and the fixed-coupling thermodynamic limit. Sandwich both one-sided derivatives by the differences with \(h=t^{-1/4}L^{A/2}\) on either side. Since \(\sup_{[t-h,t+h]}|P''|\le C t^{-2}\), the combined error is \(O(h/t^2+t^{-5/2}L^A/h)\). Hence
\[
          -p'_\pm(t)=\frac9{2t}+\frac{\beta}{t^2}
                                     +O(t^{-9/4}L^{A/2}).
\]
This refines the order \(t^{-2}\) uncertainty of the convexity comparison in YM-R371 under the stronger unsigned input. The term \(2\delta/t^3\) is below this pointwise precision. For fixed \(v>1\), local absolute continuity instead gives
\[
    \int_t^{vt}\left(-p'(s)-\frac9{2s}-\frac{\beta}{s^2}\right)ds
           =\frac{\delta}{t^2}(1-v^{-2})+O_v(t^{-5/2}L^A).
\]
For the normalized pressure \(p-3\log j\), remove the leading \(9/(2s)\) term from the negative slope and replace the two coefficients by \(\beta+9/8,\delta+9/16\). These statements concern first derivatives or their integrals. Passage from a fixed-box signed formula to a thermodynamic derivative by interchange of limits is not used.

## Not done / not checked

GAP: The transverse signed insertion, the local unsigned comparison, the angular coefficient bounds including (4), and placement in the original law require independent verification. In particular a uniform bounded error in the exponent could alter the quotient in (10). The thermodynamic assertions need the separate uniform unsigned estimate (17).

GAP: The window (1) excludes periods proportional to \(M\) with \(t\) of order \(\log M\). The positive scaled slope in (3) controls a cold regime only. It gives neither a small physical trace cost nor a continuum mass gap.

## Resume here

Check the placement exception with the actual weight in (11), the two uses of the full transverse coefficient in (5), and the ordinary zero removal in (15). For any application beyond a fixed aspect ratio, retain the uniform bounds on the angular support and the transverse frequency gaps.
