# YM-SEED71qvzxnm. An averaged chart determinant estimate and the Wilson count up to width exponent 7/6

## Result and scope

Use the four-dimensional periodic fundamental SU(2) Wilson law with face price \(1-\operatorname{Re}U_f\) in unit quaternions and coupling t. All densities and transfer powers have the normalization of SEED71qvzxnk (NK). Denote the remaining SEED71qvzx notes by their capitalized suffixes. In particular NA gives the three bands, NH the improved expansion and NL the two-loop estimate with a quadratic cutoff error. Use \(W=\prod N_i\) for the number of sites. The notation \(\lesssim_L\) and \(O_L\) allows fixed powers of \(L=\log t\). Every small power saving refers to exponents fixed before t grows.

**Conditional result.** The conclusion (1) and the weighted count of NK §6 hold for every fixed \(1\le\alpha<7/6\), with \(b=\lfloor t^\alpha\rfloor,\ s_b=2\lceil3b/4\rceil\). In particular, write \(U_B\) for the positive gauge-projected transfer divided by its norm on a spatial box with periods B of volume \(V_B\). Then
\[
  z_B(h)=\log\operatorname{Tr} U_B^h,\qquad
  0\le z_B(h)\le K(h;B)=2z_B(h)-z_B(2h)
       \le C_\alpha V_B L t^{-3\alpha}\qquad(h,B_i\ge s_b).           \tag{1}
\]
The same t and B occur in both powers. The total retained excited weight is a separate issue even though the estimate per site decays with an exponent arbitrarily close to \(7/2\).

**Conjectured**, subject to the internal paper **Source-claims** of NK and NL and their antecedents. Only proofs at the indicated steps are imported at changed parameters.

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git ls-tree -r --name-only 0fe942936 "$N" | grep -E '/YM-(R(369|373|375|388|398)-|SEED71qvzx(mj|n[ac-hkl])-)'
~~~

### 1. Parameters and conditional laws

Set
\[
 \begin{gathered}
 \lambda=t^{-1/2},\qquad \sigma=2\alpha-2,\qquad d=b^{-1}\asymp\lambda^{2+\sigma},
 \qquad\theta=d/\lambda,\qquad R=\lambda^\zeta,\quad r=\lambda^{1+c},\\
 0\le\sigma<1/3,\qquad c=\sigma+\tau,\quad\zeta=\sigma+3\tau,\qquad
                          0<\tau<(1-3\sigma)/6 .                    \tag{2}
 \end{gathered}
\]
In the fixed-angle chart at periods \(b\le N_i\le2b\) write \(v=\lambda(z+m+y)\) for the co-closed mean-zero link field, \(x=z+m\). Its bands S, M and H in \(\rho_\infty\) are respectively below r, from r inclusive up to R exclusive, and above or at R. Keep exactly NK (3), with the same fixed angle and small constants. Write \(V(x+y)\) for the full scaled action minus the full log Jacobian, \(\Psi(x)\) for the negative log integral over H and \(\Phi(z)\) for that over H and M. Use the actual conditional weights in all expectations, before any sign or chart selection. E below averages the middle variable given z. The high expectation given x is \(E_H\).

The use of NH beyond its stated range is as follows. In NH §§2–5 up to (8), the only ordering requirements are \(\lambda\ll R^2,\ d\ll r,\ \theta\ll R,\ \lambda R\ll r\), where \(\ll\) means by a fixed power. These hold by (2). In particular the high mean in maximum norm is \(O_L(\lambda)\), \(V''|_H\succeq D/2\) for the ordinary Laplacian D, and the general and mixed rows of NH (8) hold at fixed x. Use NK (5) to obtain the middle Hessian and the joint estimate there. This uses the general row only.

### 2. A coordinate average before middle inversion

The middle mean \(\mu=Em\) must be controlled before averaging the determinant in the soft Hessian. Use the temporary assumption \(\|\mu\|_\infty\le\epsilon\theta\). All of NA (15)–(20) still follow as in NH §6. In fact with \(e=dR,\ \eta=e/r\) the powers in NH (10), in order, are
\[
       c-\sigma,\quad\zeta+\sigma-2c,\quad\zeta-\sigma,\quad\zeta-c .
\]
These are positive. The ratios \(\lambda^2 R^2/e\) and \(\lambda/R^2\) tend to zero as well. None of these steps uses the small fourth-order error of the final soft row.

In the first row of NH (8), keep the Gaussian coefficient of degree four in \(\lambda\) until the middle average. Its x count is odd. Its linear part is a deterministic linear function of x with maximum-norm operator bound \(O_L(R^{-2})\), by the extracted-input proof of NH (7) with one projected coordinate. Its middle average has size \(O_L(R^{-2}\theta)\) since \(Ex=z+\mu\). Equivalently, after projecting to M the z term vanishes by translation. The terms with at least three x entries cost \(O_L(R)\) by the same estimate. The direct coordinate Taylor error \(O_L(\lambda^4)\) and first discarded recursive term \(O_L(\lambda^5 R^{-3})\) remain separate. Thus the \(\lambda^4/R\) term of NH §6 in the mean equation is replaced by
\[
       O_L(\lambda^4 R^{-2}\theta+\lambda^4 R+
                              \lambda^4+\lambda^5 R^{-3}).           \tag{3}
\]
The degree-four polynomial here is just the part obtained by expanding the terms that were retained initially in NH. No parity property of a nonpolynomial remainder is used.

Divide (3) by \(r^2\theta\) as in NH (11). The resulting exponents are
\[
         2-2\zeta-2c,\quad 1+\zeta-\sigma-2c,\quad
                       1-\sigma-2c,\quad 2-3\zeta-\sigma-2c .
\]
For the last one use \(2-6\sigma-11\tau>0\). For the others use \(2\zeta+\sigma<1,\ c<\zeta,\ \sigma+2c<1\). The remaining exponents in NH (11) are \(\zeta+\sigma-2c,\ 2\zeta-2c,\ 3\zeta-\sigma-2c\), all positive. This proves \(\|\mu\|_\infty\ll\theta\) by continuation from \(z=0\), including a power saving uniform on the soft cutoff. The variance proof NA (22)–(26) still applies. Its mixed row uses NH (8) divided by \(\lambda\) in NA (25). The ratios there to e are of orders \(\lambda^{1-\zeta-\sigma}\) and \(\lambda^{2-4\zeta-\sigma}\), both small.

### 3. Integrated determinant error

We prove this step under the more general inequalities
\[
 0\le\sigma<c<\zeta<1/2,\qquad \lambda R/r\ll1,
\]
assuming the high and middle conditional variance bounds in the metric D under all linear tilts and the mean bounds \(\|E_H y\|_\infty\lesssim_L\lambda,\ \|\mu\|_\infty\le C\theta\). These inputs have just been obtained in (2). We may take \(c<1/2\). Use both true integrations at fixed z. In this section a random norm bound allows any fixed probability moment.

Write the fixed-column complement matrix in MJ (3) as \(I+\Delta\) on the projected space P. For a unit mark derivative \(H'\) at zero in NA §2 or a column \(P e_i\), write B for that matrix or column. We claim
\[
             \|\Delta^2 B\|_{\rm HS}
                       \lesssim_L\lambda^2+\lambda d/r .             \tag{4}
\]
The bound is in any fixed moment of the supremum over these tests. To see this, split \(y,m\) dyadically in \(\rho_\infty\) on their respective bands with scales q from r to order one. A last short dyadic interval is harmless. Call each component \(w_q\). At both levels
\[
                  \|w_q\|_\infty\lesssim_L q+\theta
                                     \quad\text{in moments}.        \tag{5}
\]
Indeed the inverse diagonal on that shell is \(O(q^2)\). Centered maxima cost at most a square root logarithm by the conditional linear tails. For the conditional means the sharp projections cost \(O_L(1)\) in first norm and the middle bound is \(O(\theta)\). The high mean costs \(O_L(\lambda)\), which fits q on H. All logarithmic scale counts are allowed. In particular \(\|v\|_\infty=O_L(\lambda)\) in these moments.

Let Q project on \(\rho\le r\), including constants. For \(U_q=P\operatorname{ad}(\lambda w_q) B_0P\) as in MJ, R369 (7) and (5) give
\(\|U_q\|\lesssim_L\lambda+d/q\).
The remaining linear soft multiplier has size \(O(d)\). The determinant row \(C-I\) costs \(O_L(\lambda^2)\) against an order-zero projection. The terms involving \(B_{\rm ang}\) cost \(O_L(d)\) before the order minus one kernel. Thus
\[
     \|\Delta(I-Q)\|\lesssim_L \lambda+d/r,\qquad
     \|\Delta\|\le C,\qquad
     \|\Delta B\|_{\rm HS}\lesssim_L\lambda .
\]
The last two use NK §3 and NA (5). To bound \(Q\Delta B\), the terms other than the \(U_q\)'s cost \(O_L(d+\lambda^2)\) by the same row and column estimate with their respective diagonal sizes. For \(q\le 8r\) use it directly on \(U_q\) at cost \(O_L(\lambda r+d)\).

For \(q>8r\) apply the low-output estimate in NA §2 with input scale q and output threshold r. In detail, in \(Q U_q P e_i\) the kernel \(B_0P\) may be smoothly restricted to \(\rho\ge q/2\), since the output has \(\rho\le r\). It has first norm \(O(1/q)\), and \(QP\) has column second norms \(O(r^2)\). This bounds that column by \(O_L(\lambda(q+\theta)r^2/q)\). For \(H'=P\,{\rm diag}(h)K\) use \(\|h\|\le C\), row second norms \(O(r)\) for KQ and \(\|U_q\|\lesssim_L\lambda+d/q\). On \(K(I-Q)\) use its \(O(1/r)\) operator norm after the preceding column bound. The total cost for either B on that shell is \(O_L(\lambda r+d)\). It follows that
\[
        \|Q\Delta B\|_{\rm HS}\lesssim_L d+\lambda^2 .
\]
Insert \(Q+(I-Q)\) between the two factors of \(\Delta\). Since \(d\lesssim\lambda^2\), this proves (4).

By the last paragraph of NA §2, the quadratic Taylor remainder of the unscaled log-Jacobian Hessian in \((v,a)\) now costs
\[
  \big\|\mathcal J''-\mathcal J''_{\le2}\big\|_{\rm op}
       \lesssim_L\lambda^3+\lambda^2 d/r
                        \quad\text{in joint moments}.               \tag{6}
\]
Indeed the trace of the inverse remainder \(-\Delta(I+\Delta)^{-1}\Delta^2\) uses (4) on one side of the inverse and an \(O_L(\lambda)\) factor on the other from NA (5). With two first marks, products of two nonconstant parts containing one remainder use the same factors. Local coefficient changes cost \(O_L(\lambda)\) per order. The remaining parts with at least three ordinary powers and no long inverse cost \(O_L(\lambda^3)\) by the same proof or the rooted sums. Thus, after the \(\lambda^2\) of two scaled derivatives, the direct determinant remainder costs \(O_L(\lambda^5+\lambda^4d/r)\). Terms involving a with degree higher than four under the weighting \(a=O(\lambda^2)\) also fit. This improves one direct error **only in the integrated soft row**. The middle curvature and mean used no such improvement.

### 4. Integrated soft Hessian

For two soft unit tests use the proof of NH (9) with three changes.

1. Apply (6) to the direct term \(E E_H V''\) and use smoothness of the local action for its order-five error. Other initial terms in the covariance and in the score recursion retain the old estimates, which used only the first-order Hessian bound and the single-coordinate estimate of NH §3.
2. In the Gaussian coefficient of degree four in \(\lambda\), apply NL (1) to NA (10) at external frequencies \(\rho\le2r\), then use Parseval. This costs \(O_L(\lambda^4(R^2+r+d))\). The other fourth-order terms listed in NA §5 have costs \(O_L(\lambda^2 dR+\lambda^4R^2)\).
3. Average the linear term of degree five only after the middle mean estimate of §2, as in NH §7.

Writing \(\mathcal P\) for the explicit part of NA (13), the resulting bound is
\[
 \left|E\big(\Psi''-\mathcal P\big)[h,h]\right|
  \lesssim_L
    \lambda^4(R^2+r+d)+\lambda^2dR+
    \lambda^5+\lambda^4 d/r+
    \lambda^5 R^{-1}+\lambda^6 R^{-4}+\lambda^5 R^{-3}\theta .       \tag{7}
\]
In (7) divide by \(d^2\). The exponents in order are
\[
 2\zeta-2\sigma,\quad 1+c-2\sigma,\quad 2-\sigma,\quad
 \zeta-\sigma,\quad 1-2\sigma,\quad 1-\sigma-c,\quad
 1-\zeta-2\sigma,\quad 2-4\zeta-2\sigma,\quad 2-3\zeta-\sigma .
\]
All are strictly positive by (2). In particular \(1-\zeta-2\sigma=1-3\sigma-3\tau>0\).

Combine with NA (26) by the exact negative variance formula. The remaining proof of NA (27) uses (11) there and the same contraction with one high and one middle covariance. The two new ratios are \(e/\theta^2\asymp\lambda^{\zeta-\sigma}\) and \(\lambda^2r^2/d^2\asymp\lambda^{2(c-\sigma)}\). The ratio for the mean-dependent \(\lambda^3R\theta\) is \(O(\lambda^{\zeta-\sigma})\), and \(\lambda^3 R^{-1}\theta^3/d^2=O(\lambda^{2+\sigma-\zeta})\). Hence the small chart constants absorb the unscaled relative terms from the cubic and quartic. This proves \(\Phi''|_S\asymp D|_S\). The three half-cutoff errors in NH §7 remain superpolynomial since \(\theta/r\to\infty\) and \(R/\lambda\to\infty\) by powers.

### 5. Return to the original law

Use NK §§2–6 with these exponents. The dependence on (2) of NK can be replaced as follows.

* Here \(\sigma<1/3<.498\), so the patch counts, angular errors and \(b\omega_0\) in NK §2 have the same margins. The S margin is \(\lambda^{c-\sigma}\), and \(\omega_0/(\lambda R)=O(t^{-.998+(\sigma+\zeta)/2})\to0\). All target periods before renewal are at least four reference widths eventually. Thus NF (4) is proved for the original law.
* The joint posterior uses (5) of NK, with \(\lambda/R^2,\lambda R/r\) small. The observation schedule, gradient estimates and entropy comparison use exactly the same domains. In particular \(b^4 t^{-60}=o(b^{-2})\) and \(t^{-9+5\alpha}=o(1)\) in the selection and binning estimates.
* The stationary comparison uses the same even lengths and step sizes as NK §5, with \(t^{-7+4\alpha}\to0\). Thus (1) holds. The log integral per site on four periods at least \(s_b\) exceeds its infinite-volume value by between zero and \(C_\alpha L/b^4\), by that same proof.

For example, at rational t and \(B_i=2m,\ \log m\asymp t\), take \(h=s_b\) and \(v_0=\lceil100t V_B\rceil\). As in NK §6, sufficient log rank for omitting at most \(2^{-v_0}\) excited weight is \(O_\alpha(V_B L t^{-3\alpha})\). The deterministic log work of the SEED71qvzx construction has the same bound apart from polynomial factors in the work, because \(4\alpha<5\). Use a slightly larger fixed rational exponent if needed in choosing h. Every bound is for a fixed exponent.

**GAP.** No bound here makes the retained weighted count small in absolute terms at physical lengths. A native threshold crossing and a continuum mass gap remain open.
