# YM-SEED71qvzxoc. The last signed variance at the fourth frequency split

## Conditional statement

**Conjectured**, conditional on the explicit paper **Source-claims**. FB and FS below denote OA and OB, respectively. This separate argument isolates the norm required at each step of the last integration.

Use the notation of the companion signed soft row (FS), and the preliminary curvature in *A fourth band in the ordinary Wilson chart* (FB), choice C. Uppercase suffixes refer to SEED71qvzx, in particular NA, NL, NP, NV and NW. The statement is a proposed paper implication from those sources and the explicit signed inputs below. This proof treats neither the three-loop angular comparison nor the expansion of the preceding two bands as established here.

Use the full periodic Wilson product chart \(e^{v_e}e^{a_i}\), with all twelve angular columns, at a fixed allowed angle as in NK (3). The periods are between b and \(2b\). Write
\[
 \begin{gathered}
 L=\log t,\quad \lambda=t^{-1/2},\quad 0\le w\le .001,\quad
 \sigma=1+w,\quad d=b^{-1}\asymp\lambda^{3+w},\quad
 \theta=d/\lambda,\quad R=\lambda^{.95},\quad Q=\lambda^{1.01},
 \quad r=\lambda^{2.0025},\\
 S=[0,r),\qquad M=[r,Q),\qquad I=[Q,R),\qquad H=[R,\infty).
 \end{gathered}                                                       \tag{1}
\]
The bands use the maximum chord radius on the ordinary mean-zero co-closed slice. Here M is the **lower** middle band, denoted by N in FB. Put \(v=\lambda(z+m+i+y)\), \(p=z+m\), with arguments in the four successive bands. Use the actual product cutoffs
\[
    \|z\|_\infty<\epsilon\theta,\quad
    \|m\|_\infty<QL^{12},\quad \|i\|_\infty<RL^{12},\quad
    \|\lambda y\|_\infty<c_*R.
\]
Let \(\Xi(p)\) denote the negative log integral over H and I of the true Wilson density including the full log Jacobian. Put
\(\Phi(z)=-\log\int_M e^{-\Xi(z+m)}dm\) and denote its actual normalized conditional by E. No chart image selection is applied here. Use counting norms and \(O_L\) allowing fixed powers of logarithms. Write \(D=-\Delta_{\rm lat},\ G=P_MD^{-1},\ A=G^{1/2}\) with zero extension. Let \(Q_a=S_a''(0)\asymp D,\ S_j=S_0^{(j)}(0)\). All derivatives of \(\Xi,\Phi\) are in scaled variables.

Let \(C_{\le4},H_{\le4}\) be the scaled gradient and Hessian through grade four in NA (10) with the eliminated space **\(H+I\)**. Thus in NA notation \(\mathcal T_j,\mathcal L_j\) now refer to cutoff Q. We keep \(Q_a\) exact. Using the printed grade convention instead changes the Hessian by \(O_L(d^3)\) and the gradient by \(O_L(d^3Q)\). The linear gradient term from the two-loop coefficient is \(+\lambda^4 T p\), where \(T=-(W\beta_{H+I})''(0)\), \(W=\prod_i N_i\). Here and below the signs correspond to the negative log.

Use FB (2) on \(S+M\) throughout the cutoffs, namely
\[
                 \|\Xi''-Q_a-\lambda S_3[p]\|
                                         \lesssim_L\lambda^2Q^2.     \tag{2}
\]
In particular \(\Xi''|_M\asymp D|_M\). Put \(\mu=E m\). The following additional inputs need hold only when \(\|\mu\|_\infty\le\epsilon\theta\), uniformly in the indicated angles and soft inputs. For any unit soft h assume
\[
 \begin{split}
 \|P_M E(\Xi'-C_{\le4})\|_\infty
                                      &\lesssim_L \lambda^{6.012},\\
 \left(E\|P_M(\Xi''-H_{\le4})h\|_2^2\right)^{1/2}
                                      &\lesssim_L \lambda^{5.011},\\
 \left|E(\Xi''-H_{\le4})[h,h]+\lambda^6 C_*[h,h]\right|
                                      &\lesssim_L \lambda^{6.003},\\
                 \|C_*\|_{S\to S}&\lesssim_L R^{.01}+d^{.01}.
 \end{split}                                                         \tag{3}
\]
The third line must use the precise coefficient appearing in the signed preceding expansion. For example if it is the ordinary extensive \(C_{H+I}''(0)\) for the positive log, the last bound must control that coefficient or pay the difference to it. A bound for \(C_H''(0)\) suffices when the preceding expansion leaves exactly this term up to the third-line error. The third and fourth lines together have error \(O_L(\lambda^{6.003})\) relative to \(H_{\le4}\). A soft scalar or two-loop bound does not supply the first or second line. A projected mean is sufficient for the first, and a conditional second moment for the second.

**Conclusion under these inputs.** For every allowed fixed angle, \(\Phi''|_S\asymp D|_S\). The actual conditional mean on M obeys \(\|\Pi_s\mu\|_\infty=o(\theta r/s)\) by a power on every rectangular dyadic shell s in M. The unselected four-band law therefore has superpolynomially small half-cutoff probabilities on all four bands, using the upper-band estimates of FB.

**Evidence.** The estimates below are to be compared with the right sides at these versions of the preceding steps.

~~~sh
git show b3f6302fa:docs/plans/yang-mills-mass-gap/notes/YM-SEED71qvzxoa-four-band-conditional.md
git show 3dcdb98ab:docs/plans/yang-mills-mass-gap/notes/YM-SEED71qvzxob-signed-fourth-band.md
~~~

### 1. Preliminary moment bounds

Continue in z from zero under the temporary hypothesis
\[
             \|\Pi_s\mu\|_\infty\le\frac{\epsilon}{4}\theta r/s
                     \qquad(r\le s<Q),                               \tag{4}
\]
where \(s=2^j r\) and the top shell is clipped at Q. Since \(\sum_s r/s\le2\), this implies \(\|\mu\|_\infty\le\epsilon\theta/2\). Write \(p=b_0+u,\ b_0=z+\mu,\ u=m-\mu=A\chi\), and put
\[
       e=dQ,\qquad \eta=e/r,\qquad
       e\asymp\lambda^{4.01+w},\qquad
       \eta\asymp\lambda^{2.0075+w}.
\]
The strict power comparisons needed in NA §§6–7 are
\[
 \frac r\theta\asymp\lambda^{.0025-w},\quad
 \frac{e}{r^2}\asymp\lambda^{.005+w},\quad
 \frac{\lambda Q}{\eta}\asymp\lambda^{.0025-w},\quad
 \frac{\eta}{\theta}\asymp\lambda^{.0075},\quad
 \frac{e}{\theta^2}\asymp\lambda^{.01-w},\quad
 \frac{\lambda^2Q^2}{e}\asymp\lambda^{.01-w}.                       \tag{5}
\]
In particular \(\eta^2\ll e\). The lower conditional Hessian gives Poincaré and centered linear tails in the D metric by convex exhaustion, also for linear tilts. The inverse diagonal is \(O(Q^2)\) on M. Thus u has individual fixed moment norms \(O(Q)\), and \(O_L(Q)\) in maximum. As \(\theta\ll Q\), the cutoff error is superpolynomially small in the integrations below. This follows by the product cutoff of NA §1. The needed derivatives have polynomial bounds at fixed order, including those of the true marginals by conditional differentiation and the uniform chart inverse.

For completeness the part of NA preceding the mixed estimate uses only (2). With \(U=\nabla_\chi\Xi-\chi\),
\[
       H_1=\nabla_\chi U=\lambda A S_3[u]A+A D_1 A,
                  \qquad \|D_1\|\lesssim_L e .                      \tag{6}
\]
Indeed the angular change costs \(O_L(dQ+d^2)\), the mean cubic \(O_L(\lambda\theta Q)\), and the remainder \(O_L(\lambda^2Q^2)\). Set \(F=A S_3[h]A\). For \(B=F,A e_i\), or a sum or difference of two such columns, NA (17) gives \(\|B\|_{\rm HS}\lesssim_L Q,\ \|AB\|_{\rm HS}\lesssim_L1\). The centered component of (6) on B costs \(O_L(\lambda Q)\) in Hilbert–Schmidt second moment norm, by \({\rm Cov}(u)\preceq CG\) and \(\|A S_3[f] A\|_{\rm HS}\lesssim_L Q\|f\|_2\). The other term costs \(O_L(e/r)\). Poincaré then bounds \(E\|B^* U\|^2\lesssim_L\eta^2\). Two integrations by parts give \(E\chi\chi^*-I=-E H_1+E U U^*\), up to negligible errors. Since \(Eu=0\), we obtain
\[
 \begin{split}
 |E u_i u_j-G_{ij}|+
  |E\|F\chi\|^2-{\rm Tr} F^2| &\lesssim_L e,\\
 |E u_i l_1-E_{\rm G}u_i l_1|&\lesssim_L\eta c_1,\qquad
 |E u_i l_1 l_2|\lesssim_L\eta c_1c_2 .                              \tag{7}
 \end{split}
\]
Here \(l_j\) are linear forms in \(\chi\) of coefficient norms \(c_j\), and \(E_{\rm G}\) denotes the standard Gaussian comparator. The last row follows by integrating once on \(A e_i\) and using linear fourth moments. In particular \(E u_i u_j u_k=O_L(\eta Q^2)\).

### 2. The two-loop term in the mean equation

For the linear term at cutoff Q, NP (13) on the complete two-loop graph with a projected coordinate and one low leaf gives the rooted bound, and NL (1) gives the Fourier bound,
\[
       \|T\|_{\infty\to\infty}\lesssim_L1,\qquad
       \|\widehat T(k)\|\lesssim_L d+Q^2+\rho_k .
\]
These are coefficient estimates at zero, with \(d\ll Q\). The former also follows from NV (4) at \(j=2\) and two external legs. For the actual full determinant only its first four derivatives occur in that coefficient. No use of \(\lambda\ll Q\) is permitted here.

On a shell s in M put \(B_s=\lambda^4 Q_a^{-1}T\) with restriction and zero extension. The first norm of the restricted inverse of \(Q_a\) costs \(O_L(s^{-2})\) by the shell inverse argument of FB §6, since \(d\ll s\). As \(Q^2\ll r\), the preceding two estimates give
\[
 \|B_s\|_{\infty\to\infty}\lesssim_L\lambda^4/s^2
                         \lesssim_L\lambda^{-.005},\qquad
 \|B_s\|_{2\to2}\lesssim_L\lambda^4/s .
\]
The shell contains at most \(CW s^4\) frequencies. By Parseval the row second norm of a translation multiplier there is at most \(C s^2\) times its multiplier supremum. Its row first norm costs another \(C\sqrt W\). Consequently
\[
 \|B_s^2\|_{\infty\to\infty}\lesssim_L
        (s/d)^2\lambda^8/s^2 =\lambda^8/d^2\ll1 .
\]
Using \((I+B_s)^{-1}=(I-B_s)(I-B_s^2)^{-1}\), the inverse of \(Q_a+\lambda^4T\) on s costs \(O_L(\lambda^{-.005}s^{-2})\) in maximum norm. The unsquared test could not justify a Neumann expansion directly in that norm.

Use \(P_M E\Xi'=0\) up to negligible boundary errors. Retain \(Q_a+\lambda^4T\) on the left. Its z input vanishes by translation. By (3) and NA (10) the result obeys
\[
 \begin{split}
 \|(Q_a+\lambda^4 T)\mu\|_\infty\lesssim_L{}&
  \lambda^{6.012}
 +\lambda r\theta^2+\lambda Q e
 +\lambda^2 Q^2\theta
 +\lambda^2(\theta Q^2+\eta Q^2+\theta^3)\\
 &+\lambda^3 Q^3+\lambda d Q^2
  +\lambda^2 d Q^2+\lambda^4 Q^3+d^3Q.                              \tag{8}
 \end{split}
\]
For the cubic, the centered Gaussian contraction is spatially constant. The pair error in (7) gains a Q on the restricted stencil, giving \(\lambda Q e\). For the mean product \(S_3[b_0,b_0]\) split the two inputs as in (4), treating z as one piece at scale r. With larger scale s the cubic gains s on the input supports and their sum. The corresponding input is bounded by \(O(\theta r/s)\), so the cost before multiplication by \(\lambda\) is \(O_L(r\theta^2)\). This extra power matters at \(w=0\), where the unsplit \(\lambda Q\theta^2\) would be marginal after the inverse loss.

The one-loop quadratic in NA (11) costs \(O_L(Q^2)\) on \(\mu\). For the bare stationary quartic use \(E p_i p_j p_k=O_L(\theta Q^2+\eta Q^2+\theta^3)\) from (7). The \(\lambda^3\) terms use rooted bounds \(O_L(Q)\) and \(O_L(Q^{-1})\) on \(\mathcal L_3,\mathcal T_5\), and ordinary maximum moments. The angular variations of \(S_3,\mathcal T_4,\mathcal L_2\) use NA (11) and \(|a|\lesssim d\). The sextic tree and quartic loop cost \(O_L(\lambda^4Q^3)\). The \(d^3Q\) term allows for the exact quadratic convention above. Projections and smooth restrictions on the actual input supports are taken before absolute values, as in NA.

All costs on the right of (8) have exponent at least \(6.012\). In particular the pair, quartic and mixed cubic prices have exponents at least \(6.02\), and the mean cubic has exponent \(7.0025+2w\). Thus each shell obeys
\[
 \frac{\|\Pi_s\mu\|_\infty}{\theta r/s}
       \lesssim_L\frac{\lambda^{6.012-.005}}{\theta r^2}
       \lesssim_L\lambda^{.002-w}.
\]
This improves (4) strictly. At \(z=0\) translation gives zero mean on M. Continue on every segment in z to close (4) without any temporary hypothesis. In particular \(\|\mu\|_\infty\ll\theta\).

**Sharper shell comparison.** The Parseval estimate also applies to a single \(B_s\), giving \(\|B_s\|_{\infty\to\infty}\lesssim_L\lambda^4s/d^2\). Keep the squared estimate for \((I-B_s^2)^{-1}\). The inverse of \(Q_a+\lambda^4T\) therefore costs \(O_L(s^{-2}+\lambda^4/(d^2s))\). For a right-hand side of maximum norm K, its output divided by \(\theta r/s\) is bounded by
\[
             O_L\!\left(\frac{K}{\theta r^2}
               (r/s+\lambda^4r/d^2)\right).
\]
Here \(\lambda^4r/d^2\asymp\lambda^{.0025-2w}\ll1\). Thus the first line of (3) can even be weakened to \(O_L(\lambda^{6.006+\nu})\) for any fixed \(\nu>0\), since \(\theta r^2\asymp\lambda^{6.005+w}\). This gain uses the multiplier with cutoff Q. It need not hold with only the earlier cutoff R.

### 3. The variance with a mixed moment in place of a uniform remainder

Set \(J_h=\chi^*F\chi,\ Y=U\cdot F\chi,\ W_1=A F\chi\). As in NA (22)–(23),
\[
 \begin{split}
  {\rm sd}(Y)&\lesssim_L\eta,\qquad
  {\rm Var}(J_h)=2{\rm Tr} F^2+O_L(e),\\
 {\rm Cov}(J_h,B)&=E(F\chi\cdot\nabla_\chi B)-{\rm Cov}(Y,B).
 \end{split}                                                         \tag{9}
\]
For precision, \(\nabla Y=FU+H_1 F\chi\). The first term and \(A D_1 W_1\) have second moment norm \(O_L(\eta)\). In \(\lambda A S_3[u]W_1\) the centered cost follows by differentiating the two linear inputs and using NA (17), yielding \(O_L(\lambda Q)\). Its Gaussian mean is zero by disjoint frequencies of h and M. The difference costs \(O_L(\lambda Q\eta/r)\) by the second row of (7), a Q gain on the cubic and the squared row sum \(O_L(1)\) of \(A F\). This proves the standard deviation bound. In the covariance identity with \(B=Y\) the differentiated term equals
\[
 {\rm Tr}F^2(I-E\chi\chi^*)+
 \lambda E S_3[u,W_1,W_1]+ E W_1^*D_1 W_1 .
\]
It costs \(O_L(e+\lambda Q\eta)=O_L(e)\) by (6)–(7). Subtract \({\rm Var}(Y)\), then use the identity with \(B=J_h\). This proves (9).

Write
\[
 \lambda^{-1}\Xi'[h]=J_h/2+l\cdot\chi+B,\qquad l=A S_3[h]b_0 .
\]
The local cubic difference moved to h or the M test gives
\(\|l\|\le C\|b_0\|_\infty\le 2C\epsilon\theta\) with **no** logarithmic loss, using \(\|D^{1/2}h\|\le 2r\) and \(\|A\|\le1/r\). By the mixed line of (3),
\[
 \nabla_\chi B=\tfrac{\lambda}{2}A\mathcal T_4[h,u,u,\cdot]+A B_1,\qquad
                      (E\|B_1\|^2)^{1/2}\lesssim_L e .                \tag{10}
\]
Indeed all translation-invariant linear multipliers, including T, give zero between S and M. The quartic with a \(b_0\) costs \(O_L(\lambda\theta Q)\) before A, the angular change of the cubic costs \(O_L(dQ)\), and the other terms from NA (10) cost \(O_L(\lambda^2Q^2+\lambda dQ+\lambda^3Q^2)\). The residual from (3) divided by \(\lambda\) costs \(O_L(\lambda^{4.011})\), within e by (1).

The centered part of the first vector in (10) costs \(O_L(\lambda Q)\) by vector Poincaré and the shifted diagonal form of NA (17) on its derivative. Its mean costs \(O_L(\lambda e/r)\), by the first line of (7) and disjoint-frequency Gaussian subtraction. Thus \({\rm sd}(B)\lesssim_L\eta\). In (9) with this B the differentiated term equals
\[
       \tfrac{\lambda}{2}E\mathcal T_4[h,u,u,W_1]+E W_1\cdot B_1 .
\]
The first cost is \(O_L(\lambda Q\eta)\) by (7) on one u against the other u and a row of \(W_1\), followed by Cauchy between the h entries and row norms and the absolute rooted sum of \(\mathcal T_4\). The second costs \(O_L(e)\) by ordinary Cauchy. In particular (10) uses no supremum over a random input. The covariance with Y costs \(O_L(\eta^2)\), so \({\rm Cov}(J_h,B)=O_L(e)\). The differentiated linear term has zero expectation, giving \(|{\rm Cov}(J_h,l\cdot\chi)|\lesssim_L\eta\theta\). With (5), the only unsaved contribution is the variance of \(l\cdot\chi\), whence
\[
 \left|\lambda^{-2}{\rm Var}(\Xi'[h])-\tfrac12{\rm Tr}F^2\right|
         \le C\epsilon^2\theta^2+O_L(e+\eta\theta).                    \tag{11}
\]

### 4. Restoration at the last cutoff

The actual identity with fixed cutoffs is
\(\Phi''[h,h]=E\Xi''[h,h]-{\rm Var}(\Xi'[h])\).
Use the last two lines of (3). The two-loop coefficient obeys
\[
 \lambda^4|T[h,h]|\lesssim_L\lambda^4(d+Q^2+r)
          \lesssim_L\lambda^{6.0025}\ll d^2
\]
by NL and translation. This is the smallest explicit power margin in the soft row at \(w=.001\). The angular and remaining grade-four costs \(O_L(\lambda^2d Q+\lambda^4 Q^2)\) are also \(o(d^2)\). The three-loop assumption gives \(O_L(\lambda^{6.0095})\) or smaller. All these comparisons use \(d^2\asymp\lambda^{6+2w}\).

In the bare cubic move a difference to h, for cost \(C\lambda\epsilon\theta d_h\) with \(d_h=\|D^{1/2}h\|\). The mixed angular cubic costs \(C\lambda d\epsilon\theta\). Both constants are free of logarithms. The one-loop cubic and the stationary quintic in the potential cost in the Hessian
\[
 O_L\big(\lambda^3 Q\theta+
       \lambda^3 Q^{-1}(\theta Q^2+\eta Q^2+\theta^3)\big)
                                                =o(d^2).
\]
For \(\mathcal T_4\), (7) gives the Gaussian contraction up to \(O_L(e)\) before scaling, besides the two mean arguments. The latter cost at most \(C\epsilon^2\theta^2+o(\theta^2)\). Terms with a \(\mu\) use the strict power in §2, and with two z arguments the high correction in NA (12) vanishes since sums of two soft frequencies cannot reach Q. The remaining bare local \(S_4\) uses only bounded incidence.

Subtracting (11) gives
\[
 \begin{split}
 \Phi''[h,h]={}&Q_a[h,h]+O((\epsilon+\epsilon^2)d_h^2)+o(d_h^2)\\
 &+\lambda^2\left\{\mathcal L_2[h,h]
       +\tfrac12{\rm Tr}\,G\mathcal T_4[h,h]-\tfrac12{\rm Tr}F^2\right\}.
 \end{split}
\]
The braces are exactly the single one-loop expression with action covariance \(G_{H+I}+G_M\) and **one** full negative Jacobian Hessian. Indeed \(P_{H+I} S_3[h,h]=0\), and the two other pairings in NA (12) supply the mixed trace with coefficient minus one. By NA §4 the braces are \(O_L(r^2)\). After scaling their ratio to \(d^2\) has exponent \(.005-2w>0\). Since \(d_h\gtrsim d\), choosing the fixed chart constants small proves the curvature assertion.

At fixed a the remaining mean \(E z\) under the soft marginal is zero by translation. The inverse diagonal on S is \(O(r^2)\), so the soft half-cutoff cost is at most \(CW\exp(-c_1\epsilon^2\theta^2/r^2)\). This is superpolynomial by (5). The analogous M estimate follows from §2, and the upper two from FB. All refer to the chart before any image selection.

The FS convention \(\mathfrak M_6^H\) for the negative log corresponds to \(C_*=-\mathfrak M_6^H\). For the lower curvature and the cutoff result alone one may replace the last bound of (3) by \(\lambda^6\sup_{\|h\|=1,\,h\in S} C_*[h,h]\le o(d^2)\). The upper curvature claim would then be omitted. This suffices for the last-scale lower log-concavity step of NF, since the mixed comparisons when lifting the higher bands use FB and do not differentiate this coefficient.

**GAP.** Equations (2) and (3) are explicit inputs at the new exponents. In particular a formal computation at fixed volume of the upper signed coefficient is insufficient without the true-law errors in (3). The argument gives a conditional curvature and cutoff result. It does not establish the required physical-scale seed or a continuum gap.
