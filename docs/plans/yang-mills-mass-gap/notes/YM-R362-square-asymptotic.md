# YM-R362 | An absolute error for the periodic Wilson pressure at square-root periods

## Result

Consider the periodic four-dimensional fundamental \(SU(2)\) Wilson law with probability Haar and total action \(S=\sum_p(1-\operatorname{Re}U_p)\) in unit quaternions. Use integer periods \(b\le N_i\le2b\), \(W=\prod_i N_i\), \(q=9(W-1)\), \(L=\log t\) and \(D_N\) the determinant of the ordinary periodic scalar Laplacian with the constant mode omitted. Put
\[
 \begin{gathered}
 I_N=\int e^{-tS}\,dU,\qquad
 j(t)=\int e^{-t(1-\operatorname{Re}u)}\,du,\qquad
 Z_N=I_N/j(t)^{3W},\quad c_H=(2\pi^2)^{-1},\\
 B_*(t)=3\log\!\left(\frac{c_H(2\pi/t)^{3/2}}{j(t)}\right)+\frac{\beta}{t},
 \qquad
 \eta_N=\frac W{t^2}+\frac{b\log(2b)}t+\frac{b^2}{t L}
                                  +\frac{t^{-1/4}}{L}.
 \end{gathered}
\]
Here \(\beta\) is the common coefficient of YM-R360 and \(\gamma_N\) below is the uniformly bounded angular constant of YM-R162. We propose the following statements conditional on the inputs in this note. For sufficiently large \(t\) and sufficiently small fixed \(c_0>0\), uniformly in
\[
                        \sqrt L\le b\le c_0\sqrt t ,
\]
one has
\[
 \boxed{\begin{aligned}
 Z_N&=e^{W B_*(t)}
          \frac{W^{3/2}t^{3/2}}{2^{9/2}\sqrt\pi\,D_N^3}
                       \big(L+\gamma_N+O(L\eta_N)\big),\\
 t\mathbb E_N S&=q/2+3+\beta W/t
                       -\frac1{L+\gamma_N}+O(\eta_N).
 \end{aligned}}                                                       \tag{1}
\]
Here \(\mathbb E_N\) is for the actual ordinary probability. In particular, the following weaker log estimate uses **no signed insertion**:
\[
 \boxed{\quad
 \log Z_N=W B_*(t)+\tfrac32\log W-3\log D_N+
                   \tfrac32 L+\log L+O(1).
 \quad}                                                             \tag{2}
\]
At the largest widths \(\eta_N=O(c_0^4)+o(1)\). Equation (2) retains the coefficient of \(\log L\), which YM-R354 alone did not resolve at this endpoint. Equation (1) need not resolve the additive constant in the log or the \(1/L\) correction to the slope there.

For any three integers \(b\le n_i\le2b\) write \(V=\prod_{i=1}^3 n_i,\ B=(b,n_1,n_2,n_3)\), \(C=(2b,n_1,n_2,n_3)\), \(K=2\log Z_B-\log Z_C\). With the scalar shape product \(\Phi\) of Section 4,
\[
 \begin{aligned}
 K&=\tfrac32 L+\log\!\left(\frac{(V/b^3)^{3/2}}{\sqrt\pi\,\Phi^3}\right)
                    +2\log(L+\gamma_B)-\log(L+\gamma_C)+O(\eta_C),\\
 tK'&=\tfrac32+\frac2{L+\gamma_B}-\frac1{L+\gamma_C}+O(\eta_C).
 \end{aligned}                                                       \tag{3}
\]
The prime fixes all lengths. In particular \(K=\tfrac32L+\log L+O(1)\) even at the upper edge. At \(b=O(\sqrt{t/L})\) the derivative formula gives \(tK'=\tfrac32+1/L+O(L^{-2})\).

## Labels

**conjectured**. Conditional paper synthesis. The most important assumptions are the fixed-tuple comparison in YM-R359, the background coefficient in YM-R360, the empirical coverage test of YM-R355 with the deterministic YM-R351 chart, and for (1) the separate insertion estimate of YM-R361. We use the scalar and angular comparisons of YM-R326 and YM-R162. These are analytic inputs, with no new numerical evidence or formal replay here.

## Evidence

### 1. The weaker log statement and its dependencies

Use exactly the domain \(\mathcal A\times\mathcal B_5\) of YM-R351 (1) with a common choice of small fixed chart constants, the ordinary mean-zero transverse slice, the pin \(g_0=1\), counting metric on the slice and \(\sqrt W\,|da|\) on the constants. At each fixed \(a\in\mathcal A\) write \(S_0=S_a(0),\ z=tS_0,\ Q=S_a''(0)\). Let \(Y_N,G_N\) have the meanings in YM-R359 (1), with \(G_N=(2\pi/t)^{q/2}/\sqrt{\det Q}\). In particular \(Y_N\) excludes \(e^{-z}J(a,0)\). By that estimate and YM-R360 (1),
\[
       \log(Y_N/G_N)=\beta W/t+e_a+O(W/t^2),\qquad
       e_a=\frac Wt(\beta_N(a)-\beta),\qquad |e_a|\le C b^2/t.       \tag{4}
\]
The sign of the quadratic Jacobian term in the coefficient is positive, with the Gaussian covariance extended by zero outside the slice, in all three uses in YM-R359 to YM-R361. This background is not a saddle chosen as a function of the data.

For (2) alone use \(I_{\rm chart}\le I_N\le32 I_{\rm chart}\) from YM-R351 (4), which uses YM-R350 in its probability argument. In particular that step needs only a constant probability of coverage. The chart volume has factor \(c_H^{3W+1}W^6\) outside the angular and transverse integrations. Since \(W/t^2\le16 c_0^4\), (4) bounds the transverse ratio by \(e^{\beta W/t}\) times fixed positive factors above and below. Use the unweighted angular comparison YM-R326 (10), valid since \(t\ge\log^2(2b)\) for large \(t\). This gives
\[
 I_N\asymp c_H^{3W+1}W^6(2\pi/t)^{q/2} e^{\beta W/t}
                         W^{-9/2} D_N^{-3}t^{-3} L .
\]
Since \(q/2=9W/2-9/2\), dividing by the exact \(j(t)^{3W}\) and taking logs gives (2). No high-probability statement about empirical averages or signed mean from YM-R361 is needed for this deduction. A useful consequence of (4) itself is
\[
          {\rm osc}_{a\in\mathcal A}\log(Y_N/G_N)
                      \le C(b^2/t+W/t^2).                           \tag{5}
\]
The oscillation is unchanged by the large common factor. Formula (5) is the extra input for a possible multiplicity estimate in another transfer direction.

### 2. Retain the handle and the centered test

For (1) use the fixed smooth cutoff \(w=\prod_i\chi(H_i)\) on the four based handles of YM-R162, with \(\chi(h)+\chi(-h)=1\), \(0\le\chi\le1\), supported within angle \(0.53\pi\). Take it invariant under conjugation. Put \(w_0=w_a(0)\). Choose \(c_0\) small enough for the bounds above, the insertion estimate YM-R361 and the empirical estimate YM-R355 (3) at exponent 100. We justify the probability step explicitly. For \(b\ge L^8\), the latter bound gives \(b\Gamma\le C_{100} b/\sqrt t\le C_{100} c_0\). For \(b<L^8\), it gives \(b\Gamma\le C_{100} L^{17/2}/\sqrt t\). Thus the deterministic continuation in YM-R351 applies, since \(b\ge\sqrt L\) eventually exceeds its lower threshold. Whenever \(w\ne0\) on this event no sign shift is needed. Summation over sign shifts gives \(\sum_{\rm signs}w=1\) pointwise. In particular for any bounded test \(f(S)\),
\[
 \left|\int f(S)e^{-tS}dU-
         16\int_{\rm chart} w f(S)e^{-tS}dU\right|
                       \le 16 t^{-100} I_N\sup|f| .                \tag{6}
\]
This uses the actual Wilson probability of failure. It does not require chart images to be disjoint after taking sign translates.

With \(\nu\) the normalized transverse law at fixed \(a\), set
\[
 F_N=tS-q/2-3-\beta W/t,\qquad
                 \delta_N=W/t^2+b\log(2b)/t .
\]
By YM-R361 (2),
\[
 \mathbb E_\nu w=w_0+O(\delta_N),\qquad
 \mathbb E_\nu(w F_N)=(z-3+e_a)\mathbb E_\nu w+O(\delta_N).           \tag{7}
\]
An error in the amplitude is not multiplied here by the extensive term \(W\beta_N(a)/t\). The exact mean of the weight multiplies this term before the subtraction. We use \(\sup |F_N|\le C t W\) in (6). This is harmless with \(W\le16t^2\).

### 3. Angular error and the signed constant

Use the quantities
\[
 L_a=W^{3/2}D_N^3 J(a,0)/\sqrt{\det Q},\quad
 dM=W^3 e^{-z} L_a\,da,\quad
 P_N=16 c_H^{3W+1}W^{3/2}(2\pi/t)^{q/2} D_N^{-3} e^{\beta W/t}.
\]
After (6) the two integrals divided by \(P_N\) are the integrals against \(dM\) of the two expectations (7) times \(e^{e_a+O(W/t^2)}\), up to the coverage errors. Section 1 gives \(I_N/P_N\le C t^{-3}L\), so the latter errors are \(O(t^{-10}t^{-3})\) even for \(F_N\).

All constants below may be chosen for a fixed upper bound on \(c_0\). In (4) the exponents after the subtraction are bounded. Hence replacing the product of the transverse factors respectively by \(w_0\) and \((z-3)w_0\) costs at most
\[
            C(1+z)\big(\delta_N+|e_a|+|e^{e_a}-1|\big)
\]
pointwise, by (7). Integrate using YM-R360 (2) and \(\int_{\mathcal A}(1+z)dM\le C t^{-3} L\), obtaining an error of size at most
\[
 C t^{-3}\left[L\delta_N+\frac{b\log(2b)L}{t}+\frac{b^2}{t}\right].
                                                                         \tag{8}
\]
This is where the integrated estimate improves the \(b^2/t\) error by one logarithm after division by the main term.

For clarity, the two remaining angular inputs are
\[
 \begin{aligned}
   \int_{\mathcal A}w_0\,dM&=\pi^6(2t)^{-3}
                         \big(L+\gamma_N+O(t^{-1/4})\big),\\
   \int_{\mathcal A}(z-3)w_0\,dM&=\pi^6(2t)^{-3}
                                      \big(-1+O(t^{-1/4})\big).
 \end{aligned}                                                       \tag{9}
\]
Here we use only the collinear quotient and angular integrations of YM-R162 Sections 2, 3 and 6, with YM-R326 (2) for the off-line comparison. We recall why these apply to all the indicated periods. Set \(y_i=W^{1/4}\operatorname{Im}e^{a_i}\) so \(z=2t\sum_{i<j}|y_i\times y_j|^2\). The comparison quotient \(L_{*,a}\) of YM-R346 Section 2 agrees with \(L_a\) on collinear tuples. The twist bound and YM-R326 give
\[
         |\log L_a-\log L_{*,a}|\le C\log(2b)\sqrt{z/t}.
\]
The comparison quotient is bounded, and the exponential of the right side costs at most \(C e^{z/4}\). Thus the mass estimate for \((1+z)dM\) follows by the radial upper integral of YM-R326 Section 4. The additional factor for the quotient difference costs in total
\(O(t^{-3}L t^{-1/2}\log(2b))=O(t^{-3}t^{-1/4})\)
in each integral. The part of the cap outside the tube has \(S_0\ge c\kappa^4\). Indeed the distance squared from a common line is bounded by \(C\sqrt{S_0/W}\). This allows extension to the caps for the comparison quotient. The bounded Lipschitz amplitude, extended by zero, is
\[
      w_0\,(D_N(\theta)/D_N)^{-2}
                 \prod_i(1-|y_i|^2/\sqrt W)^{-1/2},\qquad
                    \theta_i=2N_i |a_i|.
\]
It equals one at zero. The ratios \(N_i/W^{1/4}\) are bounded above and below, and the cutoff vanishes before the cap boundary. Thus the radial formulas used in (9) have the same uniform constants as in YM-R162. This application does not import the old restriction \(t\ge b^{48}\) used for that note's separate transverse calculation.

Use (8)–(9) and \(16 c_H(t/(2\pi))^{9/2}\pi^6(2t)^{-3}=t^{3/2}/(2^{9/2}\sqrt\pi)\). This proves the first line of (1). For the second, divide the signed integral by the positive one. Its denominator in the common units is comparable to \(L\) by Section 1. The centered ratio therefore equals \(-1/(L+\gamma_N)+O(\eta_N)\), since the common-unit errors are \(O(L\eta_N)\). No log error has been differentiated.

### 4. Arbitrary spatial lengths in the short box

Write \(k\) for a centered spatial frequency in integer units, and let
\[
  \cosh\omega_k=1+2\sum_{i=1}^3\sin^2(\pi k_i/n_i),\qquad
                    \Phi=\prod_{k\ne0}\tanh^2(b\omega_k/2).
\]
At each nonzero spatial frequency the product along time length \(j\) is \(4\sinh^2(j\omega_k/2)\), by the two factors \(1-e^{-j\omega_k}\) and the exponential prefactor. For zero spatial frequency the reduced product is \(j^2\), obtained by removing \(2(\cosh\omega-1)\) before taking \(\omega\to0\). Hence \(D_C/D_B^2=4/(b^2\Phi)\). Since \(n_i\le2b\), \(b\omega_k\ge c|k|\) and \(\Phi\asymp1\). In (1) the bracket divided by \(L\) stays bounded away from zero by Section 1, so the mean value bound for log permits the additive \(O(\eta_N)\) comparison. Using \(W_C=2W_B=2b V\) gives
\[
  \frac{W_B^3}{W_C^{3/2}}\left(\frac{D_C}{D_B^2}\right)^3
                        \frac1{2^{9/2}\sqrt\pi}
     =\frac{(V/b^3)^{3/2}}{\sqrt\pi\,\Phi^3}.
\]
Both extensive terms cancel. The exact derivative satisfies \(tK'=t\mathbb E_C S-2t\mathbb E_B S\), since the kinetic normalizers cancel identically. Here \((q_C-2q_B)/2-3=3/2\). Substitution gives (3).

## Not done / not checked

GAP: The inputs in YM-R355 and YM-R358 through YM-R361 require their own reviews. The bounded error depends on the new Gaussian cancellation and the angular coefficient estimate. The sharper insertion also uses the independent signed comparison. None of the short-box statements gives a small absolute cost on the physical family, a continuum construction, uniqueness or a mass gap.

## Resume here

Separate the weaker statement (2) from (1) when checking any later use. In particular check (5) with the angles of the long-axis transfer before applying a multiplicity argument. At larger periods the average size restriction itself needs to be reconsidered.
