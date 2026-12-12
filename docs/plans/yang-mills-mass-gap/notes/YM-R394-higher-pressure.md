# YM-R394 | A second pressure correction on enlarged periodic boxes

## Result

For the four-dimensional fundamental \(SU(2)\) Wilson field put \(I_N(t)=\int e^{-tS}\,dU\), with product probability Haar and \(S=\sum_p(1-\operatorname{Re}U_p)\) in unit quaternions. Write \(W=\prod_i N_i,\ L=\log t,\ c_H=(2\pi^2)^{-1}\), and
\[
 \begin{gathered}
 D_N=\det{}'\Delta_N,\quad
 \mathfrak d_4=\int_{[-\pi,\pi]^4}\log(4\textstyle\sum_i\sin^2(k_i/2))
                                        \,\frac{d^4k}{(2\pi)^4},\\
 B(t)=3\log\big[c_H(2\pi/t)^{3/2}\big]+\beta/t+\delta/t^2,\qquad
 P(t)=B(t)-3\mathfrak d_4,\qquad T_0=\tfrac32 L+\log L .
 \end{gathered}
\]
Here \(D_N\) is the product of the nonzero eigenvalues of the ordinary periodic scalar Laplacian. Use the actual continuous Gaussian coefficients \(\beta\) of YM-R360 and \(\delta\) of YM-R393 with their signs. Under the inputs below, for all sufficiently large \(t\) and integers
\[
                 \sqrt t\le b\le t^{5/8}/L^6,\qquad b\le N_i\le2b ,
\]
we propose
\[
  \boxed{\displaystyle
    I_N(t)=e^{W B(t)}
       \frac{W^{3/2} t^{3/2}}{2^{9/2}\sqrt{\pi}\,D_N^3}
               \left(L+\gamma_N+O(t^{-1/16}L^C)\right) .}            \tag{1}
\]
The bounded angular number \(\gamma_N\) is exactly the one used in YM-R362 (9). In particular
\[
               \log I_N(t)=W P(t)+T_0+O(1).                          \tag{2}
\]
For the thermodynamic pressure per site \(p(t)=\lim_{\min N_i\to\infty}\log I_N(t)/W\) one additional entropy input gives
\[
 \boxed{\displaystyle
     p(t)=P(t)+O(t^{-5/2}L^{25}) .}                                   \tag{3}
\]
These are proposals for the unnormalized-by-one-link Wilson integral. If using \(I_N/j(t)^{3W}\) as in YM-R362 subtract \(3\log j(t)\) from the bulk log per site everywhere. The one-link normalization cancels in the time-doubling cost.

## Labels

**conjectured**. Conditional synthesis of the two-frequency chart, the two transports and the finite entropy comparison. This argument for the unsigned integral does not require a signed derivative estimate. It does not identify either coefficient with another source's perturbative convention. No simulation or formal replay.

## Evidence

### 1. Assumptions and order of use

Use a common sufficiently small set of chart parameters at the fixed exponent needed below.

1. The ordinary chart is \(U_{x,i}=g_x e^{v_{x,i}} e^{a_i}g_{x+i}^{-1}\) with \(g_0=1\). The allowed constant tuple has \(N_i|a_i|<0.55\pi\) and \(b\,{\rm dist}(a,\mathcal C)<\kappa\) for the cone of collinear tuples. Use the mean-zero co-closed slice of dimension \(q=9(W-1)\). Put \(\lambda=t^{-1/2}\), \(r=t^{-1/8}\), and split at \(\rho_\infty(p)<r\) as in YM-R373 (2). In the product domain \(\|v_L\|_\infty<\epsilon_*/b,\ \|v_H\|_\infty<d_*r^2\), use invertibility and the marginal and conditional estimates of YM-R373, including its mean estimate (6). Use injectivity from YM-R375. For global coverage use YM-R380 (2) with failure \(t^{-40}\) and its clause for fields with all four based handle angles at most \(0.53\pi\). This step uses the small-cube comparison YM-R374 at a smaller width of order \(\sqrt t\). That comparison must come from the earlier short-box estimates, separately from (1).
2. At each allowed \(a\), use the local log integral YM-R390 (2) and its coefficient identity (23). Apply YM-R387 (2), (17) to the first term, YM-R393 (1) to the second, and the angular inputs recalled in YM-R362 (9). The angular integrations involve no domain of transverse fields. In particular their use here does not require extending the earlier fifth-norm transverse estimates to the present widths.
3. Only for (2) use the scalar determinant estimate in YM-R371. Only for (3) also use the finite pressure error of YM-R398 (3). This last input comes from YM-R397 and the rectangular extension of YM-R388. It uses no value of \(p(t)\) from (3) of the present note.

Constants in \(O_*(\cdot)\) permit fixed powers of \(L\), uniform in the stated periods and angular domain.

### 2. The actual based handles in the product chart

For fixed \(a\) let \(\nu_a\) be the actual transverse probability in the product domain. Put \(x=v/\lambda\), split \(x=z_L+y_H\), and let \(m_H(z_L)\) be the conditional mean of \(y_H\). Set \(u=z_L+y_H-m_H(z_L)\). With \(D\) the positive scalar Laplacian on mean-zero arrays, the needed estimates are
\[
       \|m_H(z_L)\|_\infty\le C\lambda r^{-2} L^4,\qquad
       \mathbb E_{\nu_a}|\langle f,u\rangle|^2
                     \le C\langle f,D^{-1}f\rangle.                 \tag{4}
\]
Omit the constant frequency on the right and allow ambient tests. Indeed the low variable has mean zero by translation invariance and the absence of a constant component. Its variance bound follows from low marginal curvature. The centered high part has zero conditional mean and the high conditional curvature gives its conditional variance bound. Add these estimates using orthogonality of the two frequency sets. The first estimate is YM-R373 (6). No claim of pointwise convexity of the full potential is used.

For a test on a single straight coordinate line the right side of (4) is at most \(C\|f\|_2^2\) in counting norm. At fixed longitudinal frequency \(k\), the normalized sum of \((\rho_k^2+\rho_{p_\perp}^2)^{-1}\) over the three transverse frequencies is bounded. For \(p_\perp\ne0\) use the integrable inverse-square shell sum in three dimensions. For \(p_\perp=0\) the nonzero longitudinal term is at most \(C b^2/b^3\). The missing full zero is omitted. Apply the one-dimensional Parseval identity. A test on a subinterval extended by zero on the line is allowed.

Consider one straight handle. Move all constant factors to the right, conjugating each fluctuation by a deterministic power of \(e^{a_i}\). Removing \(\lambda m_H\) in the exponents costs at most \(C b\lambda^2 r^{-2} L^4\) in the product, by telescoping unit factors and the Lipschitz bound for quaternion exponentiation. For the remaining exponents \(u_j'\) (now including \(\lambda\) and the conjugations), put \(A_k=\sum_{j=1}^k u_j'\) and \(Q_k=\prod_{j=1}^k e^{u_j'}\) in line order, \(Q_0=1\). Equation (4) gives \(\mathbb E|A_k|^2\le Ck\lambda^2\) and \(\mathbb E|u_j'|^2\le C\lambda^2\). Thus for line length \(n\le2b\),
\[
 \begin{split}
  |Q_n-1|&\le C\sum_j|u_j'|^2+
                           \left|\sum_j Q_{j-1}u_j'\right|\\
          &\le C\sum_j|u_j'|^2+|A_n|+
                                  \sum_{j<n}|u_j'||A_j|.
 \end{split}
\]
In the last line use summation by parts with \(Q_{j-1}-Q_j\) on the left of the partial sum. The quadratic exponential remainder holds for all imaginary arguments. Cauchy in probability gives an expected error at most \(C(b\lambda^2+\sqrt b\,\lambda+b^{3/2}\lambda^2)\). The conditional mean was removed **before** this estimate, so no sum of its products with partial sums occurs.

Use the smooth based handle weight \(w=\prod_i\chi(H_i)\) of YM-R362, where \(\chi(h)+\chi(-h)=1,\ 0\le\chi\le1\), supported at angles at most \(0.53\pi\). Denote by \(w_0\) its constant-tuple value. The preceding estimate proves
\[
       |\mathbb E_{\nu_a}w-w_0|
         \le C(b\lambda^2 r^{-2} L^4+\sqrt b\,\lambda+b^{3/2}\lambda^2)
         =O_*(t^{-1/16}).                                           \tag{5}
\]
This is an absolute estimate uniform even at \(w_0=0\). The largest power is \(b^{3/2}/t\). This argument controls an expectation and gives no estimate on its coupling derivative.

### 3. Sum the sign images and the angles

The 16 wrapping sign changes preserve Haar and every face price. Each changes the sign of precisely the corresponding based handle among the four. Thus the exact sum of the transformed \(w\)'s is one. Denote the image of the **unsigned** product chart by \(\mathcal U\). By the no-sign part of the coverage estimate,
\[
      \left|I_N(t)-16\int_{\mathcal U} w\,e^{-tS}\,dU\right|
                                  \le16t^{-40} I_N(t).              \tag{6}
\]
This uses coverage for the original field when \(w\ne0\). A count of the overlapping signed image volumes would not justify the leading constant.

Use the same counting convention as YM-R362. Let \(z=tS_a(0)\), \(Q_a=S_a''(0)|_{\mathscr V}\), and \(J(a,0)\) the absolute Jacobian on the slice with angular length \(\sqrt W|da|\). Put
\[
 \begin{gathered}
  L_a=W^{3/2}D_N^3 J(a,0)/\sqrt{\det Q_a},
   \qquad dM=W^3 e^{-z} L_a\,da,\\
  C_N=16 c_H^{3W+1} W^{3/2}(2\pi/t)^{q/2}D_N^{-3}
                         \exp\{W(\beta/t+\delta/t^2)\}.
 \end{gathered}
\]
The measure factor before the two integrations is \(c_H^{3W+1}W^6\), since the pinned gauge removes \(W-1\) site measures from \(4W\) links and the twelve angular directions give \(W^6\). The rescaling \(v=\lambda x\) in the transverse integral combines with the Gaussian factor to give \((2\pi/t)^{q/2}\). The split \(W^6=W^{3/2}W^3 W^{3/2}\) accounts respectively for the outside factor, measure and determinant quotient. The integral on the right side of (6), including 16 and divided by \(C_N\), is
\[
         \int_{\mathcal A} \mathbb E_{\nu_a}w\,\exp(e_a+R_a)\,dM ,
        \qquad e_a=(W/t)(\beta_N(a)-\beta).
\]
Here the uniform error has the bound
\[
 \begin{aligned}
   |R_a|&\le C L^C\left(\frac{b^3}{t^2}+
                               \frac{b^4}{t^3}+\frac{b^6}{t^4}\right)
                 =O_*(t^{-1/8}).                                    \tag{7}
 \end{aligned}
\]
The first term uses YM-R393. The last two are YM-R390 at the actual angle and periods. In particular this calculation never discards the extensive term \(W\delta/t^2\) on size grounds.

The angular integration needed for the first coefficient is
\[
 \begin{aligned}
 \int_{\mathcal A} |e^{e_a}-1|\,dM
       &\le C t^{-3}L\big(b\log(2b)/t+b^2/t^{3/2}\big),\\
 \int_{\mathcal A} dM&\le C t^{-3} L,\qquad
 \int_{\mathcal A} w_0\,dM
       =\pi^6(2t)^{-3}\big(L+\gamma_N+O(t^{-1/4})\big).             \tag{8}
 \end{aligned}
\]
The first inequality is YM-R387 (17), using the distance to the collinear cone instead of the entire cap radius. The last two follow from the angular part of YM-R362 Section 3. To see the range, the normalized sine coordinates \(y_i=W^{1/4}{\rm Im}\,e^{a_i}\) give \(z=2t\sum_{i<j}|y_i\times y_j|^2\). The determinant replacement off the cone has log error at most \(C\log(2b)\sqrt{z/t}\). Its exponential is bounded by \(C e^{z/4}\), and the difference costs \(O(t^{-3}L\log(2b)/\sqrt t)\) in the integral. This is \(O(t^{-3-1/4})\) here. Outside the tube the action at zero is bounded away from zero. The collinear angular integral and its Lipschitz amplitude have the same bounded shape parameters as in that note. This uses the separated angular computation, without the old restriction on \(b^2/t\) in a transverse error estimate.

Equations (5), (7), (8) and \(0\le w,w_0\le1\) justify replacement of the integrated expression by \(\int w_0\,dM\) with error \(O_*(t^{-3-1/16})\). For example the amplitude error uses \(\int e^{e_a}dM\le C t^{-3}L\). No uniform smallness of \(e_a\) over the cap is required. The relative error of (6) can now be absorbed for large \(t\). Finally
\[
           16 c_H(t/(2\pi))^{9/2}\pi^6(2t)^{-3}
                       =\frac{t^{3/2}}{2^{9/2}\sqrt\pi}.
\]
This proves (1).

### 4. Remove the scalar determinant and take the pressure limit

At bounded aspect ratio YM-R371 gives
\(\log D_N=W\mathfrak d_4+\tfrac12\log W+O(1)\). The term \(3\log W/2\) from the volume therefore cancels in (1). Since \(\gamma_N=O(1)\), taking logs proves (2). For example if \(B_0=(b,2b,2b,2b)\) and \(C_0=(2b,2b,2b,2b)\), then
\[
           2\log I_{B_0}(t)-\log I_{C_0}(t)=T_0+O(1).
\]
Both bulk coefficients cancel. The logarithmic term remains and grows.

For (3) take \(b=\lfloor t^{5/8}/L^6\rfloor\) and \(N=C_0\). The periods all exceed \(2\lceil3b/4\rceil\) for large \(t\). The additional input YM-R398 bounds the difference between \(\log I_{C_0}/|C_0|\) and \(p(t)\) by \(C L/b^4\) with nonnegative sign. By (2) this also bounds the absolute difference between \(P(t)\) and \(p(t)\) up to a change of constant. The floor costs at most a fixed factor and \(L/b^4=O(L^{25}t^{-5/2})\). The same argument shows uniformly on all larger periods \(N_i\ge2\lceil3b/4\rceil\)
\[
                    |\log I_N(t)-W P(t)|
                            \le C W t^{-5/2} L^{25}.                 \tag{9}
\]
Here no constant angular term is resolved on those larger boxes.

## Not done / not checked

GAP: The estimate needs the chart coverage, curvature, two transports and both coefficient comparisons listed above. This note does not justify differentiating the error in (1) or (3). The pressure error in (9) is extensive. On exponentially large lengths it does not control an absolute time-doubling price. There is no physical seed, continuum construction or mass gap.

## Resume here

Audit the three errors of (7), the removal of the conditional mean in (5), and the geometry of (6). The next target is to retain a common logarithmic term also when enlarging individual axes. This would need more information than the entropy upper bound in YM-R398.
