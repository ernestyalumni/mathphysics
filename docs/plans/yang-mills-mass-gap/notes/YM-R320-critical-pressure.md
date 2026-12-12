# YM-R320 | The angular constant and a Wilson density bound at the volume scale

## Result

Use the fundamental \(SU(2)\) Wilson integral with probability Haar on the periodic four-torus with integer periods \(b\le N_i\le 2b,\ b\ge3\). Use the action \(S\), integrals \(I_N,j\), normalized partition \(Z_N=I_N/j^{3W}\) and reduced scalar determinant \(D_N\) of YM-R314. Write \(W=\prod N_i\) and \(u=W/t\). There are absolute constants \(A,C\) such that, for
\[
                            t\ge A b^4 ,
\]
the following paper estimate holds, with the **same** bounded \(\gamma_N\) as in YM-R162 Section 6:
\[
 \boxed{\displaystyle
 Z_N(t)=\frac{W^{3/2}t^{3/2}}{2^{9/2}\sqrt\pi\,D_N^3}
  \left(\log t+\gamma_N+
        O\!\left(t^{-1/4}+\sqrt u+u\log t\right)\right).}           \tag{1}
\]
Here and below \(A\) is sufficiently large. Resolving the bounded term in the bracket requires \(u\log t\to0\). At the endpoint \(t=A b^4\), the error **relative to the leading term** is bounded by \(C/A+o(1)\) as \(b\) increases. The additive error in the bracket can grow like \((\log t)/A\).

For the strip \(B=(b,2b,2b,2b)\) and cube \(C=(2b,2b,2b,2b)\), put \(K_b=2\log Z_B-\log Z_C\). With \(\Phi_b(2b)\) from YM-R162 Section 7,
\[
 K_b=\tfrac32\log t+\log\log t+
       \log(2^{9/2}/\sqrt\pi)-3\log\Phi_b(2b)
                           +O(1/\log t+b^4/t).                     \tag{2}
\]
For the cost \(K(h;n,t)\) at times \(h,2h\), spatial widths \(2n\), there is an absolute \(c_0>0\) such that at large \(t\), for **all** \(h,n\ge\lfloor c_0 t^{1/4}\rfloor\), YM-R165 (1) gives
\[
           \boxed{\displaystyle
            0\le\frac{K(h;n,t)}{(2n)^3}
                        \le C\frac{\log t}{t^{3/4}} .}              \tag{3}
\]
The coupling is unchanged throughout, with no heat smoothing. At \(h=n=LM,\ t\asymp\log M\), this is a vanishing bound on a density. The bound on the total grows with \(M\).

## Labels

**conjectured**. Paper argument using the sector partition, flat determinant and angular calculation of YM-R162, the finite comparison in YM-R165, the chart estimates of YM-R314, the path in YM-R317 and the Gaussian estimate of YM-R319. The proof includes an estimate of the probability of a bad chart under the actual Wilson measure. No derivative, numerical test, or formal verification is used.

## Evidence

### 1. A high-probability bound for the summed face moment

Write \(f_p=|1-U_p|\) for a quaternion chord, \(X_p=t f_p^2\), and \(\rho=b^{7/4}\|f\|_{16}\) in counting norm over all \(6W\) elementary faces. For **any fixed** \(c>0\), with \(A\) sufficiently large depending on \(c\), and any fixed \(L>0\),
\[
                   \Pr_t(\rho>c)\le C_{c,L}t^{-L}.                \tag{4}
\]
In particular \(A\) need not depend on \(L\). The threshold for the large-\(t\) estimates in the proof of (4) may depend on \(c,L\). We will use a fixed small \(c\) for the chart.

For any set \(F\) of distinct faces let \(\mathcal J\) be the union of incident unit four-cubes. The price \(M_d\) at cube \(d\) assigns a quarter of each face price \(f_p^2/2\) to each incident cube as in YM-R314 Section 1. Reduce all the indicated cube coefficients by half. Their sum includes the entire prices of the faces of \(F\). The same four successive slab repetitions at arbitrary periods give
\[
 \mathbb E_t e^{\frac14\sum_{p\in F} X_p}
   \le \mathbb E_t e^{(t/2)\sum_{d\in\mathcal J}M_d}
   \le \big(I_N(t/2)/I_N(t)\big)^{|\mathcal J|/W}
   \le \exp\left(C |F|(1+b^{-1}\log t)\right).                     \tag{5}
\]
Each axis has at least three slabs, and the price reductions are fractions zero and one half. Every final constant pattern has the coefficient of one of the original cubes, each original cube occurring with weight \(1/W\). Also \(|\mathcal J|\le4|F|\). For the last inequality take the first period \(m=N_1\) as time and \(V=W/m\). In temporal gauge on the first \(m-1\) crossings, the \((3m+1)V\) remaining Haar links can all be restricted to distance \(t^{-1/2}\) of identity. This gives
\(\log I_N(t)\ge-CW-\tfrac32(3m+1)V\log t\) by the group ball volume and \(tS\le48W\) there. For \(I_N(t/2)\) keep only the temporal faces on the open crossings. Integrating the \(3V\) spatial-link paths gives the upper bound \(j(t/2)^{3(m-1)V}\), with \(j(t/2)\le C t^{-3/2}\). The gauge change uses successive time-link products and other Haar variables are rotated conditionally on them. This is the rectangular version of YM-R309 Section 3.

First suppose \(\log t>b\). If \(\rho>c\), then \(\max X_p\ge c' t/b^4\), since \(W\le16b^4\). A union bound using (5) is smaller than \(C_{c,L}t^{-L}\) since \(b<\log t\). For \(\log t\le b\), the right side of (5) is at most \(C_1^{|F|}\). Put \(H=C_L\log t\ge1\) with \(C_L\) sufficiently large. The probability some \(X_p>H\) is \(O_L(t^{-L})\), by (5) and \(W\le16t/A\). For \(\lambda=(8H^7)^{-1}\) and \(x\ge0\) we have
\[
         0\le e^{\lambda\min(x,H)^8}-1
                \le\lambda x^8 e^{x/8}\le C\lambda e^{x/4}.
\]
Expand the product of one plus these increments over faces. Applying (5) to each subset gives
\[
       \mathbb E_t e^{\lambda\sum_p\min(X_p,H)^8}
                        \le (1+C C_1\lambda)^{6W}\le e^{C_2 W\lambda}.
\]
On \(\rho>c\), \(\sum_p X_p^8>c^{16}t^8/b^{28}\). Increase \(A\) so that this threshold is at least \(2C_2 W\). Markov's inequality on the truncated sum costs at most
\[
        \exp(-c^{16}\lambda t^8/(2 b^{28}))
                         \le \exp(-c'_{c,L} t/(\log t)^7).
\]
The second inequality uses \(t/b^4\ge A\). Together the two events prove (4). Independence or a conditional face estimate has not been assumed.

### 2. Weighted coverage and the conditional constant

Use the smooth class cutoff of YM-R162 Section 1, \(0\le\chi\le1\), supported within angle \(0.53\pi\), with \(\chi(h)+\chi(-h)=1\). In particular \(\chi\) is \(C^2\), \(\chi(1)=1\), and the cap in constant coordinates contains the support of the corresponding function of \(\exp(N_i a_i)\) within its principal branch. Write \(w=\prod_i\chi(H_i(0))\) on the four based handles. For any function of the face prices, integration with the factor \(16w\) leaves its integral unchanged. This follows by averaging the sixteen center translations of the wrapping links. In particular (4) applies unchanged to the weighted probability.

Use the ordinary chart (5)–(6) of YM-R314, its fixed small constants \(\kappa,e\), the allowed angular domain \(\mathcal A\), and the two transverse domains
\[
 \mathcal B=\{\|\nabla v\|_2\le e\},\qquad
 \mathcal B_-=\mathcal B\cap\{\|v\|_2\le a_*\}
\]
for its injectivity constant \(a_*\). Write \(S_a(v),S_0,Q_a,J(a,v)\) as there. Keep the weight \(w=w_a(v)\), which is independent of the gauge frames since the handles are based and the cutoff is central.

All configurations where \(w>0\) and \(\rho\le c\) are in the image of the **upper** domain with no further sign translations. Indeed use YM-R317 (2)–(3) with the given sign choice. The action along the resulting path is at most \(C\rho^2\) and all straight handle angles are bounded by \(0.53\pi+C\rho\). Repeat YM-R314 Section 5, with this action bound in (14). At a limit in the closed domain one gets \(\|\nabla v\|_2\le C\rho\), \(b\,{\rm dist}(a,\mathcal C)\le C\sqrt\rho\) for the collinear locus \(\mathcal C\), and by averaging the parallel lines \(N_i|a_i|\le0.53\pi+C'\rho<0.55\pi\). At the constant end these bounds hold with \(v=0\) by (2) of YM-R317. Take \(c\) sufficiently small for all the bounds to be strict. Compactness at each fixed lattice and the local inverse give the continuation. The direct inverse argument of YM-R317 Section 5 is unnecessary.

Let \(I_-\) and \(I_+\) be the parameter integrals with the actual absolute Jacobian, Haar factors and \(16w\) on \(\mathcal A\) and the lower and upper transverse domains respectively. By YM-R314 Sections 6–7 the lower map is injective, whereas the upper integral can count images with multiplicity. Thus
\[
                 I_-\le I_N,\qquad (1-C_L t^{-L})I_N\le I_+ .     \tag{6}
\]
The sign factor occurs exactly once in each integral. There is no factor of two loss.

### 3. The transverse average of the sector weight

At fixed \(a\) put \(R_a(v)=\log(J(a,v)/J(a,0))\) and
\[
        G_a=(2\pi/t)^{q/2}/\sqrt{\det Q_a},\qquad q=9(W-1).
\]
Let \(\nu\) be the probability on either transverse domain with density proportional to \(e^{-t(S_a(v)-S_0)+R_a(v)}\). The curvature and Jacobian estimates YM-R314 (9), (13) allow YM-R319 (1) with log correction \(R_a\) or \(R_a+\|v\|_2^2\). The domains, the linear slice and all constants meet its hypotheses, since the action is a sum of smooth plaquette terms with bounded incidence. In particular the normalizer is \(G_a\exp(O(u))\) and
\[
              \mathbb E_\nu\|v\|_2^2\le
                            \log\mathbb E_\nu e^{\|v\|_2^2}\le C u .
                                                                    \tag{7}
\]
The actual Jacobian is translation invariant by the mean-zero shear of YM-R314 Section 3. Hence \(\mathbb E_\nu v=0\) and every scalar coordinate has second moment at most \(C/t\), by summing over translations. These assertions concern the law before weighting by \(w_a\).

On the segment from zero to \(v\), the second derivative of \(w_a(sv)\) in \(s\) is bounded by \(C(\sum_{l\in\mathcal H}|v_l|)^2\) where \(\mathcal H\) is the list of the four based handle paths. Differentiate the ordered products of unit quaternions twice and use bounded first and second derivatives of the smooth cutoff. Its linear term has zero mean. Cauchy's inequality on the \(O(b)\) edges and (7) give
\[
 \begin{aligned}
   \mathbb E_\nu w_a(v)&=w_a(0)+O(b^2/t),\\
   G_a^{-1}\int_{\mathcal U}e^{-t(S_a(v)-S_0)+R_a(v)}w_a(v)\,dv
                       &= w_a(0)+O(u),                              \tag{8}
 \end{aligned}
\]
for \(\mathcal U=\mathcal B_-,\mathcal B\). The errors are additive and uniform even when \(w_a(0)=0\). No logarithm or reciprocal of a cutoff is taken.

### 4. Integrating the determinant error near the collinear locus

Let \(\tilde a\) be an optimal axial projection as in YM-R314 and \(d=|a-\tilde a|\). Put
\[
 \begin{split}
  L(a)&=W^{3/2}D_N^3 J(a,0)/\sqrt{\det Q_a},\\
  L_*(a)&=\prod_i{\rm sinc}^2|a_i|\,\big(D_N(\theta)/D_N\big)^{-2},
                          \qquad \theta_i=2N_i|a_i|.
 \end{split}
\]
In the product notation the determinant ratio occurs once. The ordinary zero index is omitted in both twisted and untwisted products. In the entire angular cap \(|N_i a_i|\le0.55\pi\) we have \(c\le L_*(a)\le C\). On \(\mathcal A\),
\[
                  |\log L(a)-\log L_*(a)|\le C W d^2.               \tag{9}
\]
Indeed the Taylor estimate in the proof of YM-R314 (12) bounds the difference between \(\log L(a)\) and \(\log L(\tilde a)\) by \(C W d^2\), with zero first variation. The collinear value is exactly \(L_*(\tilde a)\) by YM-R162 (6), including arbitrary axial signs. The squared lengths change in total by \(d^2\) by orthogonal projection. For each \(i\), the derivative bound YM-R162 (7) integrated from \(2N_i|\tilde a_i|\) to \(2N_i|a_i|\) at fixed remaining twists costs at most
\(C N_i^2(|a_i|^2-|\tilde a_i|^2)=C N_i^2|a_i-\tilde a_i|^2\),
since the integrand is bounded by \(C|\theta_i|\). Summing bounds the change of the log scalar ratio by \(C b^2 d^2\). The sinc factors cost \(O(d^2)\). This proves (9).

Use \(y_i=W^{1/4}{\rm Im}\,\exp a_i\), \(f(y)=\sum_{i<j}|y_i\times y_j|^2\), so \(S_0=2f(y)\). Let \(R=\max_i |y_i|\). If \(R>0\) choose an axis along one largest vector, say the first. Write \(y_j\), \(j=2,3,4\), with longitudinal and perpendicular parts, and collect the six perpendicular coordinates as \(z\). Then \(S_0\ge2R^2|z|^2\), and taking this axis in the definition of \(d\) gives \(W d^2\le C\sqrt W |z|^2\). Also \(W d^2\le C\sqrt{WS_0}\) by YM-R314 (10). Thus
\[
    e^{-tS_0}(1+tS_0)|L(a)-L_*(a)|
           \le C e^{-tS_0/2} W d^2,
\]
using \(C\sqrt{WS_0}\le tS_0/4+C' u\) and \(u\le16/A\). The integral of this last bound in \(dy\) is at most
\[
 C\sqrt W\int_0^{C_0}R^5
                  \min\{R^8,(tR^2)^{-4}\}\,dR
                         \le C t^{-3}\sqrt u .                     \tag{10}
\]
Here the first vector contributes \(R^2dR\), the longitudinal variables at most \(C R^3\) and the integral of \(|z|^2\) over six coordinates costs the minimum displayed. Split at \(t^{-1/4}\). This estimate gains one logarithm compared with bounding the determinant mismatch uniformly on the angular scale.

For the \(O(u)\) error of (8), \((1+tS_0)e^{-tS_0}L(a)\le C e^{-tS_0/2}\) suffices by (9) and the square-root bound. Its integral in \(dy\) is \(O(t^{-3}\log t)\) by YM-R314 (18). Outside \(\mathcal A\) within the angle caps, \(b d\ge\kappa\) implies \(S_0\ge c'\kappa^4\) by (10) of YM-R314. We may thus extend the integral with \(L_*\) to the full caps at an exponentially small cost. In all of these bounds \(W^3 da/dy\) is uniformly bounded because \(|a_i|\le0.55\pi/b\).

### 5. The angular coefficient and the cost

With \(h_0=(2\pi^2)^{-1}\) put
\[
             P_N=16 h_0^{3W+1} W^{3/2}(2\pi/t)^{q/2}D_N^{-3}.
\]
This is the factor from YM-R162 Section 5. The parameter measure contributes \(W^6 da\) and the gauge and output Haar factors give \(h_0^{3W+1}\). The normalized determinant contributes \(W^{-3/2}D_N^{-3}\), and
\[
             W^3\prod_i{\rm sinc}^2|a_i|\,da
                  =\prod_i(1-|y_i|^2/\sqrt W)^{-1/2}\,dy.
\]
It follows from (8)–(10) for either sign of the domain subscript that
\[
  \frac{I_\pm}{P_N}=\int e^{-2tf(y)}A_N(y)\,dy
                       +O\!\left(t^{-3}(\sqrt u+u\log t)\right),    \tag{11}
\]
where the amplitude is precisely YM-R162 (13), namely \((D_N(\theta)/D_N)^{-2} w_a(0)\prod_i(1-|y_i|^2/\sqrt W)^{-1/2}\) on the angular cap and zero off it. It equals one at zero and is uniformly bounded and Lipschitz as in that note. The same absolute error estimate holds for parameter integrals with an additional factor \(tS_0-3\) on both sides by the bounds with \(1+tS_0\) in Section 4. That is a chart statement only.

Apply YM-R162 Section 6 with \(x=(2t)^{-1/2}\). The leading integral is \(\pi^6 x^6(\log t+\gamma_N+O(t^{-1/4}))\). By (6) with, for example, \(L=3\), (11) holds also for \(I_N\), at the error scale of (1). The factor \(j(t)^{3W}\) differs from \([h_0(2\pi/t)^{3/2}]^{3W}\) by \(\exp(O(u))\). Combining the factors gives (1), since
\[
 16 h_0(t/(2\pi))^{9/2}\pi^6(2t)^{-3}
                         =t^{3/2}/(2^{9/2}\sqrt\pi).
\]
The absolute value of \(\gamma_N\) plus the absolute bracket error is at most \((\log t)/2\) by taking \(A\) large and then \(t\) large. Taking logs of (1), the ratio \(D_C/D_B^2=4/(b^2\Phi_b(2b))\) cancels the size powers as in YM-R162 Section 7. The product \(\Phi_b(2b)\) is bounded below by a positive constant. This proves (2). Finally take \(b=\lfloor c_0 t^{1/4}\rfloor\) with \(A c_0^4\le1\), and use \(K(h;n,t)\le(2n/b-1)^3 K_b\) for all \(h,n\ge b\) by YM-R165 (1). The bulk normalization cancels exactly. This gives (3).

## Not done / not checked

GAP: The bounded angular term in (1) is resolved only if \(u\log t\) vanishes. Neither the pressure estimate nor (11) with a constant-coordinate factor proves the action insertion. At physical scaling the bound (3) is still extensive after multiplication by the spatial volume. It does not imply an absolute vacuum plateau, continuum construction, uniqueness or mass gap.

## Resume here

For independent checks, reconstruct (5) for nonadjacent as well as overlapping faces, then track the sector weights in (6) and the angular gain in (10). For an insertion first control the lost volume to higher accuracy on a smaller injective chart, then integrate by parts on the slice before taking absolute errors.
