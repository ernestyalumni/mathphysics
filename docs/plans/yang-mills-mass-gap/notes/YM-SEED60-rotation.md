# YM-SEED60. Heat rotations remove the coupling loss for straight Wilson strips

## Result

Use the ordinary pure SU(2) Wilson law with coupling \(\beta>0\), probability Haar and face price \(1-\operatorname{Re}U_p\) in unit quaternions. Allow any positive integer periods with positively based cells as in R330. Choose a long axis of period n. A deterministic straight rectangle of width one and length \(1\le m\le n\), including the full closing period, satisfies
\[
 \boxed{\displaystyle
 \Pr\{|U_{\partial\mathcal R}-1|>u\}
     \le C e^{-c\beta u^2/m},\qquad
 \|\operatorname{dist}(1,U_{\partial\mathcal R})\|_p
                        \le C'\sqrt{pm/\beta}\quad(p\ge1).}        \tag{1}
\]
The distance in the moment is geodesic. This removes the \(\log(2+\beta)\) in R330 (2) and extends the sharp strip part of SEED59 to all lengths through the period. The proof uses the Gaussian factorization of R330 with an independent site heat walk on the **sources**. It retains the original closing projection.

More generally use the transverse fields \(Y_0,\ldots,Y_n\) of R330 §1 in a common temporal frame, including \(Y_n=Q\cdot Y_0\). For deterministic real ambient sources \(s_j\) on the first m crossings, let J be the union of transverse sites incident to the shifted edges. A site is counted once even when both ends coincide or it is used at many times. Write \(H_\theta\) for the supremum of the one-site heat density at time \(\theta>0\) on the unit three-sphere with generator \(\Delta/2\). Then
\[
 \boxed{\displaystyle
 E\exp\!\left(\sum_{j=0}^{m-1}s_j\cdot(Y_j-Y_{j+1})\right)
 \le H_\theta^{|J|(m-1)/n}
       \exp\!\left(\frac{e^{8\theta(m-1)/n}}{2\beta}
                              \sum_{j=0}^{m-1}|s_j|^2\right).}      \tag{2}
\]
All quantities on the left use the unmodified law. No invariance of an individual ambient source is assumed.

## Labels

**Conjectured** pending independent review. **Source-claims** for R330 §§1–3, R330r and the heat convention of SEED4 §4. The PI and an author-side reader checked the heat exponents and closing slot. Paper only.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
for f in R330-straight-shift R330r-straight-shift-review SEED4-first-mask SEED59-endpoint
do
    git show a66aac9a8:"$N/YM-$f.md" | grep -n '^###'
done
~~~

### 1. The fixed-source integral

Let \(\mathcal X\) be the product of transverse link groups on one layer. A transverse site field g acts on each quaternion coordinate by \(X_{xy}\mapsto g_x X_{xy}g_y^{-1}\). Denote this orthogonal action on the ambient real vector space by \(A_g\). Write \(R_g f(X)=f(A_{g^{-1}}X)\) on \(\mathscr H=L^2(\mathcal X,dX)\). These unitary operators form a representation and P denotes their full probability Haar average.

In the raw ring with transverse links \(X_j\) and longitudinal links \(G_j\), put \(P_0=1,\ P_{j+1}=P_jG_j,\ Q=P_n,\ Y_j=A_{P_j}X_j\), including \(X_n=X_0\). After this triangular change of Haar variables the electric action is \(\frac12\sum_j|Y_j-Y_{j+1}|^2\) and the layer action is \(\sum_j M(Y_j)\) with M the transverse Wilson action. Q is integrated at the closing step. Its posterior need not be Haar.

For an ambient vector h use
\[
 K_h(X,Y)=
  \exp[-\beta(M(X)+M(Y))/2-\beta|X-Y-h|^2/2],\qquad K=K_0 .
\]
By R330 §2, with the complete ambient shift as in R330 (12),
\[
        K_h=K^{1/2} C_h K^{1/2},\quad \|C_h\|\le1,\qquad
        K_{A_g h}=R_g K_h R_g^{-1}.                               \tag{3}
\]
Indeed the Fourier transform with the magnetic half weight is Hilbert–Schmidt into the ambient centered Gaussian of covariance \(\beta I\). Its adjoint times a unitary Fourier phase times itself gives \(K_h\). Polar decomposition gives the sandwich on the whole space. The unshifted K is positive trace class and commutes with every \(R_g\).

For deterministic \(h_0,\ldots,h_{m-1}\), let
\[
 Z(h)=\operatorname{Tr}(K_{h_0}\cdots K_{h_{m-1}}K^{n-m}P),
                      \qquad Z=\operatorname{Tr}(K^n P).
\]
The cyclic kernel integral, also for \(n=1\) by the Fourier factorization in R330 (7), gives
\[
 \frac{Z(h)}Z=
 E\exp\left(\beta\sum_{j<m} h_j\cdot(Y_j-Y_{j+1})
                    -\frac\beta2\sum_{j<m}|h_j|^2\right).          \tag{4}
\]
It includes the shift against \(Q\cdot Y_0\) when \(m=n\).

### 2. Random rotations with the prescribed mean

Independently of the entire Wilson sample take \(g_0=1\), \(g_j=g_{j-1}a_j\) for \(1\le j<m\). The increments are independent, and their site coordinates are independent. At each site in J use the heat law at time \(\theta/n\) starting at identity. At every other site use probability Haar. Put \(u_j=j\theta/n\). On any shifted edge the mean of \(A_{g_j}\) acts as follows.
* For distinct endpoints it is \(e^{-3u_j} I_4\), since the two fundamental means are \(e^{-3u_j/2}I\) and the endpoints are independent.
* For a loop edge it fixes the real part and multiplies the imaginary part by \(e^{-4u_j}\). This is the conjugation representation, the sum of degrees zero and two in the convention of SEED4 §4.

Take deterministic \(h_j^0\) by applying the inverse of that mean on each active edge to \(s_j/\beta\), zero elsewhere. Set \(h_j=A_{g_j} h_j^0\). Then
\[
      E_g h_j=s_j/\beta,\qquad |h_j|^2=|h_j^0|^2
                 \le e^{8\theta(m-1)/n}|s_j|^2/\beta^2 .          \tag{5}
\]
Jensen in the rotations in (4), with the original field fixed, bounds the left side of (2) by \(E_g Z(h)/Z\) times the exponential factor in (2). In particular the rotations need no independence across times for this Jensen step.

### 3. The exact power at the closing slot

Set \(B=E R_{a_1}\) using the increment law even if \(m=1\). It is a positive contraction by symmetry and heat convolution at half time, commutes with K and satisfies \(BP=PB=P\). In the trace for \(Z(h)\), use (3). Between successive shifted kernels the rotations telescope to
\[
                  R_{g_{j-1}}^{-1}R_{g_j}=R_{a_j}.
\]
The last inverse rotation disappears against \(K^{n-m}P\) by commutation and invariance of P. Thus the independent increment averages give
\[
 E_g Z(h)
  =\operatorname{Tr}\left(
     K_{h_0^0}B K_{h_1^0}B\cdots B K_{h_{m-1}^0} K^{n-m}P\right).
\]
This means one shifted kernel and no B for \(m=1\). All interchanges are justified by the trace-class sandwiches and bounded rotations, or directly by the bounded finite-volume kernels.

Insert the sandwiches and move the first square root cyclically to the end. This leaves m contractions, \(m-1\) copies of \(KB\) and a closing factor \(K^{n-m+1}P\). Apply Schatten Hölder with exponent n on each \(KB\), infinity on contractions and \(n/(n-m+1)\) on the closing factor. Since \(B,K\) commute and are positive, and P commutes with K,
\[
 \frac{E_g Z(h)}Z
 \le \frac{\operatorname{Tr}(K^n B^n)^{(m-1)/n}
                          Z^{(n-m+1)/n}}{Z}
       =\left(\frac{\operatorname{Tr}(K^n B^n)}{Z}\right)^{(m-1)/n}.
                                                                    \tag{6}
\]
Here the exponent on the trace is an ordinary scalar power. This retains one full projected slot even for \(m=n\). For \(n=m=1\) only the trace norm of \(KP\) enters.

The operator \(B^n\) averages with site heat at time **\(\theta\)** on J and probability Haar on all other sites. For each fixed g, \(\operatorname{Tr}(K^n R_g)\) is nonnegative. It is the unshifted cyclic integral with that closing rotation, by positivity of the scalar kernels. For \(n=1\) the diagonal integral follows by the same Hilbert–Schmidt factorization as (4). Consequently
\[
          \operatorname{Tr}(K^n B^n)
                     \le H_\theta^{|J|}\operatorname{Tr}(K^n P).
\]
The density is bounded for every fixed positive time, for instance by
\(\sum_{l\ge0}(l+1)^2 e^{-l(l+2)\theta/2}\). Equations (4)–(6) prove (2). The comparison uses pointwise positivity of the unshifted cyclic integral. It needs no operator ordering between heat and the projection onto invariants.

### 4. Rectangles and signed sums of intervals

Fix \(\theta=1/8\). At a single transverse edge e put
\[
              \Delta_j=Y_{j,e}-Y_{j+1,e}.
\]
For real deterministic weights \(w_j\) write \(Z_w=\sum_{j<m} w_j\Delta_j\), \(v_w=\sum_{j<m}w_j^2\). Apply (2) to \(s_{j,e}=w_j s\) with \(s\in\mathbb R^4\). Only the endpoints of e are marked, and this gives
\[
      E e^{s\cdot Z_w}\le H_{1/8}^2
                              \exp(e^{1} v_w |s|^2/(2\beta)).
\]
For \(v_w>0\) optimize on each of eight signed coordinate directions at threshold \(u/2\). Thus
\[
       \Pr\{|Z_w|>u\}\le8 H_{1/8}^2
                        \exp[-\beta u^2/(8e^{1} v_w)] .            \tag{7}
\]
For \(v_w=0\) the vector vanishes identically. With unit weights through m, \(Z_w=Y_{0,e}-Y_{m,e}\). Its length is the rectangle chord by R330 (4) even for \(m=n\). Integration of the tail gives the moment bound by the usual Gaussian integral, using \(\operatorname{dist}(1,U)\le(\pi/2)|U-1|\). This proves (1).

Take **any** finite deterministic collection of intervals \([a_l,b_l)\subset[0,n)\) of integer crossings, allowing \(b_l=n\), and real coefficients \(c_l\). Then
\[
 \sum_l c_l(Y_{a_l,e}-Y_{b_l,e})=Z_w,\qquad
        v_w=\sum_{j=0}^{n-1}
                  \left(\sum_{l:\,a_l\le j<b_l} c_l\right)^2 .
\]
Use (7) with \(m=n\). The prefactor is independent of the number and lengths of intervals. Overlaps cancel according to the actual signed coefficient at each crossing. For example the difference of two sliding length-k intervals offset by one has price 2 for \(k\ge1\) when both fit. In (2) the same calculation applies to vector coefficients and several edges, charging the union of marked sites. The increments in each sum use the **same temporal frame**, with no operation that resets the gauge at the beginning of each interval. Coefficients chosen after observing the field are outside this assertion.

One further simultaneous consequence keeps the count of sites even for a family of linear measurements. Write \(D=(Y_j-Y_{j+1})_{j<m}\) as a single real vector and let A be any deterministic real matrix on it, supported on edges with endpoints in J. For \(\lambda\ge0\) and \(2e^{1}\lambda\|A\|^2<\beta\), integrating (2) at the independent Gaussian source \(s=\sqrt{2\lambda}A^*g\), \(g\sim N(0,I)\), gives
\[
 E e^{\lambda |A D|^2}
       \le H_{1/8}^{|J|(m-1)/n}
                   \det(I-2e^{1}\lambda A A^*/\beta)^{-1/2}.       \tag{8}
\]
The Gaussian expectation on the left before averaging D is exactly the displayed exponential. In the upper bound use the ordinary Gaussian quadratic integral. This retains correlations of the coefficient rows through their Gram, without separate restoration for each row.

## Not done / not checked

**GAP:** At large \(|J|\) the heat-density factor in (2) can still be extensive in the logarithm. The result is for deterministic ambient sources on the original ring. It gives no independent increments, uniform posterior inequality or full physical sign. For \(m\gg\beta\) the single chord bound can also be weaker than the diameter bound.

## Resume here

Apply (1) in the pressure estimate of SEED59. This supplies a direct all-moment bound for the fourth-power penalty at the quarter-power radius, independent of the length induction. Test the benefit for the actual common residual before doing any exterior projection.
