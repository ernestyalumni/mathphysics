# YM-R208 | What a long-field variance bound can give on one crossing

## Result

For the periodic fundamental \(SU(2)\) Wilson law take a common Poincaré coefficient \(C\) on the whole four-dimensional field along an unbounded sequence of even time periods, at fixed coupling \(t>0\) and fixed spatial torus. Under the additional one-step conditional variance estimate (2), the ordinary gradient form on the stationary crossing of YM-R206, restricted to simultaneous gauge invariants, has Poincaré coefficient at most
\[
                    \max\{\sqrt{8 C d/t},\,2d/t\}.                   \tag{1}
\]
Thus \(C\le D M^2/t\) and bounded \(d\) would give the order \(M/t\) on this crossing. We give a separate sufficient test for the full heat trace. For that purpose it is enough to have (2) averaged over heat rows at one time. Sections 2–4 include the multiplicity cost and a massive scalar calibration.

There are two distinct obstructions. Independent spatial copies of a scalar chain show that even (1) at the desired scale allows far too many modes. More strongly, Sections 5–7 construct a four-dimensional site-gauge-invariant law on the same \(SU(2)\) links with all the usual temporal plaquettes. It changes the spatial action. At one logarithmic tuning the whole-field coefficient is \(o(M^2/t)\), the true thermal cost tends to zero, and the crossing gap is \(o(t/M)\). Thus deriving (2), a crossing gap of order \(t/M\) or a small crossing heat trace needs information beyond the whole-field bound, positivity, site symmetry and temporal locality. The example actually has small thermal cost. It only obstructs this proposed route to that conclusion.

## Labels

**conjectured**. Paper arguments with independent readings recorded in YM-R206r. We use the stationary and periodic transfer identities of YM-R193 and YM-R206. The extra one-step and directional estimates remain hypotheses for the physical Wilson field. No measurement, formal replay or physical mass-gap claim.

## Evidence

### 1. The conditional step required for a crossing gap

Use the stationary pair \((X,Y)\) of YM-R206 (2), with spatial probability Haar as reference. Its density has the form
\[
           \xi(x,y)={\rm const}\cdot B(x)e^{t x\cdot y} B(y),
                            \qquad B=a\psi_0,
\]
with \(a\) the half spatial weight and \(\psi_0\) the positive normalized ground function. The temporal links have been rotated away on this crossing. Denote the common marginal by \(\pi\) and the transition operator by \(P\). It is reversible and positive semidefinite by the ground transform of the unprojected transfer. On spatial site-gauge invariants it is also the ground transform of the projected transfer. Take the spatial periods even and at least four. All free link metrics are the unit round metrics.

For a centered smooth \(F(X,Y)\) invariant under the **same** site rotations on both slices, put
\[
 V(F)=\mathbb E\,{\rm Var}(F\mid X),\qquad
 \mathcal E(F)=\mathbb E_\xi(|\nabla_XF|^2+|\nabla_Y F|^2).
\]
Assume the one-step estimate
\[
                           V(F)\le (d/t)\mathcal E(F).               \tag{2}
\]
A coefficient \(d/t\) for every conditional \(Y\mid X=x\) suffices, even using just the \(Y\) energy. The averaged inequality (2) permits both derivatives. For \(F=f(Y)\) the left side is \(\langle f,(I-P^2) f\rangle_\pi\), which dominates \(\langle f,(I-P)f\rangle_\pi\).

We prove (1) without differentiating a conditional mean. Split \(F\) into its symmetric and antisymmetric parts under exchange of \(X,Y\). These are orthogonal for norm and energy. Put \(g(x)=\mathbb E[F\mid X=x]\), an invariant centered slice function. For a symmetric test its conditional expectation at the other end is also \(g\). Regressing against \(h(X)+h(Y)\) gives
\[
 \|F\|_2^2\ge 2\langle g,(I+P)^{-1}g\rangle_\pi,\qquad
 V(F)\ge\left\langle g,\frac{I-P}{I+P}g\right\rangle_\pi .
\]
Indeed expand the square of the residual and take \(h=(I+P)^{-1}g\), then subtract \(\|g\|_2^2\) for the second bound.

Use only the **symmetric** part through (3). Lift it to \(J\) consecutive actual crossings. At crossing \(i\) take
\(F_i=F(X_i,h_i\cdot X_{i+1})\) where \(h_i\) is the temporal link field and the action is that of YM-R206. Pass first to the stationary law on this fixed block by taking the time period to infinity, using YM-R193 (7). This also passes the squared gradient integral of every fixed smooth block test. The fixed-block passage through the given sequence of periods precedes the limit in \(J\). Conditional on the slices the temporal layers are independent. The conditional mean of \(F_i\) at either adjacent slice is \(g\) at that slice. For the new slice, change variables on this step to \(Y=h_i\cdot X_{i+1}\), making \(h_i\) independent of the pair, and use invariance of \(g\). Thus for \(k\ge1\),
\[
             \mathbb E F_i F_{i+k}=\langle g,P^{k-1}g\rangle_\pi.
\]
Here all slice tests are invariant, so either version of the transition gives the same pairings. On centered slice functions the compact strictly positive kernel has spectral radius less than one at this fixed size. The geometric sum and the long-field hypothesis imply
\[
 \begin{split}
 T(F)&=\lim_{J\to\infty}J^{-1}{\rm Var}\!\left(\sum_{i=0}^{J-1}F_i\right)
       =\|F\|_2^2+2\langle g,(I-P)^{-1}g\rangle_\pi
       \le 8 C\,\mathcal E(F),\\
 T(F)V(F)-\|F\|_2^4
       &=V(F)\left\langle g,\frac{I+P}{I-P}g\right\rangle_\pi
                                  -\|g\|_2^4\ \ge\ 0 .
 \end{split}                                                        \tag{3}
\]
For the gradient bound, at fixed temporal links the old spatial derivatives are disjoint and the new spatial derivatives are disjoint. The two lists overlap, so their sum costs at most \(2J\mathcal E(F)\). Each temporal site derivative acts on six incident new links of its crossing and each link is counted twice. By Cauchy–Schwarz its contribution after summing over sites costs at most 12 times the new energy. Simultaneous invariance makes this same derivative the negative of the corresponding rotation derivative of the old field. Thus the temporal cost on each crossing is at most six times the sum of the two energies. This proves the factor eight. The second identity uses \(\|F\|^2=V(F)+\|g\|^2\), and its inequality follows from the regression bound and Cauchy–Schwarz with reciprocal positive operators on centered invariant functions.

For antisymmetric \(F\) the second conditional mean is \(-g\). Its inner product with \(g(X)-g(Y)\) is \(2\|g\|_2^2\), while the squared norm of this difference is \(2\langle g,(I-P)g\rangle_\pi\le2\|g\|_2^2\). Hence \(\|F\|_2^2\ge2\|g\|_2^2\), or \(\|F\|_2^2\le2V(F)\). This and (2)–(3) prove (1). If \(C\le D M^2/t\), the crossing coefficient is at most \(D_1 M/t\) with \(D_1=\sqrt{8Dd}+2d\) for \(M\ge1\).

For the slice alone the same long sum of \(f(X_i)\) gives \(\langle f,(I+P)(I-P)^{-1} f\rangle_\pi\le C\int|\nabla f|^2d\pi\). Cauchy–Schwarz with (2) for \(f(Y)\) gives slice coefficient \(\sqrt{C d/t}\). A bound on \(I-P\) in place of \(I-P^2\) suffices here, since the positive square root of the product is then \((I+P)^{1/2}\ge I\). Neither argument assumes a uniform transfer gap.

### 2. A directional test including multiplicity

Let \(\mathcal L\) be the crossing gradient operator on simultaneous invariants, with real orthonormal eigenfunctions \(f_i\) of positive eigenvalues \(\lambda_i\), repeated with multiplicity. Include the constant only in \(P_s={\rm Tr}_{\rm inv}\,e^{-s\mathcal L}\). For \(s>0\), put
\[
 w_i=e^{-s\lambda_i},\qquad
 T_s=\sum_i w_i=P_s-1,\qquad
 B_s=\sum_i\lambda_i w_i .
\]
At a point \(x\) of the crossing space, now denoting the **pair**, let \(W(x)\) have columns \(\sqrt{w_i/\lambda_i}\,df_i(x)\) in the cotangent space. Set
\[
 A(x)=W(x)W(x)^*,\qquad a(x)={\rm tr}\,A(x),\qquad
             U(x)=(W(x)^*W(x))^{1/2}.
\]
The matrix \(A\) has size \(18V\) for spatial site count \(V\). The entries of \(U\) are scalar invariant functions of the pair, independent of any tangent frame. The integrated Gram matrix is \(\int U^*U\,d\xi={\rm diag}(w_i)\). In particular \(\int a\,d\xi=T_s\). Let \(H(R)=-{\rm tr}(R\log R)\) for a positive trace-one matrix with \(0\log0=0\). Define
\[
  E_s=\int |\nabla U|_{\rm HS}^2\,d\xi,\qquad
  J_s=\int a(x) H\big(A(x)/a(x)\big)\,d\xi(x) ,
\]
taking the integrand zero if \(a=0\). The Hilbert–Schmidt norm in \(E_s\) sums the ordinary gradient energies of the entries, with the eigenfunction labels fixed. The entropy \(J_s\) measures the number of gradient directions used **at a point**. The direct rank estimate only gives \(J_s\le T_s\log(18V)\).

For use in the trace criterion define
\[
  V_s=\sum_i w_i V(f_i)
     =\frac12\mathbb E\left\|
         p_{s/2}((X,Y),\cdot)-p_{s/2}((X,Y'),\cdot)
                         \right\|_{L^2(\xi)}^2 ,
\]
where \(Y,Y'\) are conditionally independent given \(X\) under the same transition, and \(p_u\) is the scalar invariant heat kernel against \(\xi\). The identity is the row expansion in the invariant eigenbasis, including the constant which cancels. Choose the basis with definite exchange parity, since the operator commutes with exchange. For the symmetric indices (3) gives \(1\le\sqrt{8C\lambda_i V(f_i)}\), while antisymmetric indices give \(1\le2V(f_i)\). Multiply by \(w_i\), sum and apply Cauchy–Schwarz. Thus
\[
                    T_s\le \sqrt{8 C B_s V_s}+2 V_s .
\]
Consequently with \(C\le D M^2/t\), it is enough to assume \(V_s\le d B_s/t\) at the one time of interest to obtain \(T_s\le D_1 M B_s/t\). This replaces (2) for the trace argument. It gives no general gap assertion for unweighted tests.

We claim
\[
               \log\frac{T_s}{1+T_s}
                   \ \le\ \frac{sE_s+J_s-s B_s}{T_s} .               \tag{4}
\]
Section 3 proves this inequality. For \(m=LM,\ V=(2m)^3\), use \(s=m/(2t)\). One sufficient extra input, at this time only, is
\[
          E_s\le(1-\delta) B_s,\qquad
          J_s\le\big(b_0+b_1\log(1+L)\big) T_s                     \tag{5}
\]
with \(0<\delta<1\) and fixed nonnegative \(b_0,b_1\). The two bounds can also be combined as a single upper bound on \(sE_s+J_s\). With either the gap from Section 1 or the averaged hypothesis on \(V_s\), we have \(s B_s\ge L T_s/(2D_1)\). Put \(z=\delta L/(2D_1)-b_0-b_1\log(1+L)\). For \(z>0\),
\[
       P_s\le(1-e^{-z})^{-1},\qquad
       S_m\le (1-e^{-m})^{-12V}(1-e^{-z})^{-1}.                     \tag{6}
\]
The second assertion uses YM-R206 (1). For example \(z\ge\log100\) at one fixed \(L\) gives \(S_m\le41/40\) for sufficiently large applicable meshes if the inputs hold there. Then \(K_m\le2\log S_m<\log(53/50)\).

The ratios in (5) can be written using only scalar crossing heat kernels and tangent matrices. If \(p_u(x,y)\) is the scalar invariant kernel against \(\xi\), put
\[
 C_s(x,y)=d_xd_y\int_s^\infty[p_u(x,y)-1]\,du
                      =W(x)W(y)^* .
\]
Then \(A(x)=C_s(x,x)\), and \(B_s\) is the integrated trace of \(d_xd_y p_s(x,y)\) on the diagonal. Both mixed derivatives are taken before identifying the arguments. Write \(A^{-1/2}\) for the inverse square root on the range, zero on its orthogonal complement. Since \(U=W^* A^{-1/2}W\),
\[
 \begin{split}
 D_s(x,y)&={\rm tr}\big[A(x)^{-1/2} C_s(x,y)
                        A(y)^{-1/2} C_s(y,x)\big]
                 =\langle U(x),U(y)\rangle_{\rm HS},\\
 E_s&=\lim_{v\downarrow0}\frac1{2v}
     \iint p_v(x,y)\big(a(x)+a(y)-2D_s(x,y)\big)\,d\xi(x)d\xi(y).
 \end{split}                                                        \tag{7}
\]
The last formula is the scalar heat form identity entry by entry. This avoids estimating a matrix curvature at every configuration and avoids differentiating an arbitrarily chosen gauge frame. Bounds on the normalized derivatives and their entropy still require new estimates.

### 3. Proof of the directional inequality

We give a vector-valued heat estimate on the scalar invariant space. Let \(u_i\) be any finite orthonormal family of invariant functions taking values in \(\mathbb R^N\), in the scalar form domain entry by entry. Give them probabilities \(p_i>0\). At each point put \(R(x)=\sum_i p_i u_i(x)u_i(x)^*\) and \(r={\rm tr}\,R\). We have
\[
  -\sum_i p_i\log p_i\ \le\
        \log P_s+s\sum_i p_i\int|\nabla u_i|^2d\xi
                      +\int r H(R/r)\,d\xi .                        \tag{8}
\]

First take a positive matrix multiplier \(F(x)\) with invariant entries, trace one and bounded \(\log F\). For an integer \(q\ge2\) put
\[
               Z_q= F^{1/(2q)} e^{-s\mathcal L/q} F^{1/(2q)}
\]
where the heat flow acts on each component. In \({\rm Tr}\,Z_q^q\) the scalar kernel product around a closed sequence of \(q\) points is multiplied by \({\rm tr}\prod_{j=1}^q F(x_j)^{1/q}\). Its absolute value is at most one by the matrix trace Hölder inequality with all exponents \(q\). For example, the product of the first \(k\) singular values of a matrix product is bounded by the product of the corresponding \(k\)-fold products for its factors by exterior powers. Applying the convex exponential to this prefix comparison of the decreasing log singular values and then scalar Hölder gives the trace inequality. The scalar kernel is nonnegative, being the ordinary heat kernel averaged over the gauge action. Thus \({\rm Tr}\,Z_q^q\le P_s\). On the other hand positivity, orthonormality and Jensen give
\[
      \sum_i \langle u_i,Z_q u_i\rangle^q\le {\rm Tr}\,Z_q^q .
\]
Expand \(F^{1/(2q)}=I+(\log F)/(2q)+O(q^{-2})\) in multiplier norm. The scalar heat form limit for \(u_i\) and strong continuity on the remaining terms give
\[
 \sum_i \exp\!\left[-s\int|\nabla u_i|^2d\xi+
                            \int\langle u_i,(\log F)u_i\rangle d\xi\right]
                      \le P_s .
\]
Apply Jensen for the logarithm with weights \(p_i\) after dividing the summands by \(p_i\). The resulting extra term on the right of (8) is \(-\int{\rm tr}(R\log F)d\xi\). Take \(F=(R+\varepsilon I)/(r+N\varepsilon)\) for bounded functions. As \(\varepsilon\downarrow0\) the cost converges to \(\int r H(R/r)d\xi\). For unbounded functions one can use \(F=(R/r+\varepsilon I)/(1+N\varepsilon)\) wherever \(r>0\) and \(I/N\) elsewhere. Its log is bounded and the cost density lies between zero and \(r(\log N+\log(1+N\varepsilon))\). This proves (8).

Here are details for the possibly infinite column space in (4). Smooth positive densities on the fixed compact products have smooth heat kernels for positive times, and projection by gauge averaging preserves the scalar kernel identities. The positive-time differentiated spectral series for \(W\) and its first derivatives have finite squared sums. Equivalently one may use the smooth heat kernel at a smaller positive time and the spectral expansion of its rows. The map \(W\mapsto |W|=(W^*W)^{1/2}\) is \(\sqrt2\)-Lipschitz in Hilbert–Schmidt norm. For self-adjoint matrices the absolute-value map is 1-Lipschitz in that norm, by expanding in the two eigenbases and using \(||x|-|y||\le |x-y|\). Apply this to the self-adjoint block matrix with off-diagonal blocks \(W,W^*\), and pass to Hilbert–Schmidt limits. In local orthonormal frames the composition is in the first Sobolev space by the difference quotient estimate. Thus \(E_s\) is finite. All statements about \(|W|\) are independent of the frames.

For the first \(j\) columns use \(u_i=U e_i/\sqrt{w_i}\), \(p_i=w_i/T_{s,j}\), \(T_{s,j}=\sum_{i\le j}w_i\). The \(e_i\) here are standard vectors in the label space. These columns are orthonormal as functions. To apply (8), first project their values to finitely many label coordinates and orthonormalize by the inverse square root of the integrated Gram matrix. At fixed \(j\) that matrix tends to the identity, so the resulting functions converge in the first Sobolev norm. The entropy term passes to the limit because the local matrices have rank at most \(j\), their nonzero spectra are those of the finite weighted column Gram matrices, and their traces converge in \(L^1\). Equivalently take an almost everywhere convergent subsequence and use uniform integrability from \(L^2\) convergence of the columns.

Now let \(j\to\infty\). The unnormalized local density matrices \(U\Pi_jU\), with \(\Pi_j\) the first \(j\) coordinate projection, increase to \(U^2\), with traces bounded by \(a\) and ranks bounded by \(18V\). Their entropy costs are dominated by \(a\log(18V)\). The nonzero eigenvalues of \(U^2\) and \(A\) agree. Hence multiplying (8) by \(T_{s,j}\) and passing to the limit gives
\[
                  T_s\log T_s+s B_s
                        \le T_s\log P_s+s E_s+J_s .
\]
This is (4). The argument also applies to the finite-dimensional Gaussian product in the next section, where the ordinary heat kernels are positive and the relevant squared sums are finite by the Hermite expansion.

### 4. Scalar calibration and an obstruction to counting by a gap

Consider the Gaussian control of YM-R204, precision \(t(\Delta+c^2/M^2)\), fixed \(c>0\). The full periodic coefficient is at most \(M^2/(t c^2)\). At frequency \(k\), conditioned on the first slice the next coordinate has variance \(e^{-\omega_k}/t\), so (2) holds with \(d=1\) by the conditional Gaussian Poincaré inequality. The two ordinary crossing prices at this frequency are
\[
        \gamma_{k,-}=t(e^{\omega_k}-1),\qquad
        \gamma_{k,+}=t(e^{\omega_k}+1).
\]
They are the covariance inverse eigenvalues as in YM-R206 Section 6. Use a single index \(r\) for a frequency and sign. In the real diagonal basis use the normalized product Hermites \(f_\alpha\), with \(\lambda_\alpha=\sum_r\alpha_r\gamma_r\). Put \(z_r=e^{-s\gamma_r}\) and \(z^\alpha=\prod_r z_r^{\alpha_r}\). At \(s=m/(2t)\), the estimates \(m\omega_k\asymp_c cL+|k|\) of YM-R204 show that \(\sum_r z_r\le C_c e^{-b_c L}\) and \(P_s=\prod_r(1-z_r)^{-1}=1+O_c(e^{-b_c L})\), reducing \(b_c>0\) if necessary.

The variation test in (5) holds for large fixed \(L\). In the Euclidean frame \(\partial_r f_\alpha=\sqrt{\alpha_r\gamma_r}\, f_{\alpha-e_r}\), with zero derivative when \(\alpha_r=0\). Consequently
\[
 \int\left|\nabla\left(\frac{df_\alpha}{\sqrt{\lambda_\alpha}}\right)\right|^2d\xi
     =\sum_r \frac{\alpha_r\gamma_r}{\lambda_\alpha}
                                  (\lambda_\alpha-\gamma_r)
\]
where terms with \(\alpha_r=0\) are omitted. This is zero at total degree one and at most \(\lambda_\alpha\) otherwise. The Hilbert–Schmidt Lipschitz estimate of Section 3 gives
\[
 E_s\le 2\sum_{|\alpha|\ge2}\lambda_\alpha z^\alpha
    =2\sum_r\gamma_r z_r\left(\frac{P_s}{1-z_r}-1\right)
    \le O_c(e^{-b_c L})\, B_s .
\]
The degree-one sum is included in \(B_s\).

For the entropy, taking diagonal entries in any orthonormal frame increases the entropy of a positive trace-one matrix by scalar concavity applied in its eigenbasis. Apply this in the same Euclidean frame and then average under the probability \(a\,d\xi/T_s\). Jensen gives \(J_s/T_s\le H(p)\), where
\[
 p_r=T_s^{-1}\int A_{rr}d\xi
    =T_s^{-1}\sum_{\alpha\ne0}
               \frac{\alpha_r\gamma_r}{\lambda_\alpha} z^\alpha
    \le P_s z_r/T_s .
\]
Indeed only \(\alpha_r\ge1\) contribute and their total weight is \(P_s z_r\). Since \(T_s\ge e^{-s\min_r\gamma_r}\),
\[
        \sum_r\sqrt{p_r}
             \le\sqrt{P_s}\sum_r e^{-s(\gamma_r-\min_j\gamma_j)/2}
             \le C_c(1+L)^3 .
\]
For the last bound use \(s\gamma_{k,\pm}\ge d_c |k|\) and \(s\min_r\gamma_r\le C_c L\). Frequencies inside a ball of radius \(C'_c L\) contribute at most their count and outside a sufficiently large such ball the majorant is summable. The entropy bound \(H(p)\le2\log\sum_r\sqrt{p_r}\) follows by Jensen under \(p\). This proves the desired order in (5). No mode count assumption was needed for the derivative inequalities in Sections 2–3. Here the explicit scalar spectrum checks their calibration.

If the spatial differences are removed in this example while keeping the same mass term, the stationary process is a product of \(V\) independent scalar chains. The full variance and one-step bounds above still hold. The smaller crossing price \(t(e^{\omega_0}-1)\) now occurs \(V\) times. With \(\omega_0=2\,{\rm arsinh}(c/(2M))\), its heat weight tends to \(e^{-cL/2}>0\) at fixed \(L\). The centered crossing trace therefore diverges. This example establishes the need for information about multiplicities beyond (1).

### 5. Gauge-invariant counterexample to an automatic promotion of the gap

We next keep the full four-dimensional hypercubic link set, the unit \(SU(2)\) metric, periodic boundary conditions, and **every temporal Wilson face** with coupling \(t\). We change the spatial action only. The purpose is to test whether positivity, a nearest-layer Gaussian factor and the ordinary full Poincaré estimate could suffice without special use of the spatial Wilson interaction.

On the spatial torus with sides \(2m\), select in planes of directions one and two the plaquettes whose first two base coordinates are even, at all third coordinates. The \(V/4\) selected squares have disjoint vertex sets. Write \(q(x)={\rm ReTr}\,U_p(x)/2\) on each such square. Choose a smooth even function \(0\le v\le1\) on \([-1,1]\), with \(v=1\) on \([-1/3,1/3]\) and \(v=0\) for \(|q|\ge2/3\). Give each selected square spatial price \(B t\,v(q)\) at every time, with \(B=1024\). The other spatial prices vanish. These are smooth fixed-shape local gauge-invariant prices. We take
\[
          t=(\log M)/768,\qquad m=LM,\qquad H\ge m
\]
with \(L\) fixed and \(M\) sufficiently large. The normalized projected thermal trace \(S_m\) will tend to one. We will show that the ordinary Poincaré coefficient on the full periodic field is \(o(M^2/t)\) uniformly in \(H\), yet the invariant crossing gap is \(o(t/M)\).

Partition the spatial links into blocks \(b\), each consisting of one selected square's four links or one remaining link. There are at most \(3V\) blocks. On a block put \(w_b=e^{-B t v(q)}\) for a square and \(w_b=1\) for a singleton. The unprojected transfer is the product of
\[
 D_b(x,y)=\sqrt{w_b(x)}\, K_b(x,y)\sqrt{w_b(y)},\qquad
 K_b(x,y)=\exp\left[-t\sum_{e\in b}(1-x_e\cdot y_e)\right].
\]
These kernels are strictly positive and positive semidefinite, by the exponential series as for YM-R193. The spatial weights are invariant under the site groups, and the kinetic factors are invariant under simultaneous rotations. The normalized top eigenfunctions \(\psi_b\) are positive, simple and invariant. Their product is the top eigenfunction for both the unprojected and projected transfer. Write \(\pi_b=\psi_b^2\,dx\), and \(k_b\) for the density of the ground transition relative to \(\pi_b\).

Since \(e^{-8t}\le K_b\le1\), every transition row has density between \(e^{-8t}\) and \(e^{8t}\) against the probability proportional to \(\sqrt{w_b(y)}\psi_b(y)\,dy\). Its stationary mixture has the same bounds. Thus
\[
       \varepsilon\le k_b(x,y)\le A_*,\qquad
                   \varepsilon=e^{-16t},\qquad A_*=\varepsilon^{-1}.
                                                                         \tag{9}
\]
These estimates are independent of the barrier height \(B\). Each row contains a common component \(\varepsilon\pi_b\). The oscillation of the image of a bounded function under a transition is therefore at most \(1-\varepsilon\) times its initial oscillation. This continues to hold when the new field is acted on by any fixed site rotation, since \(\pi_b\) is invariant and the rows retain (9). A product of \(H\) such transitions, even with different rotations, has density within
\[
                       \Delta_H=A_*(1-\varepsilon)^{H-1}
\]
of one. Apply the oscillation estimate to the final kernel column with its mean one under \(\pi_b\). In particular every block's normalized trace at time \(m\) is at most \(1+\Delta_m\). The unprojected transfer commutes with gauge projection so
\[
                      1\le S_m\le (1+\Delta_m)^{3V}\longrightarrow1 .
\]
Here \(m\varepsilon=L M^{1-16/768}\) dominates every logarithm of the sizes.

Now take a smooth odd function \(\zeta(q)\) equal to \(1\) for \(q\ge1/3\) and \(-1\) for \(q\le-1/3\). Take \(f=\zeta(q)\) on one selected square. This is gauge invariant and has mean zero in \(\pi_b\) by the symmetry of flipping a single edge by the center element \(-1\) in both variables of \(D_b\). By the eigenfunction equation the density of \(\pi_b\) is proportional to \(w_b(x)B_b(x)^2\) with
\[
             B_b(x)=\int K_b(x,y)\sqrt{w_b(y)}\psi_b(y)\,dy .
\]
The ratio of the maximum to the minimum of \(B_b\) is at most \(e^{8t}\). The Haar measure of \(\{|q|\ge2/3\}\) is a fixed positive number since the plaquette product of independent Haar links is Haar. Thus
\[
   \pi_b(|q|\le1/3)\le C e^{-(B-16)t},\qquad
   {\rm Var}_{\pi_b} f=1-o(1),\qquad
   \int |df|^2\,d\pi_b\le C' e^{-(B-16)t}.                           \tag{10}
\]
The derivative is bounded and supported on the indicated interval. The same variance and energy hold for \(f(X)\) on the stationary crossing. Since \((B-16)/768>1\), its Rayleigh quotient is \(o(t/M)\). The disjoint square tests are mutually orthogonal in both norm and energy, giving at least \(V/4\) such small invariant crossing eigenvalues by min-max. On the other hand \(\langle f,(I-P)f\rangle\ge\varepsilon\|f\|_2^2\) by the common component of the block kernel. Therefore even the weaker comparison with \(I-P\) after (3) fails for bounded one-step constant. In fact any \(d\) in (2) must satisfy
\[
               d\ge c_1 t e^{(B-32)t}=c_1 t M^{31/24}
\]
for large \(M\), by the common component applied to \(f(Y)\) and (10). Moreover at \(s=m/(2t)\), the product of \(s\) with the displayed Rayleigh bound tends to zero. The disjoint tests therefore give \(T_s\ge (1-o(1))V/4\). The upper estimate in YM-R206 (1) diverges while \(S_m\to1\). It remains to verify the asserted whole-field bound, including temporal derivatives.

### 6. Uniform variance comparison on an open chain

Let an open chain of \(H\) variables, indexed from zero, have initial law \(\pi_b\) and transition kernels \(Q_j\) from \(j\) to \(j+1\) with densities in \([\varepsilon,A_*]\) against \(\pi_b\). We use \(\varepsilon\le1/2\), which holds for the sizes above. Let \(V_j(F)\) be the mean of the variance at site \(j\) conditional on all other chain variables. The bound we need is
\[
              {\rm Var}_{\rm open} F
                        \le 8 A_*^6\varepsilon^{-5}\sum_j V_j(F).
                                                                         \tag{11}
\]
Here a chain site consists of the whole spatial block at one time.

Reveal the chain from left to right. For the \(i\)-th martingale increment, condition on the prefix strictly before \(i\), sample two independent values \(Y_i,Z_i\) from the next row or initial law, and couple the futures as follows. Write \(Q_j=\varepsilon\pi_b+(1-\varepsilon)R_j\). At each following step, with probability \(\varepsilon\) give both chains the same new draw from \(\pi_b\) and thereafter use the same transitions. Until this reset occurs use independent \(R_j\) transitions on the remaining outcome. Each path has the correct marginal even conditional on the two initial draws. Taking the conditional expectation of the difference of the two values of \(F\), then applying Jensen, bounds the squared norm of this increment by half the mean squared difference.

Telescope the difference by replacing the \(Y\) values by the \(Z\) values from left to right. For \(j\ge i\) the \(j\)-th term compares the two hybrids with the common original prefix, \(Z_i,\ldots,Z_{j-1}\), either \(Y_j\) or \(Z_j\), and the remaining \(Y\) tail. It vanishes if the reset has occurred through \(j\). Let \(D_{ij}\) denote this term. We claim
\[
       \tfrac12\mathbb E |D_{ij}|^2
             \le 2 A_*^4\varepsilon^{-3}
                           (1-\varepsilon/A_*)^{j-i} V_j(F).       \tag{12}
\]
To compare the joint densities, the no-reset probability through \(j\) multiplied by the \(Z\)-prefix density up to \(j\) uses factors \((1-\varepsilon)R_k=Q_k-\varepsilon\pi_b\le(1-\varepsilon/A_*)Q_k\) on its \(j-i\) transitions. Conditional on this event and the initial prefix, the independent \(Y_j\) has density at most \(2 A_*\) against \(\pi_b\) by its last residual row, or the original bound when \(j=i\). The future \(Y\) tail conditional on \(Y_j\) has its ordinary law. Replacing its first transition from \(Y_j\) by the one from \(Z_j\) costs at most \(A_*/\varepsilon\), and nothing is needed at the last site. This leaves an ordinary open chain with value \(Z_j\) and an extra independent \(\pi_b\) value at that site. The open-chain conditional density at site \(j\) against \(\pi_b\) is at least \(\varepsilon^2/A_*^2\) by its incident rows, including the easier endpoints. Replacing the extra \(\pi_b\) draw by a conditionally independent copy therefore costs at most \(A_*^2/\varepsilon^2\). Half the resulting mean squared difference is exactly \(V_j(F)\), proving (12).

By the \(L^2\) triangle inequality the norm of the \(i\)-th martingale increment is bounded by
\[
     \sqrt{2 A_*^4\varepsilon^{-3}}
              \sum_{j\ge i}(1-\varepsilon/A_*)^{(j-i)/2}\sqrt{V_j(F)} .
\]
Taking the sequence \(\ell^2\) norm and using the triangle inequality over the shifts costs at most \(1/(1-\sqrt{1-\varepsilon/A_*})\le2 A_*/\varepsilon\). Orthogonality of the increments proves (11).

### 7. Restoring all temporal links in the counterexample

Condition on the entire temporal link field \(h\). The spatial variables split into independent block chains on the time circle, with rows \(k_b(x_j,h_j\cdot x_{j+1})\) relative to \(\pi_b\). Indeed the ground factors telescope around the circle, since the ground functions are invariant. Shared temporal links between different blocks are held fixed in this factorization. For one block, omit the final row to get the open law. The ratio of the maximum to the minimum of the closing density is at most \(A_*/\varepsilon\) by (9).

For the open law the single-time conditional density relative to \(\pi_b\) is proportional to at most two incident rows. The ratio of its largest to smallest weight is at most \((A_*/\varepsilon)^2\). The corresponding density ratio for \(\pi_b\) against product Haar is at most \(e^{(B+16)t}\) by the formula for \(B_b\). Thus a common single-time conditional coefficient is \(e^{(B+80)t}/3\) by the Haar gap three on products of unit three-spheres. We use here the elementary comparison that multiplying a measure by a positive bounded weight increases a Poincaré coefficient by at most the ratio of its supremum to infimum. This follows by taking the infimum over constants in the variance and comparing gradient integrals. Apply (11), close the chain and tensorize over the conditionally independent blocks. The spatial law at fixed \(h\) has coefficient at most
\[
                C_X=\tfrac83 e^{(B+288)t}.                          \tag{13}
\]
The additional exponents are \(16(6+5)=176\) from (11) and \(32\) from closing. The symbol \(X\) here represents all spatial layers.

The marginal density of \(h\) is proportional to the product over blocks of the integrals of the closed chains with their rotated rows. Each factor, up to an \(h\)-independent normalization, is between \(1-\Delta_H\) and \(1+\Delta_H\) by Section 5. The full density ratio is at most \(((1+\Delta_H)/(1-\Delta_H))^{3V}\le2\) for sufficiently large \(M\), uniformly in \(H\ge m\). Therefore the marginal coefficient of \(h\) is at most \(2/3\).

It is important to charge the derivative of the spatial conditional law only once at the scale of (13). For a temporal tangent vector \(u=(u_{j,v})\) at \(h\), let \(S_u\) be the derivative of the log of the unnormalized spatial weight. Its contribution on block \(b\) is a sum of terms \(s_j\) on adjacent time pairs, with
\[
 |s_j|\le t c_{b,j},\qquad
 c_{b,j}=\sum_{e\in b}(|u_{j,{\rm tail}(e)}|+|u_{j,{\rm head}(e)}|),
 \qquad \sum_{b,j}c_{b,j}^2\le48 |u|^2 .
\]
This uses unit quaternion multiplication and inversion, at most eight terms per block, and six incident spatial links per vertex.

In the open law and for \(0\le i<j\le H-2\),
\[
       |{\rm Cov}(s_i,s_j)|
             \le2t^2 c_{b,i}c_{b,j}(1-\varepsilon)^{j-i-1}.
\]
Condition on the variable at \(i+1\). The conditional mean of \(s_j\) there has oscillation at most \(2t c_{b,j}(1-\varepsilon)^{j-i-1}\) by the common row components. Thus the variance of the sum over the open pairs is bounded by \((1+4/\varepsilon)t^2\sum_j c_{b,j}^2\), using \(2ab\le a^2+b^2\) in the geometric sum. Including the remaining wrap term in the same open measure costs at most a factor two on each variance, giving \(10t^2\varepsilon^{-1}\sum_j c_{b,j}^2\) in total. Closing the law costs \(A_*/\varepsilon\). By independence at fixed \(h\),
\[
                    {\rm Var}_{X\mid h}(S_u)
                    \le480t^2\varepsilon^{-3}|u|^2 .                 \tag{14}
\]
This estimate uses the mixing of adjacent-pair observations under the chain transitions, independently of the barrier height in (13).

For a full-field function write \(g(h)=\mathbb E[F\mid h]\). Its differential in direction \(u\) is the mean of \(d_hF[u]\) plus \({\rm Cov}_{X\mid h}(F,S_u)\). Using (13) on \(F\), (14) on \(S_u\), and Cauchy–Schwarz gives
\[
 |\nabla g|^2\le(1+480t^2\varepsilon^{-3}C_X)
                                  \,\mathbb E[|dF|^2\mid h].
\]
Decomposition of variance finally gives
\[
 C_{\rm full}\le C_X+\tfrac23(1+480t^2\varepsilon^{-3}C_X)
                  \le C'(1+t^2)e^{(B+336)t}=o(M^2/t)
\]
since \(B+336=1360<2\cdot768\). This estimate is uniform over all even \(H\ge m\). Together with (10) it verifies the asserted obstruction at the same coupling and spatial size. For a different slope \(t=\kappa\log M\) the same estimates would require \(B-16\ge1/\kappa\) for (10) at the indicated order and \(B+336<2/\kappa\) here. This entails \(\kappa<1/352\). The example does not address coefficients of the size used in the usual physical running.

## Not done / not checked

GAP: the example with a large smooth barrier changes the spatial action and lacks the axis symmetry of isotropic Wilson measure. It has period two in the first two spatial directions, preserves temporal transfer positivity and site gauges, and allows extra simultaneous flips by the center of any one chosen spatial link across all time slices. It does not rule out a Wilson proof of (2) or the averaged estimate on \(V_s\). The derivative conditions in (5) are additional averaged estimates for a heat flow whose physical-scale behavior remains unknown. No physical seed or mass gap follows from this paper calculation.

## Resume here

Try bounding the averaged one-step variance on the simultaneous-invariant subspace using the actual fundamental spatial plaquette action, including exceptional endpoint configurations. For the heat test, a bound on the effective number of tangent directions must be accompanied by a bound on the variation of their Gram matrix. The scalar example separates that contribution from ordinary counting of spatial copies. One possible sufficient input for the first part of (5) follows by applying the absolute-value estimate in local orthonormal frames parallel at the evaluation point and using the integrated Bochner identity on each eigenfunction. With \(\mathcal R_\xi={\rm Ric}-\nabla^2\log\xi\), this gives \(E_s\le 2B_s-2\int{\rm tr}(\mathcal R_\xi A)\,d\xi\). A lower bound \((1+\delta)B_s/2\) on the last integral would suffice. No such bound is used in (4).
