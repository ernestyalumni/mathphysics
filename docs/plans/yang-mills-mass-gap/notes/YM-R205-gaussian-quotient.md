# YM-R205 | The endpoint energy quotient in the massive Gaussian field

## Result

Use the scalar law of YM-R204 with mass \(\mu=c/M\), \(c>0\), spatial periods \(2m\) with \(m=LM\), and precision \(t(\Delta+\mu^2 I)\), \(t>0\). Allow **any** stationary block of \(\ell\ge1\) crossings or the marginal of that block from any period \(H\ge\ell+2\). Put \(n=\ell+1\). For data \(f\) on slice zero define the energy quotient
\[
         \mathcal D(f)=\inf\left\{\mathbb E|\nabla F|^2:
                                  \mathbb E[F\mid X_0]=f\right\},     \tag{1}
\]
where the energy is the ordinary gradient energy on all block coordinates. An empty infimum is infinite. This is a closed quadratic form. Its operator \(Q\) on centered functions is the inverse of a compressed inverse generator.

For a spatial Hermite multi-index \(\alpha\ne0\), let \(K_\alpha=\sum_k\alpha_k\omega_k\) be the true transfer energy from YM-R204. Define
\[
 h_k=\begin{cases}
      2\sinh\omega_k,&\text{stationary block},\\
      2\sinh\omega_k\,\tanh(H\omega_k/2),&\text{periodic marginal},
     \end{cases}
 \qquad P_\alpha=\sum_k\alpha_k h_k .
\]
Then \(Q\) is diagonal on these endpoint Hermite modes, with eigenvalues
\[
 \boxed{\displaystyle
     q_\alpha\asymp_c t\big(\min\{P_\alpha^2,P_\alpha\}+P_\alpha/n\big).
       }                                                             \tag{2}
\]
Here \(\asymp_c\) denotes upper and lower bounds by positive constants depending only on \(c\), uniformly in the sizes, \(t\) and the occupations. In particular for the inverse \(b=B_\ell^{-1}\) of YM-R197 (3),
\[
                b(q_\alpha)\asymp_c P_\alpha
                            \asymp_c K_\alpha                       \tag{3}
\]
at stationarity or whenever \(H\ge m\). The first comparison holds even for shorter periods. The count after this transformation has the correct additive transfer scale at low and high energies. For each sufficiently large fixed \(L\), the corresponding centered trace is uniformly small in \(M\). Section 4 explains why the obstruction from YM-R204 does not persist for this operation. Section 5 gives sharp orders for the quotient energy on small supports.

## Labels

**conjectured**. Scalar Gaussian calculation awaiting independent review. We use the endpoint Hermite expansion of YM-R204 (7), give the minimization and the uniform resolvent estimates below, and make no Wilson spectral assumption. No measurements or formal replay.

## Evidence

### 1. Minimization on each Hermite component

Let \(\mathcal L\) be the positive block gradient generator on centered functions, and let \(Jf=f(X_0)\) be the isometric inclusion from centered endpoint functions. Thus \(J^*\) is conditional expectation. At each fixed size the centered block generator has positive gap. For each spatial mode \(k\), write
\[
 \rho_k=\mu^2+4\sum_{j=1}^3\sin^2(\pi k_j/(2m)),\qquad
       \omega_k=2\,{\rm arsinh}(\sqrt{\rho_k}/2).
\]
Let \(tA_k\) be its temporal block precision, with eigenvalues \(t a_{k,j}\) and real orthonormal eigenvectors \(v_{k,j}\). All time diagonal entries of \(A_k^{-1}\) equal \(G_k=1/h_k\) by stationarity or cyclic translation before taking the marginal. The covariance formulas in YM-R204 Sections 1–2 hold without requiring \(\ell=m\).

As in YM-R204 (7), form \(U_k\) by sampling index \(j\) with probability
\[
                    \frac{v_{k,j}(0)^2}{a_{k,j}G_k}
\]
and taking value \(a_{k,j}\). Let \(U_{k,i}\) be independent copies for the indicated occurrences and put \(Z_\alpha=\sum_k\sum_{i=1}^{\alpha_k}U_{k,i}\). In the normalized endpoint Hermite basis \(e_\alpha\), the operator \(R=J^*\mathcal L^{-1}J\) is diagonal with
\[
        R_\alpha=\mathbb E\frac1{t Z_\alpha}\quad(\alpha\ne0).
                                                                         \tag{4}
\]
Indeed, each endpoint Hermite degree expands across the temporal eigenvectors with squared coefficients given by the corresponding multinomial probabilities. Distinct spatial occupation lists have disjoint block expansions, and the scalar inverse is bounded on the centered block.

For completeness the vectors \(\xi_\alpha=\mathcal L^{-1/2}J e_\alpha/\sqrt{R_\alpha}\) are orthonormal. A centered extension \(F\) in the form domain with \(J^*F=f\) satisfies
\[
        f_\alpha=\sqrt{R_\alpha}\,
                       \langle \xi_\alpha,\mathcal L^{1/2} F\rangle .
\]
Hence its energy is at least \(\sum_{\alpha\ne0}|f_\alpha|^2/R_\alpha\). When this sum is finite, choose
\[
 F=\mathcal L^{-1/2}
           \sum_{\alpha\ne0}\frac{f_\alpha}{\sqrt{R_\alpha}}\xi_\alpha .
\]
The series inside converges in norm and this \(F\) gives equality. Constants extend with zero energy. This proves closedness, the domain description and \(q_\alpha=R_\alpha^{-1}\).

As a check, for one occurrence of \(k\) the quotient energy is exactly \(tG_k/\sum_{i=0}^\ell (A_k^{-1})_{0i}^2\). At stationarity this is
\[
        t(2\sinh\omega_k)\frac{1-e^{-2\omega_k}}{1-e^{-2n\omega_k}} .
\]
The factor at short block length already appears here. For several occurrences the inverse in (4) applies to their **sum**.

### 2. The spectral measure of a single endpoint coordinate

Suppress \(k\), and for \(z>0\) set
\[
 \phi(z)=\mathbb E e^{-zU},\qquad
 D(z)=\mathbb E\frac{zU}{1+zU}
        =h[(A+z^{-1}I)^{-1}]_{00},\qquad
 F_n(z)=\min\{z,\sqrt z\}+z/n .
\]
We claim
\[
 \begin{split}
 1-\phi(z)&\asymp_c\min\{1,h F_n(z)\},\\
 \phi(z)&\le \exp[-d_c h F_n(z)]\qquad(d_c>0).
 \end{split}                                                        \tag{5}
\]
The scalar inequalities \(x/(1+x)\le1-e^{-x}\le2x/(1+x)\) for \(x\ge0\) put \(1-\phi\) between \(D\) and \(2D\).

The precision obeys \(\rho I+\Delta_N\le A\le\rho I+\Delta_N+\Pi_\partial\) as in YM-R204 (4), with \(\Delta_N\) the path Laplacian and \(\Pi_\partial\) projection onto the two ends. Hence (8) there gives
\[
          D(z)\le\min\{1,hz,\ h(z/n+\tfrac{\pi}{2}\sqrt z)\}.
\]
For the reverse bound, first \(U\ge\rho\), and \(U\ge h/n\) because \({\rm Tr}\,A^{-1}=n/h\). These inequalities supply
\[
       D(z)\ge\max\left\{\frac{z\rho}{1+z\rho},
                              \frac{zh/n}{1+zh/n}\right\}.           \tag{6}
\]

To capture the remaining square-root term, regard \(A=A(\rho)\) as a function of the single spatial price. For any \(d>0\),
\[
                         A(\rho)+d I\le A(\rho+d).
\]
At stationarity the extra endpoint coefficient \(1-e^{-\omega}\) of YM-R204 Section 2 increases with \(\rho\). For a periodic marginal use the minimum over the exterior values in the Schur complement. Raising \(\rho\) by \(d\) adds \(d\) times the squared block norm plus a nonnegative exterior term before minimization. Taking inverses and using the endpoint variance at the new price gives
\[
           [(A+z^{-1}I)^{-1}]_{00}
                   \ge\frac1{\sqrt{(\rho+z^{-1})(4+\rho+z^{-1})}} .  \tag{7}
\]
Indeed the stationary value is the right side, and the periodic one has the additional factor \(\coth(H\omega(\rho+z^{-1})/2)\ge1\).

If \(z\rho\ge1\), (6) gives \(D\ge1/2\). If \(z\rho<1\), (7) gives \(D\gtrsim h\min(z,\sqrt z)\) since \(\rho+z^{-1}<2/z\). Combining this with the second part of (6) proves the first line of (5).

Put \(u=h F_n(z)\). At \(u\le1\) the first line gives the second using \(1-x\le e^{-x}\). At \(u>1\), if \(hz/n\ge u/2\), then \(zU\ge u/2\). Otherwise \(h\min(z,\sqrt z)\ge u/2\). Since \(h^2\le\rho(4+\rho)\) and \(\rho\le c^2+12\),
\[
             zU\ge z\rho\ge\frac{z h^2}{4+\rho}
                           \ge\frac{u^2}{4(16+c^2)} .
\]
This proves (5) for every \(z>0\), including arbitrarily short blocks.

### 3. Every Hermite product and the thermal trace

For a fixed nonempty occupation list abbreviate \(P=P_\alpha\) and \(D_\alpha=\min(P^2,P)+P/n\). By positivity and independence,
\[
         t R_\alpha
              =\int_0^\infty \prod_k \phi_k(z)^{\alpha_k}\,dz .       \tag{8}
\]
Using (5), the integrand is at most \(e^{-d_c P F_n(z)}\). Dropping \(z/n\) and integrating on \(z\le1\) and \(z\ge1\) gives an upper bound \(C_c(P^{-1}+P^{-2})\). Keeping only \(z/n\) gives the separate upper bound \(n/(d_c P)\). Their minimum is bounded by a constant times \(1/D_\alpha\).

For a lower bound, the elementary inequality \(1-\prod_i x_i\le\sum_i(1-x_i)\) on \([0,1]\) and (5) show
\[
        1-\prod_k \phi_k(z)^{\alpha_k}\le C_c P F_n(z).
\]
For \(0<z\le\delta/D_\alpha\), \(P z/n\le\delta\). If \(P\ge1\), then \(P\min(z,\sqrt z)\le Pz\le\delta\). If \(P\le1\), it is at most \(P\sqrt z\le\sqrt\delta\). Choose fixed \(\delta>0\) sufficiently small in terms of \(c\). The integrand in (8) is then at least \(1/2\) throughout that interval. This proves \(t R_\alpha\asymp_c1/D_\alpha\) and (2).

The function \(B_\ell\) in YM-R197 (3) satisfies the uniform comparison
\[
      B_\ell(k)\asymp t\big(\min(k,k^2)+k/n\big)\qquad(k\ge0).
\]
For \(k\le1\) use \(1/(2n)\le1/(2\ell)\le1/n\), and for \(k\ge1\) its linear piece is comparable to \(tk\). Since \(B_\ell\) is increasing, convex and vanishes at zero, \(B_\ell(u k)\le u B_\ell(k)\) for \(0\le u\le1\) and the reverse inequality holds for \(u\ge1\). Thus \(q_\alpha\asymp_c B_\ell(P_\alpha)\) implies \(b(q_\alpha)\asymp_c P_\alpha\). Finally \(2\sinh\omega_k\asymp_c\omega_k\) since each \(\omega_k\) is bounded above in terms of \(c\). For \(H\ge m\) the hyperbolic tangent in \(h_k\) is bounded below by a strictly positive constant depending on \(c\) by YM-R204 (2). This completes (3).

At stationarity or \(H\ge m\), for positive constants \(d_c,D_c\) independent of \(M,L,\ell,t\), the whole centered trace satisfies
\[
 S_{D_c m}-1\le {\rm Tr}_0 e^{-m b(Q)}
                           \le S_{d_c m}-1
                           \le C_c e^{-\gamma_c L}                 \tag{9}
\]
with \(S_s\) from YM-R204 (3). This uses every Hermite occupation, including repetitions at arbitrarily high degree. In particular when \(\ell=m\), the quotient count, including the constant, has
\[
         \log N_Q(tW/M^2)\asymp_{c,L}W^{3/8}
                    \qquad\big(W_0(c,L)\le W\le M^2\big).
\]
Indeed \(b(tW/M^2)\asymp\sqrt W/M\) for \(1\le W\le M^2\) at this length. Apply (3) and the transfer count of YM-R204 (1) with a constant multiple of \(\sqrt W\).

For shorter periodic circles the factor \(\tanh(H\omega_k/2)\) matters. If \(H/M\to0\) and \(\ell\le H-2\), even the frequency zero has \(h_0/\omega_0\to0\). The unqualified comparison with \(K_\alpha\) cannot be uniform in that regime.

### 4. Why the operation matters

For the same endpoint mode, linear compression of the spectral trace gives \(\mathbb E e^{-m b(t Z_\alpha)}\) by YM-R204 (7). The quotient instead gives \(e^{-m b(1/\mathbb E[1/(t Z_\alpha)])}\). In the first expression every realization with a small sum contributes directly to the trace. Its total diverges at \(\ell=m\) by YM-R204 Section 4. In the second expression the resolvent average is taken first and (8) accounts for every summand in \(Z_\alpha\). This yields the finite estimate (9). The endpoint restriction of the original gradient energy gives yet another expression, \(t\sum_k\alpha_k h_k\), before applying \(b\).

Ordinary heat at a single time is a separate test as well. From YM-R204 (7),
\[
  {\rm Tr}_0[J^* e^{-(m^2/t)\mathcal L}J]
            =\prod_k(1-\phi_k(m^2))^{-1}-1
            \le C_c e^{-\gamma'_c L} .
\]
Here we assume stationarity or \(H\ge m\) and use \(F_n(m^2)\ge m\) in (5) followed by the scalar transfer sum. This one-time bound does not imply the finiteness of a uniform upper bound for the compressed nonlinear trace.

### 5. Energy of endpoint functions on small sets

Let \(\pi\) be the actual endpoint marginal of the block. At stationarity or \(H\ge m\), for \(h\ge1\), define \(y=h/M\). We obtain
\[
 \inf_{\pi(f\ne0)\le e^{-h},\ \|f\|_2=1}\mathcal D(f)
        \asymp_c t\big(\min(y^2,y)+y/n\big).                         \tag{10}
\]
The infimum allows noncentered functions. This distinguishes the low support cost from the faster growth at large \(h\) required in the sufficient profile of YM-R197.

For the lower bound work in standardized endpoint coordinates. Their ordinary Gaussian gradient energy is \(E_{\rm std}(f)=\sum_\alpha |\alpha|\,|f_\alpha|^2\), with \(|\alpha|=\sum_k\alpha_k\). A unit function with the indicated support satisfies
\[
             h\le{\rm Ent}_\pi(f^2)\le 2 E_{\rm std}(f).
\]
The first inequality is Jensen on that support. For the second, the standard Gaussian semigroup \(P_s g(x)=\mathbb E g(e^{-s}x+\sqrt{1-e^{-2s}}G)\) with standard Gaussian \(G\) satisfies \(\nabla P_s g=e^{-s}P_s\nabla g\). Cauchy–Schwarz gives \(\int|\nabla P_s g|^2/(P_s g)\,d\pi\le e^{-2s}\int|\nabla g|^2/g\,d\pi\). Integrate the negative entropy derivative, which is this Fisher integral by Gaussian integration by parts, from zero to equilibrium. Taking \(g=f^2\) gives the factor two. The computation first applies to smooth bounded densities bounded away from zero, then to \(f^2\) by regularization, smooth approximation in the Gaussian first Sobolev norm and lower semicontinuity of entropy.

By (2) and \(P_\alpha\asymp_c K_\alpha\), finite quotient energy implies finite \(E_{\rm std}\) at each fixed size because \(K_\alpha\ge d_c|\alpha|/M\). The function \(u^2/(1+u)\) is increasing and convex for \(u\ge0\), and comparable to \(\min(u,u^2)\). Including \(q_0=K_0=0\), Jensen with probabilities \(|f_\alpha|^2\) now gives the lower bound of (10) from \(\sum_\alpha K_\alpha |f_\alpha|^2\ge d_c h/(2M)\).

For the upper bound take the normalized test proportional to \(\chi(\sqrt h\,(Z-\sqrt{2h}))\) on the standardized spatial zero mode \(Z\), with \(\chi\) a fixed nonzero smooth bump supported in \((0,1)\). Its support has probability at most \(e^{-h}\). The Gaussian density varies by a bounded ratio over the indicated interval of length \(1/\sqrt h\). The squared norm of its first derivative is \(O(h)\) and the norm of \((-\partial_Z^2+Z\partial_Z)f\) is \(O(h)\), since \(Z=O(\sqrt h)\) throughout the support. Its first and second Hermite degree moments are therefore \(O(h)\) and \(O(h^2)\). Apply the upper bound in (2) with \(P_\alpha=j h_0\) on degree \(j\) of this mode and \(h_0\asymp_c1/M\). Bounding the average of the minimum by the smaller of the two separate averages proves (10).

In particular at \(\ell=m\) the order for \(1\le h\le M\) is \(t h^2/M^2\). For \(h\gg M\) it is \(t h/M\). A profile with uniformly superlinear growth in \(h/M\) at large values would already exclude this Gaussian quotient, even though (9) holds. The finite choice of YM-R197 (17) also asks for an extra factor of order \(\log M\) at \(h=M\log M\) with fixed \(H_0\).

## Not done / not checked

GAP: the diagonalization uses independent spatial modes and the Gaussian Hermite expansion. The corresponding conditional expectation for a nonabelian Wilson field need not have these spectral weights. This computation supplies no Wilson estimate on the endpoint quotient and no continuum mass gap.

## Resume here

For Wilson fields investigate the centered endpoint resolvent \(J^*\mathcal L^{-1}J\) through the integral of \(J^*e^{-s\mathcal L}J\). The scalar argument uses estimates for products of endpoint observations across all heat times before inverting. A bound on one compressed trace has a different effect.
