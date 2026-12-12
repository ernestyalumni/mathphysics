# YM-R274 | Compressing the Wilson slice before the trial test

## Result

On the ordinary even \(m=2r\) Wilson ring let \(X,Z\) be opposite spatial slices and observe \(U\) from \(X\), allowing randomization independent of the rest of the field given \(X\). Use the trial operator only on \(U\). Write the conditional square-root row as \(H_x(z)=\sqrt{p(z\mid x)}\) and define
\[
 \begin{split}
   \eta&=\mathbb E\|H_X-\mathbb E[H_X\mid U]\|_{L^2(dz)}^2,\\
   J(u,z)&=\sqrt{p_U(u)}\,\mathbb E[H_X(z)\mid U=u],\\
   \Phi(u,z)&=\sqrt{p_{U,Z}(u,z)}.
 \end{split}
\]
For a real unit trial function \(\phi\) on the observation space let \(P\) be its rank-one projection in the \(u\) variable. Put \(p_{\rm exc}=1-1/S_m\), where \(S_m\) is the transfer trace divided by its top power. Then
\[
           \boxed{\quad p_{\rm exc}\le\eta+\|(I-P)J\|_2^2 .\quad}   \tag{1}
\]
In particular the two terms can be priced separately without approximating the full logarithmic derivative of the slice law.

The retained test can alternatively use \(\epsilon\ge\|(I-P)\Phi\|_2^2\) in \([0,1]\). For any \(0\le c\le\langle J,\Phi\rangle\) one has
\[
  \boxed{\quad
       S_m^{-1}\ge
          c\left(\sqrt{c(1-\epsilon)}
                         -\sqrt{(1-c)\epsilon}\right)_+^2 .
    \quad}                                                         \tag{2}
\]
One can take \(c=1-\eta\), or \(c=\exp[-I(X{:}Z\mid U)/2]\), or a bound using a single binary experiment below. Both (1) and (2) permit a retained trial heat test with a spectral cutoff. For a spatial forest followed by selected chord variables the trial cost for \(\Phi\) has an upper bound by the signed single-crossing statistic of YM-R266 **restricted to the retained chords**. The last statement controls \(\Phi\) in (2). It cannot be used as a direct estimate of the derivative energy of \(J\) in (1). The other variables need no trial score. The information lost in dropping them is charged by \(\eta\) or a corresponding affinity bound.

In the massive scalar control a bounded number of retained Fourier modes suffices at large multiplier, even zero modes retained in total. This verifies the normalization without demonstrating an advantage of retention. Forgetting one independent slow sign can spoil the conclusion even with zero retained leakage. Thus a retained-space estimate alone cannot be used as a certificate in this generality.

## Labels

**conjectured**. Paper argument for independent review. Uses the positive transfer framework of YM-R258, the trial concept of YM-R266, and the Gaussian observation of YM-R202 for one specialization. The experiment in Section 2 uses the elementary bit inequalities of YM-R263. No numerical measurement, formal replay or estimate of the needed physical Wilson inputs.

## Evidence

### 1. Two compressions of the same square-root row

Use normalized slice Haar and the symmetric positive projected transfer of YM-R215. Write \(Z_m={\rm Tr}\,T^m,\ S_m=Z_m/\lambda_0^m,\ K_m=2\log S_m-\log S_{2m}\). The square root of the joint density is
\[
    k(x,z)=T^r(x,z)/\sqrt{Z_m},\qquad
    a(x)^2=\int k(x,z)^2dz,\qquad H_x=k(x,\cdot)/a(x).
\]
The kernel is positive pointwise, \(a>0\), \(\|H_x\|_2=1\) and \(\|k\|_{\rm op}^2=1/S_m\). This uses the full physical transfer including every spatial center sector. All three formulas for \(J,\Phi,\eta\) use the true input \(X\) with density \(a^2\). Take a standard Borel observation with density \(p_U\) against a fixed reference \(du\), allowing counting or the observation law itself. On sets of zero density the joint kernels may be defined to be zero. Unmarked kernel norms and pairings use \(du\,dz\).

The conditional operator
\[
       C f(u)=\sqrt{p_U(u)}\,\mathbb E[f(X)/a(X)\mid U=u]
\]
is a contraction from \(L^2(dx)\) to \(L^2(du)\) by Jensen. Acting on the first coordinate gives \(J=Ck\). Hence
\[
          \|J\|_{\rm op}^2\le1/S_m,\qquad
          \|J\|_2^2=1-\eta,\qquad \|\Phi\|_2^2=1,\qquad
                         0\le J\le\Phi .                            \tag{3}
\]
The last comparison is pointwise by Jensen on \(H_X(z)\), since \(p(z\mid u)=\mathbb E[H_X(z)^2\mid U=u]\). The squared norm of \(PJ\) is \(\|J^*\phi\|^2\le1/S_m\), proving (1). At \(\phi=\sqrt{p_U}\) the right side of (1) is exactly the variance decomposition
\[
        {\rm Var}(H_X)=\eta+{\rm Var}(\mathbb E[H_X\mid U]).
\]
Here the variance uses squared Hilbert norm. In particular no independence of observed and discarded coordinates is assumed.

For (2) put \(b=\langle J,\Phi\rangle\). Equation (3) gives \(1-\eta\le b\le1\), and
\(\|J-\Phi\|_2^2=2-\eta-2b\le\eta\).
The projection \(P\) on kernels has range \(\{\phi(u)v(z)\}\). If \(P\Phi\ne0\), its normalization \(e=P\Phi/\|P\Phi\|_2\) has overlap \(\|P\Phi\|_2\ge\sqrt{1-\epsilon}\) with \(\Phi\), and its component orthogonal to \(\Phi\) has norm at most \(\sqrt\epsilon\). Since \(J-b\Phi\) is orthogonal to \(\Phi\), only the perpendicular part of \(e\) pairs with that residual. Also \(\|J-b\Phi\|_2^2=1-\eta-b^2\le b(1-b)\). It follows that
\[
            \|P J\|_2\ge
          \left(b\sqrt{1-\epsilon}-\sqrt{b(1-b)\epsilon}\right)_+ .
\]
The expression on the right is the product of \(\sqrt b\) and the positive part of an increasing difference \(\sqrt{b(1-\epsilon)}-\sqrt{(1-b)\epsilon}\), so it is nondecreasing in \(b\). This proves (2), including \(P\Phi=0\) since then \(\epsilon=1\). A simpler bound is \(p_{\rm exc}\le\eta+(\sqrt\eta+\sqrt\epsilon)^2\) by (1) and the norm of \(J-\Phi\).

Any upper bound for \(p_{\rm exc}\) strictly below \(p_*=1-e^{-1/40}\) gives \(K_m<1/20\), because \(S_{2m}\ge1\). Equivalently an available lower bound for \(1/S_m\) strictly above \(e^{-1/40}\) suffices.

### 2. What to charge for the discarded variables

Use \(I(A{:}B\mid C)\) for conditional mutual information in nats. The scalar \(b\) in Section 1 is the Hellinger affinity between two laws on \((U,X,Z)\). Both draw \((U,X)\) from the true joint law. In the first, draw \(Z\) from its law given \(X\). In the second, draw it independently of \(X\) given \(U\), from the true law of \(Z\mid U\). The definition of \(b\) follows by integrating the two square roots against the common law of \((U,X)\) and \(dz\). In particular the formula remains valid for a deterministic observation. Jensen under the first law gives \(b\ge e^{-I(X{:}Z\mid U)/2}\). Also
\[
       \eta\le 1-b^2\le 1-e^{-I(X{:}Z\mid U)}
                                      \le I(X{:}Z\mid U),             \tag{4}
\]
using Cauchy–Schwarz for \(b\le\|J\|_2\).

Let an independent fair bit select the two laws just described, and denote its mutual information with \((U,X,Z)\) by \(I_{\rm bit}\) in nats. Then \(I_{\rm bit}\le1-b\le2I_{\rm bit}\). Indeed with the midpoint as reference the densities are \(1\pm x\), \(|x|\le1\). The elementary inequality
\[
     \tfrac12(1-\sqrt{1-x^2})\le
      [(1+x)\log(1+x)+(1-x)\log(1-x)]/2
                                  \le1-\sqrt{1-x^2}
\]
follows by integrating \(x\le\operatorname{arctanh}x\le x/\sqrt{1-x^2}\) on the positive interval, then using evenness and \(x^2\ge1-\sqrt{1-x^2}\). Thus \(c=(1-2I_{\rm bit})_+\) is allowed in (2). Unlike the ordinary length experiment of YM-R263, the second draw here erases dependence at the **same** ring length.

For a deterministic coordinate split \(X=(U,V')\) with product reference, there is a conditional derivative alternative. Suppose the mean-square conditional variance bound
\[
    \mathbb E\,{\rm Var}(H_X\mid U)
              \le C_{\rm fast}\,\mathbb E\|\nabla_{V'}H_X\|_2^2     \tag{5}
\]
holds for these particular Hilbert-valued rows in the indicated coordinates with square-integrable derivatives. Uniform conditional Poincaré inequalities would suffice. With ordinary link or forest coordinates as in Section 4, differentiation of \(H_x\) gives
\[
        \mathbb E\|\nabla_{V'}H_X\|_2^2
        =\mathbb E|g_{V'}(X,Z)-b_{V'}(X)|^2 .
\]
Here \(g_{V'}=\nabla_{V'}\log k(X,Z)\) and \(b_{V'}=\nabla_{V'}\log a(X)\). They are conditional means of the corresponding forward crossing derivative given \(X,Z\) and given \(X\), respectively. Tree coordinates under which \(H\) is constant can be left out. Thus (5) charges only the conditional force response of the discarded variables, without approximating their slice score by a trial. A deteriorating \(C_{\rm fast}\) or a hidden mode can defeat this estimate. The total normalized force estimate of YM-R269 alone does not control this product.

### 3. Trial heat on the retained space

Take any nonnegative self-adjoint trial generator \(L\) on the retained space with a specified unit vector \(\phi\) at zero, and denote the projection onto that vector by \(P\). One may restrict to an invariant subspace containing both the columns under test and the trial vector, with both \(P\) and \(L\) on that subspace. In particular take the trial vector invariant under the root actions when using that sector. For \(F=J\) or \(\Phi\), put
\[
 {\cal E}_s(F)=\langle F,(I-e^{-s L})F\rangle,\qquad
  E_\Lambda(F)=\|(\mathbf1_{[0,\Lambda)}(L)-P)F\|_2^2 .
\]
The coefficient can include residual zero modes. By the spectral theorem for \(s,\Lambda>0\),
\[
     \|(I-P)F\|_2^2
       \le E_\Lambda(F)+
           \frac{{\cal E}_s(F)}{1-e^{-s\Lambda}} .                  \tag{6}
\]
One may replace the fraction by \(\langle F,LF\rangle/\Lambda\) in the quadratic form domain. A certified gap at least \(\Lambda\) with simple ground makes \(E_\Lambda=0\). Otherwise (6) needs only the projection of the specified columns onto that low space. This is a heat cutoff on \(U\), with no heat operator on omitted coordinates. The numerator is bounded by \(\|F\|_2^2\), even if the derivative cost is large.

For a positive smooth unit trial \(\phi\) on a compact Riemannian observation space with volume reference take the form \(\int|\nabla f-f\nabla\log\phi|^2du\). Its ground transform is the ordinary reversible gradient form with invariant density \(\phi^2\). If \(U_0,U_s\) are drawn at stationary separation \(s\) for that trial diffusion, then
\[
    {\cal E}_s(F)=\tfrac12\,\mathbb E
           \left\|\frac{F(U_0,\cdot)}{\phi(U_0)}
                         -\frac{F(U_s,\cdot)}{\phi(U_s)}\right\|^2 .
\]
This follows by expanding the square and conjugating by multiplication by \(\phi\). In particular \(\phi=\sqrt{p_U}\) gives bounded vectors of norm at most one in both versions of this formula, provided the true marginal is available. An arbitrary trial does not give the same pointwise normalization.

### 4. Retained chords and a restricted ordinary step

In the Wilson slice choose any spanning forest with one root per tree. Isolated sites are allowed. Write \(r_v\) for the ordered product from the root to \(v\), using inverses where necessary. For a nontree link \(e=(v,w)\) define its chord coordinate \(r_v x_e r_w^{-1}\). In Haar the vertex transports away from roots and all chord coordinates have product probability Haar law. Indeed change the tree links to transports successively and then use left and right translations on the other links. Under a site rotation \(q\) the coordinate of \(e\) is acted on from the two ends by \(q_{\rm root(v)}\) and \(q_{\rm root(w)}^{-1}\). Thus the kernel \(k\) and the one-slice density are independent of the nonroot transports in these coordinates. Their remaining dependence is invariant under the residual simultaneous root action, and \(k\) is separately invariant under site gauges at \(Z\).

Take \(U\) to be any specified list of chord coordinates and let \(V'\) include all the others and the nonroot transports. The empty forest permits ordinary link subsets. The columns of \(J,\Phi\) are invariant under the induced root action on \(U\) by integration of the omitted coordinates. Any restricted spectral argument must keep the whole invariant subspace needed for these columns. Independent spatial center invariance is not assumed. In particular, where the action is transitive on the retained list, its column space consists only of constants and all the burden can fall on the discarded variables.

Write \(G_U^+\) for the derivative of the log forward step with respect to the retained chord variables. It is obtained by rotating each corresponding component of YM-R266 (3) by \(\operatorname{Ad}r_v\) in the left-multiplication frame. Indeed the vertex transports do not depend on nontree links. Haar divergence in the retained coordinates uses these same frames. There is no derivative of a gauge-fixing determinant. Put
\[
       g_U(X,Z)=\nabla_U\log k(X,Z)
                          =\mathbb E[G_U^+\mid X,Z].
\]
By differentiating the marginal \(p_{U,Z}(u,z)=\int k(u,v',z)^2dv'\),
\[
                \nabla_U\log\Phi(U,Z)
                         =\mathbb E[g_U(X,Z)\mid U,Z].
\]
For a smooth equivariant trial field \(B(U)\), the form of the retained operator \((\nabla-B)^*(\nabla-B)\) therefore obeys
\[
 \begin{split}
 \iint|(\nabla_U-B)\Phi|^2du\,dz
     &=\mathbb E|\mathbb E[G_U^+\mid U,Z]-B(U)|^2\\
     &\le\mathbb E|g_U(X,Z)-B(U)|^2\\
     &=\mathbb E\!\left[
          \operatorname{div}_U(B-G_U^+)+|B|^2-|G_U^+|^2\right].
 \end{split}                                                       \tag{7}
\]
For the last equality the two arcs are independent mirrors given the full \(X,Z\), so the middle cost is the expectation of
\(\langle G_U^+-B,G_U^--B\rangle\). The full log weight has derivative \(G_U^++G_U^-\). Haar integration by parts in the retained coordinates gives (7) with the displayed negative force square. The last line uses an ordinary single crossing and only the chosen components of its derivative. A trial \(B=\nabla_U\log\phi\) gives the operator of Section 3. For a general \(B\) one can shift the bottom eigenvalue to zero and take a normalized ground vector as trial. The unshifted upper estimate in (7) is still valid for the shifted energy.

The first inequality in (7) also has an exact correction description. Keep \(U,Z\) fixed and treat **all remaining links in both arms and the omitted slice coordinates** as interior variables. Let \(w>0\) be their joint unnormalized weight against product Haar. For any smooth interior vector fields \(W_j\), indexed by scalar retained frame components, add \(w^{-1}\operatorname{div}_{\rm int}(w W_j)\) to the corresponding \(G_U^+-B\) component. The infimum of its full squared norm in expectation over these corrections is the first line of (7). Each correction has zero conditional mean, so projection gives one inequality. For equality solve the product Haar Poisson equation with right side \(w(\mathbb E[G_{U,j}^+\mid U,Z]-G_{U,j}^+)\), of zero Haar mean at fixed endpoints. The mean-zero inverse on the compact connected product gives a smooth solution, also smooth in the parameters by differentiation of the data. Its gradient divided by \(w\) gives \(W_j\). This argument supplies no bounded-range choice. The two arms are generally dependent after conditioning just on \(U,Z\). No factorization under that smaller conditioning was used.

In contrast to a full-slice trial, (7) has no sum of score errors over the omitted variables. Omitting them only from the signed expression without paying a loss such as \(\eta\) in (1) would be invalid.

### 5. One Gaussian observation precision

Use \(U_s=sA(X)+\sqrt s\,G\) with \(s>0\), \(A(X)\) a bounded Euclidean vector and \(G\) standard Gaussian independent of the field. The raw quaternion choice in YM-R202 is one example. Gauge-invariant features or equivariant features with an orthogonal action and isotropic noise are also allowed. The columns must be tested in the appropriate space for the actual observation, without projecting away a transformation under which they may vary.

Use the true marginal trial \(\phi_s=\sqrt{p_{U_s}}\). Its conjugate gradient form acts on \(F/\phi_s\). Write \(\eta(s)\) for the loss in Section 1 at this precision. The retained form energies satisfy
\[
 \begin{split}
    {\cal E}_{\rm grad}(\Phi)
       &=\tfrac14\mathbb E
         |\mathbb E[A\mid U_s,Z]-\mathbb E[A\mid U_s]|^2
          =\tfrac12\frac{d}{ds} I(Z{:}U_s),\\
    {\cal E}_{\rm grad}(J)
       &=\mathbb E\|\operatorname{Cov}(H_X,A\mid U_s)\|_{\rm HS}^2
          =-\eta'(s).
 \end{split}                                                       \tag{8}
\]
In particular if the ordinary marginal gradient form on the selected space has gap at least \(\nu_s>0\) above its simple constant mode, (1) gives
\[
                         p_{\rm exc}\le\eta(s)-\eta'(s)/\nu_s .       \tag{9}
\]
Here one uses only the marginal Poincaré form on Euclidean observation space, applied to the columns of \(J/\phi_s\). Their bounded posterior means and bounded first derivatives for fixed \(s\) give membership in its form domain by smooth cutoff and Gaussian tails. Compactness of the observation space is unnecessary. The gap in (9) uses the coordinates of \(s A+\sqrt s G\), including their scale. On the unrestricted space a linear coordinate test forces \(1/\nu_s\ge s+s^2\operatorname{Var}(A_i)\) for every \(i\). A restricted space may exclude such coordinates.

For the first line, the Gaussian likelihood has log derivative in the observed variable \(u\) equal to \(A-u/s\). Subtract the two marginal scores and include the factor one half from the square root. The information derivative is YM-R202 (1) with \(A\) as the signal. Its proof applies to every bounded \(A\), since the density given \(A\) has drift \(A\) and variance parameter \(s\). For the second line let \(h(u)=\mathbb E[H_X\mid U_s=u]\) and \(b(u)=\mathbb E[A\mid U_s=u]\). Differentiating the posterior gives \(\nabla h=\operatorname{Cov}(H_X,A\mid u)\). Writing \(p=p_{U_s}\), the Gaussian kernel gives
\[
       \partial_s p=\tfrac12\Delta p-\operatorname{div}(p b),
       \qquad
       \partial_s(p h)=\tfrac12\Delta(p h)
                 -\operatorname{div}\big(p(h\otimes b+\nabla h)\big).
\]
Differentiate \(\int\|h\|^2p\), or equivalently pair the second equation with \(2h\) and the first with \(-\|h\|^2\). The drift terms cancel on integration by parts. Diffusion gives \(-\int\|\nabla h\|^2p\) and the extra flux gives twice the same integral with positive sign. This proves (8) as \(\eta(s)=1-\int\|h\|^2p\). All identities can first be applied in finite-dimensional projections of the row space. On compact positive precision intervals bounded signals and unit rows give Gaussian tails times polynomials for the differentiated integrals and uniform bounds on the posterior covariance. Passing to the Hilbert-valued identities by dominated convergence is therefore valid.

The first line of (8) is the familiar information derivative. The second gives a single-precision test with the loss \(\eta(s)\) still to be bounded. YM-R202 integrates the information derivative from zero and uses heat estimates on the posterior field. Here the relevant gap or heat test is on the marginal observation space. This does not give a free upper bound on that gap's inverse. In YM-R258 the inner product of the same uncompressed rows is the kernel \(F_m\), and the criterion uses an opposite covariance and a thermal slope. Equations (1)–(2) need the separate compression loss but do not use a slope or a changed period.

### 6. A retained Fourier ball in a massive scalar field

Consider the real periodic Gaussian field with nearest-neighbor precision \(t(-\Delta_{\rm lat}+a^2/M^2)\), \(a>0\), time length \(m=LM\) and three spatial lengths \(2m\). Use a real orthonormal spatial Fourier basis, counting the real multiplicities of conjugate pairs. With centered frequency representatives \(k=\pi j/m\) put
\[
       2(\cosh\omega_j-1)=a^2/M^2+4\sum_i\sin^2(k_i/2),
                   \qquad d_j=e^{-m\omega_j}.
\]
Observe the modes \(|j|\le R\) in \(X\), denoting this set by \(A_R\) with the real multiplicities. At fixed \(R\) its size is \(O((1+R)^3)\) independently of the mesh.

The coordinates are independent between modes. On a single mode the opposite Gaussian pair has correlation
\(\rho_j=2\sqrt{d_j}/(1+d_j)\), by periodizing the covariance at integer separation \(k'\) proportional to \(e^{-\omega_j |k'|}\). This inverse of the one-dimensional tridiagonal precision follows by direct multiplication, as in YM-R266 Section 6. For common variance \(v_j\) the conditional law has mean \(\rho_j X_j\) and variance \(v_j(1-\rho_j^2)\). Thus the inner product of the square-root rows at \(x,x'\) is \(\exp[-\rho_j^2(x-x')^2/(8v_j(1-\rho_j^2))]\) by Gaussian integration. Averaging over independent \(x,x'\) gives
\[
       \|\mathbb E H_{X_j}\|^2
                   =\sqrt{\frac{1-\rho_j^2}{1-\rho_j^2/2}}
                   =\frac{1-d_j}{\sqrt{1+d_j^2}} .
\]
Consequently
\[
       \eta=1-\prod_{j\notin A_R}\frac{1-d_j}{\sqrt{1+d_j^2}}
                          \le 2\sum_{j\notin A_R}d_j .               \tag{10}
\]
The inequality uses \(1-(1-d)/\sqrt{1+d^2}\le2d\) for \(0\le d\le1\).

Use the product of the retained transfer ground functions as trial \(\phi\). For clarity the one-coordinate step is proportional to
\(\exp[-t(\cosh\omega_j(x^2+y^2)-2xy)/2]\). Completing the square gives ground function proportional to \(e^{-t\sinh(\omega_j)x^2/2}\). After the ground transform the transition is Gaussian autoregression with coefficient \(e^{-\omega_j}\), stationary variance \(1/(2t\sinh\omega_j)\), and the trial generator is the gradient generator of that Gaussian. In the common Hermite basis the transfer ratios are \(e^{-l\omega_j}\), and the trial eigenvalues are \(l\nu_j\) with \(\nu_j=2t\sinh\omega_j\), \(l=0,1,\ldots\). These identities follow by applying the transition and the generator to the standard Hermite generating function \(e^{sx-s^2/2}\) in the standardized variable, as in YM-R266.

On the retained coordinates \(J\) and \(\Phi\) have the same normalized product of square-root joint kernels. The discarded \(Z\)-coordinates contribute a fixed vector of norm \(\sqrt{1-\eta}\) for \(J\), and a unit vector for \(\Phi\). Hence
\[
 \begin{split}
     \|(I-P)J\|_2^2
       &=(1-\eta)\left(1-\prod_{j\in A_R}(1-d_j)\right),\\
     {\cal E}_s(J)
       &=(1-\eta)\left(1-\prod_{j\in A_R}
                           \frac{1-d_j}{1-d_j e^{-s\nu_j}}\right).
 \end{split}                                                       \tag{11}
\]
Indeed the squared singular weights of the normalized kernels in each retained Hermite basis are \((1-d_j)d_j^l\). The analogous formulas for \(\Phi\) omit the prefactor \(1-\eta\).

Choose \(s=M/t,\ \Lambda=\nu_0\) in (6). The low term above the trial ground vanishes and \(s\nu_0\ge2a\). The heat fraction for \(J\) is therefore at most \(\sum_{j\in A_R}d_j/(1-e^{-2a})\). For \(L,M\ge1\) the bounded frequency range, the elementary sine bounds and the comparison of \(\cosh v-1\) with \(v^2\) on bounded intervals give \(m\omega_j\ge c_a(L+|j|)\). Thus (10) is at most \(C_a e^{-c'_a(L+R)}\), and the retained fraction is at most \(C_a e^{-c'_a L}\). These constants do not depend on the dimension of the omitted space. In fact the empty observation already gives \(p_{\rm exc}\le\eta\le2\sum_j d_j\) at the same exponential order. In the exact bound (1), moving one mode to the retained list replaces its factor \((1-d_j)/\sqrt{1+d_j^2}\) in the lower bound on \(1-p_{\rm exc}\) by \(1-d_j\). For small \(d_j\) the gain is only \(O(d_j^2)\), and the heat upper estimate need not preserve this gain. Taking \(L\) sufficiently large at fixed \(a>0\) meets (1) with the desired threshold. At fixed \(L\), taking \(a\) down to zero instead makes \(d_0\to1\). If the zero mode is omitted its factor in (10) forces \(\eta\to1\). If it is retained the sum of \(\eta\) and the exact leakage in (11) tends to one. No light-mode control is hidden in this calibration.

### 7. A two-state check on the missing information

Adjoin an independent binary coordinate with uniform reference and kernel \(1+\alpha xy\), \(x,y=\pm1\), \(0<\alpha<1\). Take \(\alpha^m=d\in(0,1)\) fixed. This strictly positive symmetric transfer has ratios \(1,\alpha\). Its square-root row at the opposite slice is
\[
                   H_x(z)=\frac{1+\sqrt d\,xz}{\sqrt{1+d}} .
\]
Forget the sign in \(U\). In a pure sign example the retained input can be the trivial observation. One then has
\[
       \eta=\frac d{1+d}=p_{\rm exc},\qquad
       \|(I-P)J\|^2=\|(I-P)\Phi\|^2=0,\qquad
       K_m=\log\frac{(1+d)^2}{1+d^2}
\]
for the constant retained trial. At \(d=1/2\) the trace cost is \(\log(9/5)\). For a tensor product with any independent retained experiment, the law of \(U\) is unchanged. Its normalized \(\Phi\) gains only a fixed unit factor in the extra \(Z\) coordinate. Its heat and leakage tests are unchanged. The squared norm of \(J\) is multiplied by \(1/(1+d)\), and \(K_m\) increases by the displayed binary cost. Thus a criterion using only the retained trial leakage or heat of \(\Phi\) cannot control total \(K_m\) over the class closed under adjoining these independent invisible signs. This example is a transfer check and makes no assertion of such an independent variable in Wilson theory.

## Not done / not checked

GAP: The full Wilson test needs a compression sufficiently informative for \(H_X\) and a certified retained trial at the same physical inputs. A bound on \(\eta\) uses the actual omitted dynamics. Coarse coordinate choices can lose gauge-invariant or center information. A low-dimensional trial with small energy does not certify that the omitted part is harmless. No occurrence of the finite criterion, continuum construction or physical mass gap is proved.

## Resume here

Choose a specific invariant or root-equivariant observation. Test the loss by (4), the same-length binary experiment or a conditional gradient estimate such as (5). Then apply (6) or (7) on the retained space only. The bounds must hold on arbitrarily fine common meshes at one fixed physical multiplier before invoking the trace threshold.
