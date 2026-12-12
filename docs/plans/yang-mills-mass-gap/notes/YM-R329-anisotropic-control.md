# YM-R329 | A compact Gaussian control with four positive transfers

## Result

There is a translation-invariant nearest-neighbor control with a compact state at each site. Its four species have one weak direction apiece. Together they have all hypercubic symmetries, with the corresponding permutation of the species. All four coordinate transfers are positive operators. All bonds have strictly positive strengths. One choice of coefficients at each mesh is used for every comparison of lengths, including small tori.

Let \(M\) tend to infinity through even integers, \(t=a_0\log M\) for any fixed \(a_0>0\), \(R=\log t\), and \(m=LM\) at each fixed positive integer \(L\). Let \(V=(2m)^3\). Use the same partition convention as in YM-R165,
\[
 K(h,n)=2\log Z(h,2n,2n,2n)-\log Z(2h,2n,2n,2n),
       \qquad K_n=K(n,n).
\]
All subsequent information and heat quantities use the actual equilibrium law on \((m,2m,2m,2m)\). Heat has the ordinary Euclidean gradient energy on all site coordinates, with reflecting boundary. With a mass parameter \(\mu\) and \(A=m\mu\) specified below, the following hold.

* The small tori satisfy \(K_b\asymp\log t\) for \(3\le b\le C_*t^{1/4}\), for any fixed \(C_*>0\). The spatial pressure propagation of YM-R165 applies. Both inputs (L) and (P) of YM-R324 hold on the corresponding scales.
* For the two choices of \(\mu\) in Section 1,
\[
           K_m\sim c_* R A^{3/2} e^{-A},\qquad
                   c_*=6(2/\pi)^{3/2}.                            \tag{1}
\]
One gives \(K_m\to\infty\) at every fixed \(L\). The other gives any prescribed finite limit \(\kappa>0\) at a prescribed fixed multiplier \(L_0\).
* For the equilibrium gradient generator \(\mathcal L\), and every **fixed** \(x>0\),
\[
                       {\rm Tr}\,e^{-x^2 m^2\mathcal L/t}\to1.
                                                                    \tag{2}
\]
In fact Section 7 exhibits different transition scales for the compressed log return and the ensemble capacity in YM-R300. The short scales of its profile cannot be discarded in this control.
* Let \(b\asymp(t/\log t)^{1/4}\) or \(b\asymp t^{1/4}\), let \(a>0\) be any fixed constant, and set \(s=ab^2/t\). Write \(U^0,U^s\) for the full fields at equilibrium stochastic times zero and \(s\), and \(X_0\) for the spatial field at Euclidean time zero in \(U^0\). Then
\[
\begin{aligned}
  K(b,m)&\asymp R(m/b)^3,\\
  I(X_0:U^s)&\asymp\Gamma_{X_0}(s)\asymp R(m/b)^3,\\
  I(U^0:U^s)&\asymp\Gamma_U(s)\asymp R(m/b)^4 .
\end{aligned}                                                      \tag{3}
\]
Here \(\Gamma_Y(s)\) charges mutual information with \(Y\) against \(s\) times the **full** ensemble energy. All logarithms are natural. The constants in (3) may depend on \(a\). Thus even the powers of the logarithms in the density bounds of YM-R324 and YM-R328 at these scales can be attained in this larger class.

## Labels

**conjectured**. Paper construction for independent review. It tests specific consequences of positivity, symmetry, local conditional entropy, the ensemble lift and small-torus pressure. There are no gauge variables. The interaction is quadratic in four real site components, with one relative stiffness \(R^{-2}\) per species, a small on-site mass and an interval constraint. The control does not have the Wilson action, uniform relative stiffness within each species, or the detailed angular expansion of YM-R320. No measurement or formal replay.

## Evidence

### 1. One law on all rectangles

For all sufficiently large \(M\), take either
\[
 \begin{aligned}
       &\mu=(\log R)^\alpha/M,\qquad 1/2<\alpha<1,\\
 \text{or}\quad
       &\mu=\big(\log R+\tfrac32\log\log R+\log(c_*/\kappa)\big)/(L_0M).
 \end{aligned}                                                      \tag{4}
\]
In either case \(A\to\infty,\ A=O_L(\log R)\) and \(A^2/\log R\to\infty\). The coefficients are independent of the running multiplier \(L\) and all four current side lengths. At each site take four real coordinates \(u_{y,i}\in[-D,D]\), \(0\le i\le3\), with Lebesgue measure. We choose the constant \(D>0\) sufficiently large depending on \(a_0\). Define
\[
 c_{ij}=
 \begin{cases}
   R^{-1}&i=j,\\
   1&i\ne j ,
 \end{cases}
 \quad
 {\cal S}(u)=
 \frac{t}{2}\sum_{y,i}
 \left(\mu^2 u_{y,i}^2+
       \sum_{j=0}^3 c_{ij}^2 (u_{y+e_j,i}-u_{y,i})^2\right).
                                                                    \tag{5}
\]
Use the periodic integral of \(e^{-{\cal S}}\) for \(Z\). A constant normalization per site cancels from every \(K\). The four independent species are a direct sum in the quadratic form and a product of probabilities. No averaging over a random choice of axis is used.

Any axis permutation acts also on the index \(i\), so \(Z\) is unchanged under permutation of the periods. Reflection of an axis reverses its bonds. In every transfer direction the kernel is a strictly positive continuous Gaussian convolution kernel on the slice, restricted to the box, multiplied on both sides by the same positive half weight for the remaining terms in (5). The convolution on the whole Euclidean space factors as two half convolutions by the Gaussian integral, with a scalar normalization. Extending by zero from the box proves positivity, and the half convolution from the weighted box into the whole space is Hilbert–Schmidt. Thus each transfer is positive trace class, with periodic integrals equal to traces of powers. This includes period one by integrating the squared norm of the half-convolution rows.

For fixed transverse sides, \(\log Z_j\) is convex in the integer length \(j\) by Cauchy on the nonnegative eigenvalues. Also \((\log Z_j)/j\) decreases by monotonicity of sequence norms. Here and below decreasing allows equality. Thus the proof of YM-R165 (1) gives
\[
                  0\le K(h,n)\le(2n/d-1)^3 K_d,
                         \qquad n,h\ge d\ge1.                       \tag{6}
\]
Indeed with two lengths fixed, put \(F(l)=\log Z(l,d,\ldots)\) and \(G(l)=\log Z(l,2d,\ldots)\). Then \(F(2d)=G(d)\), \(dF(2n)\le nG(d)\), and
\(d(G(2n)-G(2d))\ge2(n-d)(G(2d)-G(d))\). Subtract to get the factor \(2n/d-1\) for one axis in \(2F(2n)-G(2n)\). Repeat for the other two axes. Convex increments imply that \(2\log Z_h-\log Z_{2h}\) decreases with \(h\).

This symmetry is stronger than acting on the three spatial axes alone. For a single species the weak direction breaks axis interchange. Also a different idea for regulating the spatial zero mode, a fixed planar rotation \(Q\) in bonds proportional to \(|u'-Qu|^2\), would generally give a nonsymmetric transfer in that direction since \(u'\cdot Qu\ne u\cdot Qu'\) when \(Q\ne Q^T\). The interval constraint on the fields in (5) avoids this problem.

### 2. Removing the small-box zero-mode divergence

For one species write \(\gamma\) for the unbounded centered Gaussian given by (5), and \(p_h\) for its probability of the product box at time length \(h\), with the spatial side \(2n\) understood. The actual measure \(\eta\) is \(\gamma\) conditioned on this box. The contribution to \(K(h,n)\) is
\[
          K^\gamma(h,n)+2\log p_h-\log p_{2h}.
\]
Take axis zero as time and put \(\sigma=c_{i0}\). On the spatial torus use a real orthonormal eigenbasis of the difference operators' quadratic forms. Index its eigenvalues with multiplicities by the Fourier grid \(k\in(\mathbb Z/(2n))^3\), using centered representatives. Put
\[
 \nu_k^2=\mu^2+4\sum_{j=1}^3 c_{ij}^2\sin^2(\pi k_j/(2n)),
        \qquad v_k=2\operatorname{arsinh}(\nu_k/(2\sigma)).
\]
Counting each grid point once is correct for a real scalar. The two conjugate frequencies of a nonreal pair give a real cosine and sine. The time determinant after removing the factor \(t\sigma^2\) in each coordinate is
\[
          \prod_{q=0}^{h-1}
          \left((\nu_k/\sigma)^2+4\sin^2(\pi q/h)\right)
                        =4\sinh^2(hv_k/2),
\]
by writing each factor as \(e^{v_k}|1-e^{-v_k+2\pi i q/h}|^2\). Gaussian integration gives
\[
             K^\gamma(h,n)=\sum_k\log\coth(hv_k/2).                 \tag{7}
\]

First let \(h=b,\,n=b,\ 3\le b\le C_* t^{1/4}\). For \(k\ne0\), \(bv_k\ge c\sum_{j=1}^3 c_{ij}|k_j|\) because \(\nu_k\) is bounded and \(\sigma\le1\). Expand
\[
        \log\coth(y/2)=2\sum_{\ell\ge1,\ \ell\ {\rm odd}}
                                     e^{-\ell y}/\ell .
\]
For each \(\ell\), the sum over the nonzero grid is at most
\(\prod_{j=1}^3(1+C/(\ell c_{ij}))-1\) by geometric summation. There is at most one factor \(R\) in each expanded term. The remaining sum over \(\ell\) converges, giving a total between zero and \(CR\) for these frequencies. The zero term is \(\log(2\sigma/(b\mu))+o(1)\), which on its own is of order \(\log M\).

For time length \(h=b\) or \(2b\) write \(W=h(2b)^3\). The average over all space and time sites of the unbounded field is a Gaussian of variance \(1/(t\mu^2W)\) independent of its mean-zero part. The variance of each coordinate of that part is at most \(C R^2 b^2/t\) by its smallest precision eigenvalue. This upper bound and the Gaussian union bound over \(W=O(t)\) give probability tending to one that every centered coordinate has magnitude at most \(D/2\). The product-box event requires the average to have magnitude at most \(D\). A sufficient event is the preceding centered-coordinate bound and an average of magnitude at most \(D/2\). Since \(\mu\sqrt{tW}\to0\), we obtain uniformly
\[
                          p_h\asymp \mu\sqrt{tW}.
\]
Consequently the zero term in (7) **plus** \(2\log p_b-\log p_{2b}\) equals \(\log(\sigma b\sqrt t)+O(1)\). It lies between \(cR\) and \(CR\) for large \(t\), even for \(\sigma=1/R\). This proves the two-sided cold bound. The box constraint is essential for this comparison.

Let \(T\) denote the compact time transfer at the physical spatial size, \(\lambda=\|T\|_{\rm op}\), \(z_j=\log{\rm Tr}(T/\lambda)^j\). Positivity gives \(0\le z_{2j}\le z_j\) and \(K(j,m)=2z_j-z_{2j}\). By (6) at \(d=j\),
\[
                    z_j\le K(j,m)\le C R(m/j)^3
              \qquad(3\le j\le C_* t^{1/4},\ j\le m).              \tag{8}
\]
This is the pressure input in YM-R324.

### 3. The same field on a physical spatial torus

For \(n=m\), time length \(h=m,2m\), and also for \(h=b,2b\) at the scales of (3), every unbounded point variance is at most \(C/t\), with an absolute constant at sufficiently fine meshes. To see this for \(h=m,2m\), drop the weak direction. The remaining three-dimensional frequency average is bounded after multiplication by \(t\), since
\[
       \frac C{m^3}\sum_{|k_j|\le 2m}
         (\mu^2+c|k|^2/m^2)^{-1}\le C(1+1/(m^3\mu^2))\le C.
\]
Use shells with \(O(j^2)\) points at radius \(j\ge1\). The argument works at arbitrary \(h\) if the time direction is weak.

For a weak spatial direction and \(h=b,2b\), the zero temporal frequency costs at most \(CR^2/h\) by replacing all spatial speeds by \(1/R\) in the preceding bound. For a nonzero centered temporal index \(q\), drop the weak spatial direction. Summing the two strong spatial indices gives at most \(C(1+\log(h/|q|))\) before averaging over \(q\). Indeed the zero spatial point costs \(C(h/(m|q|))^2\), and shells of radii \(j\ge1\) cost \(Cj/((m|q|/h)^2+j^2)\). The \(q\)-average is bounded and \(b\gg R^2\). This proves the assertion in all cases.

Choose \(D\) so large that the Gaussian tail \(2e^{-D^2t/(2C)}\) times the number of coordinates in any of these boxes is \(O_L(M^{-10})\). This is possible at every fixed \(L\) with one \(D\). In particular for the full four-species physical law
\[
          \eta=\gamma(\,\cdot\mid\mathcal B),\qquad
          D_{\rm KL}(\eta\Vert\gamma)=-\log\gamma(\mathcal B)
                                      =O_L(M^{-10}),               \tag{9}
\]
where \(\mathcal B\) is the product box and \(\gamma\) now includes all species. The errors in using (7) instead of the compact partition ratios are of the same order.

For the lower bound on \(K(b,m)\), take a weak spatial direction, say \(i=3\). The range \(|k_1|,|k_2|\le m/b,\ |k_3|\le Rm/b\) has \(\gtrsim R(m/b)^3\) points and \(bv_k\le C\). Each summand in (7) is bounded below by a positive constant. Together with (8) this proves the first line of (3).

For \(K_m\), again take \(i=3\) and put \(w_k=(k_1,k_2,k_3/R)\), \(y_k=w_k/\sqrt A\). On each bounded \(y\)-range, uniformly,
\[
                 m v_k=A+\tfrac{\pi^2}{2}|y_k|^2+o(1).
\]
Indeed \(m^2\nu_k^2=A^2+\pi^2 A |y_k|^2+O(R^2A^2/m^2)\) there, and \(m(v_k-\nu_k)=O(m\nu_k^3)=o(1)\). At all centered indices,
\[
      m(v_k-v_0)\ge c\,m(\nu_k-\mu)
         \ge c\min\{|w_k|^2/A,\ |w_k|\}.
\]
Use the derivative of \(2\operatorname{arsinh}(z/2)\) on a bounded interval, the sine lower bound and the difference of square roots. When \(|y_k|\ge1\) this is at least \(c|y_k|\). Thus a Riemann sum with cell volume \(1/(R A^{3/2})\) gives
\[
       \sum_k e^{-mv_k}\sim
            R A^{3/2}e^{-A}
             \int_{\mathbb R^3} e^{-\pi^2 |y|^2/2}dy
             =(2/\pi)^{3/2} R A^{3/2}e^{-A}.
\]
The exponential majorant bounds the sum outside every large ball by its tail integral with a bounded enlargement of the cells. All three spatially weak species have this asymptotic. For the time-weak species, increasing \(\sigma\) to one gives an upper bound on (7). The same sum with all three spatial speeds one is \(O(A^{3/2}e^{-A})\). Every \(mv_k\) tends uniformly to infinity, so \(\log\coth(mv_k/2)=2 e^{-mv_k}(1+o(1))\). The error from (9) is negligible relative to these orders. This proves (1). The first choice in (4) has \(A=L(\log R)^\alpha=o(\log R)\). The second gives the limit \(\kappa\) at \(L_0\), divergence for \(L<L_0\) and convergence to zero for \(L>L_0\).

### 4. Conditional entropy and the unpinned heat

For a finite label \(B\) take positive priors \(\pi_i\), smooth positive field likelihoods \(f_i\) relative to the equilibrium probability \(\eta\), with \(\int f_i d\eta=1\) and \(\sum_i\pi_i f_i=1\) pointwise. The energy on a coordinate list \(J\) and the information cost for observation \(Y\) are
\[
       E_J=\sum_i\pi_i\int |d_J\sqrt{f_i}|^2d\eta,\qquad
       \Gamma_Y(s)=\sup_B\{ I(B:Y)-s E_U\}.
\]
Here \(U\) denotes the entire equilibrium configuration. We first prove an entropy and spectral comparison that also applies after fixing slab endpoints.

**Contraction for a Gaussian restricted to a box.** Let \(\gamma_Q\) be any nondegenerate Gaussian with precision \(Q\) and arbitrary mean, and \(\eta_Q\) its restriction to a bounded product box of positive volume, normalized to probability. There is a 1-Lipschitz map sending \(\gamma_Q\) to \(\eta_Q\) in the original Euclidean metric. We include a proof since fixed but arbitrarily large condition numbers occur here.

Center the Gaussian by translation and let \(f\) be the indicator of the translated box divided by its Gaussian probability. Let \(f_s\) be its ordinary Ornstein–Uhlenbeck evolution with drift \(-Qx\) and diffusion coefficient \(\sqrt2\). At \(s>0\) this is the integral of \(f\) against a Gaussian with mean \(e^{-sQ}x\) and covariance \(Q^{-1}(1-e^{-2sQ})\). It is positive, smooth and log-concave. In fact the integrand restricted to the box is jointly log-concave. To see preservation on integrating one variable, take the two positive slices \(g_0,g_1\) on their common interval with integrals \(M_0,M_1\). The increasing quantile map \(T_*\) between their normalizations satisfies \(g_1(T_*)T_*'=g_0 M_1/M_0\). For \(0<r<1\) change variables by \((1-r)y+rT_*(y)\) on the intermediate slice. Its Jacobian is at least \((T_*')^r\). Joint log-concavity gives the integrated lower bound \(M_0^{1-r}M_1^r\). Repeat in each variable.

The vector field \(-\nabla\log f_s\) is monotone. It is globally Lipschitz uniformly on any fixed \(0<\epsilon\le s\le T_0<\infty\) at fixed size. Indeed differentiating the Gaussian integral twice expresses the Hessian of the log as a fixed matrix plus a linear transform of a covariance on the bounded box. The continuity equation
\[
          \partial_s(f_s\gamma_Q)
                     =\operatorname{div}(\gamma_Q\nabla f_s)
\]
shows that the flow from \(\epsilon\) to \(T_0\) carries \(f_\epsilon\gamma_Q\) to \(f_{T_0}\gamma_Q\), by the change of variables along the Lipschitz characteristics. Distances increase along the flow by monotonicity, so the inverse is a contraction. As \(\epsilon\downarrow0\) and \(T_0\to\infty\) the two probabilities converge in total variation to \(\eta_Q\) and \(\gamma_Q\), respectively, by the Gaussian formula and bounded convergence. The inverse maps have uniformly bounded value at zero by tightness of both probabilities and the contraction property. Indeed fixed balls of probability greater than \(3/4\) at each end give a point in the first mapped into the second. Local uniform subsequential convergence now gives the claimed contraction, with the pushforward identity by tightness.

Composition with this map preserves \(L^2\) norms, entropies and exact ensemble constraints and decreases gradient energies. This follows first for smooth functions by almost everywhere differentiability of Lipschitz maps, then by approximation in the form norm. The box form is the full Neumann form since smooth restrictions are dense on a rectangle with smooth weight bounded above and below at fixed size. Consequently the min-max principle gives termwise lower bounds on the Neumann eigenvalues by the Gaussian eigenvalues, with multiplicities. The unbounded Gaussian eigenvalues are all \(\sum_j n_j q_j\), \(n_j\ge0\) integers, with \(q_j\) the eigenvalues of \(Q\). Diagonalize the precision and use the one-dimensional Hermite polynomials. Equivalently each polynomial degree gives its leading eigenvalue by the triangular action of the generator, and orthogonalization diagonalizes it by symmetry. Polynomials are dense by expanding the exponential transform of an orthogonal \(L^2\) function against the Gaussian and using Fourier uniqueness. Thus, with \(g(v)=-\log(1-e^{-v})\),
\[
         \log{\rm Tr}\,e^{-s\mathcal L_{\eta_Q}}
                                  \le \sum_j g(sq_j).              \tag{10}
\]

**A companion entropy estimate.** We have
\[
 \begin{aligned}
      I(B:U)&\le s E_U+C\sum_j g(sq_j),\\
      I(B:U)&\le (2/\min_j q_j)\, E_U .
 \end{aligned}                                                      \tag{11}
\]
It suffices to work for the unbounded Gaussian by pulling back the ensemble. For the second bound, the Gaussian semigroup \(P_s\) satisfies
\[
     |\nabla P_s f|^2/(P_s f)
          \le e^{-2s\min q_j}\,P_s(|\nabla f|^2/f)
\]
by the Gaussian formula and weighted Cauchy. Entropy decreases at the integral of the left side by integration by parts and tends to zero for normalized bounded likelihoods by the formula. Integration in \(s\) proves the second bound. Smooth approximation and addition of a small positive constant before normalization justify the calculation for bounded likelihoods of finite square-root energy.

For the first bound reveal the independent real normal coordinates one at a time. Each charge is at most \(I(B:U_j\mid U_{\ne j})\) by independence, adding all other coordinates to the label. For \(sq_j\ge2\) the second inequality in dimension one pays this charge with \(s E_j\). For \(sq_j<2\), standardize the coordinate and divide each \([k,k+1)\), \(k\in\mathbb Z\), into
\[
                      \left\lceil C_0(1+|k|)/\sqrt{sq_j}\right\rceil
\]
equal intervals. The entropy of the interval index is at most \(C+\log_+(1/(sq_j))\le C' g(sq_j)\), using the bounded entropy of the integer part of a standard normal and its finite first moment. The latter entropy bound follows by comparison with probabilities proportional to \(e^{-|k|}\). On each interval the log density has bounded oscillation and length in the original metric at most \(\sqrt s/C_0\).

For the uniform probability on an interval of length \(l\) the square-root entropy coefficient is at most \(9l^2\). Indeed a nonnegative \(u\) of mean square one is within \(d=l(\mathbb E|u'|^2)^{1/2}\) of one. For \(d<1\), \({\rm Ent}\,u^2\le\mathbb E(u^2-1)^2\le9d^2\), and otherwise \({\rm Ent}\,u^2\le2\log(1+d)\le2d^2\). A change of log density of bounded oscillation increases the coefficient by at most the exponential of the oscillation, by using the entropy formula as the infimum of the integral of \(f\log(f/c)-f+c\) over \(c>0\). Thus a sufficiently large \(C_0\) pays the remaining conditional charge by \(s E_j\). In all these conditionings the updated priors multiply by conditional means of the likelihoods, exactly canceling their square-root energy normalizations. Summing proves (11).

### 5. Applying the conditional and full estimates

For an open time slab of length \(2h\), \(1\le h\le m/4\), let \(J\) contain the \(2h-1\) interior spatial fields. Fixing the exterior gives a Gaussian with a possibly nonzero mean restricted to the box. Its precision eigenvalues in species \(i\) are
\[
       t\left(\nu_k^2+4c_{i0}^2\sin^2(\pi j/(4h))\right),
                         \qquad 1\le j\le 2h-1
\]
by the Dirichlet sine basis. This list is independent of the fixed values. At \(s=h^2/t\), expand \(g(y)=\sum_{\ell\ge1} e^{-\ell y}/\ell\). The sum in (11) for this species is at most
\[
    C\sum_{\ell\ge1}\frac1\ell
       \frac{1}{c_{i0}\sqrt\ell}
         \prod_{r=1}^3\left(1+\frac{C m}{h c_{ir}\sqrt\ell}\right)
                          \le C R(m/h)^3 .
\]
For each positive index use \(\sum_{j\ge1}e^{-v^2 j^2}\le C/v\) by the integral test. The missing zero time frequency provides summability even when time itself is weak, with a single total factor \(R\) across all directions. Integrating the conditional (11) over the exterior gives
\[
          I(B:U_J\mid U_{\ne J})
                 \le (h^2/t) E_J+C R(m/h)^3.                       \tag{12}
\]
The means again cancel in the averaged energies. This is the analog of (L) in YM-R324. There are no auxiliary temporal links.

For the full physical law the temporal eigenvalues are periodic with \(4\sin^2(\pi j/m)\) in place of the Dirichlet term, now including \(j=0\). At \(s=ab^2/t\) the corresponding sum in (10)–(11) is at most
\[
  C\sum_{\ell\ge1}\frac{e^{-a\ell b^2\mu^2}}\ell
     \prod_{j=0}^3\left(1+\frac{C_a m}{b c_{ij}\sqrt\ell}\right)
                         \le C_a R(m/b)^4 .                        \tag{13}
\]
The constant term of the product costs at most \(C_a(1+\log(m/b))\) since \(m\mu\ge1\). Every other term sums absolutely even after discarding the mass. This proves the full capacity upper bound in (3). At \(s=x^2 m^2/t\) the same argument gives, for each fixed \(x>0\),
\[
        \log{\rm Tr}\,e^{-s\mathcal L}\le C_x R e^{-x^2 A^2}.
\]
By (4) this proves (2). We will also use the uniform bound
\[
     \log{\rm Tr}\,e^{-s\mathcal L}
         \le C R (1+1/x)^4 e^{-x^2 A^2}
                 \quad\text{if }s=x^2m^2/t,\quad x^2A^2\ge1.       \tag{14}
\]
Here sum the geometric mass factor after replacing all \(\sqrt\ell\) in the product by one.

We give the cap argument explicitly. Take \(3\le h\le C_*t^{1/4}\), \(m\ge4h\), \(J\) the slab centered at zero, \(\mathcal C=(X_{-h},X_h)\). Let \(\widehat T=T/\lambda\) and define
\[
        C_j=\mathbb E\log
               \frac{\widehat T^j(X_0,X_j)}
                    {\widehat T^m(X_0,X_0)},\qquad 1\le j<m .
\]
Here kernels use Lebesgue measure. We have \(0\le C_j\le z_j-z_m\). For the lower bound compare the actual conditional law of \(X_j\) given \(X_0\) with the transition
\(\widehat T^{m-j}(x,y)\phi(y)/\phi(x)\), where \(\phi\) is the positive top eigenfunction. This exists by compact self-adjointness, taking absolute value in the maximizing quadratic form and using the strictly positive kernel. The mean log ratio equals \(C_j\) since the one-time marginals agree. The upper bound follows by the positive kernel Cauchy inequality applied to \(\widehat T^j\), stationarity and Jensen under the diagonal marginal \(e^{-z_m}\widehat T^m(x,x)\,dx\). The Cauchy inequality follows from positivity of the operator by approximation of point masses, using continuity. The three-time ring density gives exactly
\[
                  I(X_0:\mathcal C)=z_m+2C_h-C_{2h}\le 2 z_h .
\]
Indeed dividing the three-time density by the cap density leaves the two \(h\)-step kernels divided by a \(2h\)-step kernel. Division by the marginal \(e^{-z_m}\widehat T^m(x,x)\) adds the term \(z_m\). Averaging the remaining log kernels gives \(2C_h-C_{2h}\). The open slab is conditionally independent of the remaining exterior given the caps. Adding that exterior to the label conditional on the caps, and using (8) and (12), gives
\[
          I(B:X_0)\le I(X_0:\mathcal C)+I(B:U_J\mid U_{\ne J})
                        \le C R(m/h)^3+(h^2/t)E_J .                \tag{15}
\]
Choosing \(h=\lfloor\min(1,\sqrt a)b\rfloor\) proves the upper bound on \(\Gamma_{X_0}\) in (3) for large meshes.

For heat, write \(P_s=e^{-s\mathcal L}\) under the compact law, \(F(s)=I(U^0:U^s)\) and \(J_0(s)=I(X_0:U^s)\). The Neumann form is conservative and Markov. It gives a symmetric joint density \(k_s\) relative to \(\eta\otimes\eta\) since (10) makes \(P_s\) Hilbert–Schmidt. By Jensen,
\[
             F(s)\le\log\iint k_s^2\,d\eta d\eta
                         =\log {\rm Tr}\,P_{2s}.
\]
This and (13) give the full heat upper bound.

To localize the bound, let \(B\) be a finite partition reading of \(U^r\) at variable stochastic time \(r\), with an optional independent replacement by a fresh label from its marginal with probability \(\delta>0\). Use partitions carried to themselves up to relabeling by Euclidean time translations. They can increase to generate the whole state by joining all translates of each successive refinement. At the initial configuration the likelihoods are
\[
              f_i(r)=(1-\delta)P_r{\bf1}_{B=i}/\pi_i+\delta ,
\]
where the indicator refers to the partition cell. For \(D_B(r)=I(B:U^0)\), differentiation in \(L^2\) and the gradient form give \(D_B'(r)=-4E_U(r)\) for \(r>0\). The likelihoods are bounded above and bounded away from zero, so the log is an admissible form test. The inequalities through (15) extend to these bounded form likelihoods. For example approximate by smooth functions in the form norm, smoothly clip to a slightly larger positive bounded range and divide by their pointwise prior-weighted sum, then use the actual priors of this approximating channel. This preserves the barycenter and converges in energy and information. The translation symmetry of this ensemble gives
\(E_J(r)=(2b-1)E_U(r)/m\) for \(h=b\).

Average (15) over \(r\in[s/2,s]\), and bound the energy integral by \(F(s/2)/4\) before removing \(\delta\) and refining the partitions. Bounded convergence for each finite partition and monotone convergence under refinement give the analogous inequality for the average of \(J_0(r)\). This function decreases by data processing. Hence
\[
           J_0(s)\le C R(m/b)^3+C\frac{b^3}{tms} F(s/2)
                              \le C_a R(m/b)^3 .
\]
This completes all upper bounds in (3). The use of all translates in the finite partitions avoids any need for a pointwise estimate on the entropy derivative of the full transition kernel.

### 6. Matching lower bounds on the density scales

We will use finite bits with conditional means \(b_i(U)\) of magnitude at most \(1/2\), drawn independently given the initial full field. Each \(b_i\) is odd and depends on a separate independent Gaussian mode or spatial-mode history under the unbounded law. Hence the bits are independent fair signs under that law. Under \(\eta\) their joint divergence to independent fair signs is at most the bound in (9), by data processing. With \(B\) their list and \(Y\) any observation conditionally independent of the drawing given \(U\),
\[
 \begin{aligned}
       I(B:Y)&\ge \tfrac12\sum_i
                  \|\mathbb E_\eta[b_i(U)\mid Y]\|_2^2-o(1),\\
       E_U&=\tfrac14\sum_i\mathbb E_\eta
                   \frac{|db_i|^2}{1-b_i^2}
                      \le \tfrac13\sum_i\mathbb E_\eta|db_i|^2 .
 \end{aligned}                                                       \tag{16}
\]
Indeed the entropy of the bits is at least their number times \(\log2\) less \(o(1)\), and their conditional entropy is at most the sum of the individual conditional entropies. The fair-sign entropy deficit at mean \(z\) is at least \(z^2/2\) by two derivatives. For the second line differentiate the conditional product probabilities. The mean score of each bit is zero given \(U\), removing cross terms. The actual priors divide out of the energy. All the resulting likelihoods are strictly positive and smooth.

Fix a small constant \(d>0\) depending on \(a\). Use one spatially weak species \(i=3\), and the shell
\[
        |k_1|\le d m/b,\qquad
        d m/(2b)\le |k_2|\le d m/b,\qquad |k_3|\le dRm/b .
\]
For sufficiently large \(M\) it has \(\asymp_d R(m/b)^3\) real modes with \(\nu=\nu_k\asymp d/b\), \(m\nu\to\infty\). Let \(s_j\) denote one mode's spatial coordinate at time \(j\). Put
\[
     l=\lfloor1/(4\nu)\rfloor,\qquad X=\sqrt{t\nu}\,s_0,\qquad
             Y=\frac{\sqrt{t\nu}}l\sum_{j=0}^{l-1}s_j .
\]
Under the Gaussian law the covariance of \(s_0,s_j\) for \(0\le j\le m\) is
\[
        \frac{e^{-jv}+e^{-(m-j)v}}
             {2t\sinh v(1-e^{-mv})},\qquad v=2\operatorname{arsinh}(\nu/2).
                                                                    \tag{17}
\]
This is checked by applying the cyclic precision with \(2+\nu^2=2\cosh v\). The shell gives \({\rm Var}(X),{\rm Var}(Y)\le2/3\) and \({\rm Cov}(X,Y)\ge1/3\) eventually. The variance of \(X\) tends to \(1/2\), and the smallest scaled covariance with an individual time in the average is at least \(e^{-1/4}/2-o(1)\). Therefore
\[
     \mathbb E_\gamma(\sin X\sin Y)
               =e^{-({\rm Var}(X)+{\rm Var}(Y))/2}
                                 \sinh({\rm Cov}(X,Y))>1/8.
\]
The lower bound \(1/8\) continues to hold for \(\eta\) by (9) and the strict uniform margin. Also
\[
                         |dY|^2=t\nu/l\le5t\nu^2 .
\]
For the capacity use \(b_i=\sin Y/2\) per mode in (16), testing the conditional expectation against the observable \(\sin X\) of the initial slice. The first line gives at least \(1/512\) per mode before the total \(o(1)\) correction. The energy cost times \(s=ab^2/t\) is at most \(C a d^2\) per mode. Choose \(d\) sufficiently small.

For \(J_0(s)\) draw the bits with \(b_i=\sin X/2\), now from the initial slice. Predict using \(\sin Y\) at stochastic time \(s\). For any form test \(f\),
\[
               \|(P_s-1)f\|_2^2\le s\int|df|^2d\eta
\]
by the spectral theorem. Hence
\(\langle\sin X,P_s\sin Y\rangle_\eta\ge1/8-C\sqrt a\,d\).
Decrease \(d\) if needed. The first line of (16) with data processing gives the desired lower bound for \(J_0\).

For \(F\) and \(\Gamma_U\) use the same shell and additionally the real temporal modes with \(|q|\le d m/b\). This gives \(\asymp_d R(m/b)^4\) independent Gaussian coordinates with precision \(\lambda'\le Ctd^2/b^2\). Use \(X=Y\) equal to each coordinate standardized by \(\sqrt{\lambda'}\). The Gaussian expectation of \(\sin^2 X\) is \((1-e^{-2})/2\), and \(|dX|^2=\lambda'\). The two preceding estimates with these replacements prove the full lower bounds, completing (3).

### 7. Where pointwise return convergence fails to suffice

Write \(\rho\) for the marginal of \(X_0\), and \(\eta_z\) for the conditional field at \(X_0=z\). Define the log diagonal at \(\theta>0\) by
\[
        H(\theta)=\int\log
            \left\|\int k_{\theta/2}(u,\cdot)\,d\eta_z(u)
                                \right\|_{L^2(\eta)}^2d\rho(z).
\]
Conditional Jensen gives
\[
           J_0(\theta/2)\le H(\theta)
                               \le\log{\rm Tr}\,P_{\theta}.         \tag{18}
\]
Indeed the first inequality compares a probability density's entropy with the log of its squared norm. The second applies Jensen to the log and contracts the averaged row in \(L^2\).

For \(x>0\) possibly varying with \(M\), put \(\theta=x^2m^2/t\). At fixed \(L\) and any fixed \(0<\epsilon<1\) we claim
\[
 \begin{aligned}
   x^2 A^2\ge(1+\epsilon)\log R &\ \Longrightarrow\
                                       {\rm Tr}\,P_\theta\to1,\\
   x^2 A^2\le(1-\epsilon)\log R &\ \Longrightarrow\ H(\theta)\to\infty,\\
   x^2 A^2\ge2 &\ \Longrightarrow\ \Gamma_{X_0}(\theta)=0,\\
   x^2 A^2\le c_1^2 &\ \Longrightarrow\
                         \Gamma_{X_0}(\theta)\ge c_2 R A^3
                            \quad\text{for sufficiently large }M.
 \end{aligned}                                                      \tag{19}
\]
Here \(c_1,c_2>0\) are fixed. The first line follows from (14), since under this hypothesis \(1/x\) is at most a fixed power of \(\log R\) times a constant. The third uses (11) with minimum precision \(t\mu^2\). For the last line take the spatial shell
\[
       |k_1|\le A,\quad A/2\le |k_2|\le A,\quad |k_3|\le RA
\]
of species three. Now \(\nu\asymp\mu\), \(\nu\to0\) and \(m\nu\to\infty\). Use (16)–(17) with \(b_i=\sin Y/2\). The energy cost per sign is at most \(C x^2 A^2\). A sufficiently small \(c_1\) proves the bound.

For the second line use instead the \(\asymp R\) real modes with \(k_1=k_2=0,\ |k_3|\le R\) in the same species. They satisfy \(\nu^2/\mu^2=1+O(1/A^2)\). Retain \(X=\sqrt{t\nu}\,s_0\) for each such mode and let
\[
               \psi=\sqrt{t\nu^2/m}\sum_{j=0}^{m-1}s_j .
\]
This is a standardized time-constant mode under \(\gamma\). It has zero mean under both laws. Under \(\gamma\),
\[
       \mathbb E_\gamma[X\psi]=(m\nu)^{-1/2},\qquad
       \mathbb E_\gamma[\sin X\,\psi]
                  =e^{-{\rm Var}_\gamma(X)/2}(m\nu)^{-1/2}.
\]
The first identity uses that the constant time eigenvector has precision \(t\nu^2\), and the second follows by Gaussian integration. The second expression is at least \(c/\sqrt A\). By Cauchy, (9) and bounded Gaussian fourth moments of \(\psi\), the two expectations and \(\mathbb E_\gamma\psi^2=1\) change by \(O_L(M^{-5})\) under \(\eta\).

The form energy of \(\psi\) is exactly \(t\nu^2\) on the box. By contraction the nonconstant Neumann spectrum lies above or at \(t\mu^2\). Thus for fixed \(\delta>0\), with \(P_{\rm hi}\) the spectral projection above \((1+\delta)t\mu^2\),
\[
       \delta\,\|P_{\rm hi}\psi\|_2^2
           \le \frac{\int|d\psi|^2d\eta}{t\mu^2}
                    -\|\psi\|_2^2=O(A^{-2}).
\]
Only form energy is used. The linear function need not satisfy a Neumann derivative condition. Subtracting the high projection from the preceding covariance, we obtain
\(\|(1-P_{\rm hi})\sin X\|_2\ge c'/\sqrt A\) eventually at each fixed \(\delta\). Accordingly
\[
              \|P_{\theta/2}\sin X\|_2^2
                  \ge \frac{c''}{A}e^{-(1+\delta)x^2 A^2}.
\]
Use (16) with signs of conditional mean \(\sin X/2\) drawn from the initial slice. Their conditional means given \(U^{\theta/2}\) are \(P_{\theta/2}\sin X/2\) by reversibility. Equations (16) and (18) give
\[
              H(\theta)\ge c\,\frac{R}{A}e^{-(1+\delta)x^2A^2}-o(1).
\]
Choose \(\delta\) with \((1+\delta)(1-\epsilon)<1\) to prove the remaining line of (19).

In particular with \(h_0=1/160,\ J_*=\lceil4\log_{3/2} m\rceil\) from YM-R301,
\[
    \frac1{h_0}\int_{h_0/J_*}^{h_0}
       \log(1+\Gamma_{X_0}(x^2 m^2/t))\,dx
                \ge \frac{c_1}{2h_0 A}\log(1+c_2 R A^3)             \tag{20}
\]
eventually, by using \(c_1/(2A)\le x\le c_1/A\). The lower bound diverges for the first choice in (4), and has positive lower limit at every fixed \(L\) for the second choice. The latter statement is compatible with convergence at some multipliers since the profile test is sufficient and the lower bound can decrease with \(L\).

### 8. Which transfer and observation arguments survive

For clarity, the Gaussian cut in YM-R300 is compatible with (5) despite the interval restriction and the extra species. Let \(C\) multiply each spatial coordinate of species \(i\) by \(c_{i0}\). At an interior center \(j\) put
\[
     V_j=(C X_j,C X_j),\qquad
     W_j=(C X_{j-1},C X_{j+1}),\qquad
     Z_{j,u}=\sqrt t\,(e^u V_j+e^{-u} W_j)+G
\]
with a fresh standard normal \(G\). The incident density is \(\exp(t V_j\cdot W_j)\) times separate factors of the center and exterior. This includes the kinetic squares on individual ends and the interval restrictions. The Gaussian likelihood given \(Z_{j,u}\) cancels the entire cross term, so the two banks become independent at fixed output under the original law. Since \(\|C\|\le1\), both sums over centers of squared differential norms of \(V_j,W_j\), evaluated at a common variation, are separately at most twice its squared norm. The same factorization holds after integrating exterior time slices that interact only outside the three-slice center.

At \(u=0\) the signal has squared norm at most \(32tD^2 V\) in dimension \(8V\). Comparing the conditional normal to a centered normal of covariance \((1+4tD^2)I\) bounds \(I(U:Z_{0,0})\) by \(4V\log(1+4tD^2)\). By separation this also bounds \(I(X_0:X_1)\), so the starting estimate \(12V\log(1+t)\) holds eventually.

Thus the compact Gaussian observation, gradient and transfer assumptions used in the ensemble recurrence of YM-R300 hold with trivial gauge symmetry. The likelihood optimizations there concern arbitrary finite priors and bounded observations blurred by a fresh Gaussian. All signals are bounded at fixed size here, and the resulting smooth logits extend to the edge of the box. The form domain used to charge their gradients imposes no boundary derivative restriction. The comparisons in (1)–(20) were obtained directly, without assuming the recurrence. The control preserves time translation at fixed mesh, all four transfer directions and the axis permutations needed in (6). The Wilson angular partition formula and an interpretation as physical gauge sectors are outside this example.

## Not done / not checked

GAP: The examples have additional independent components, a hard interval and a tunable small mass. The ratio of weak to strong bond coefficients goes to zero. They say nothing decisive about a Wilson-specific cancellation or a lower bound using uniform coupling of the physical sectors. The conclusions exclude an inference from the listed structural and information estimates alone. There is no mass-gap conclusion.

## Resume here

Check the cancellation of the zero term in Section 2 against the unchanged bare parameters in Section 3. Verify the contraction direction in Section 4, the temporal Dirichlet sum in Section 5 and the separation of the form domain from the operator domain in Section 7. A stronger physical argument would have to use information absent from the four-species family.
