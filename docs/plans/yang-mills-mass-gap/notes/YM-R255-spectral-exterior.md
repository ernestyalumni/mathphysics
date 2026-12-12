# YM-R255 | A single marginal resolvent for the time-averaged transfer feature

## Result

The one-frequency estimate of YM-R254 has a version with one variational problem on the interacting exterior. It is for a specified bounded observable at a specified time. It requires neither an entropy inequality nor a spectral estimate for all scalar tests. After integrating the blocks, both the conditional derivative and the conditional energy loss enter the bound. A sufficient dual test permits arbitrary vector fields with square-integrable weighted divergence, including approximations to a solution of a Poisson equation.

Use the projected \(SU(2)\) transfer of YM-R254, original periodic Wilson probability \(\mu\), time \(m=2r\) even, spatial sides \(2m\), and coupling \(t>0\). Write \(\mathbb P_j\) for the slice law of the ring of period \(j\) and \(S_j={\rm Tr}(T/\lambda_0)^j\) at this same spatial size. For an invariant measurable set \(E\) with \(\mathbb P_m(E)\ge127/128\) set
\[
 Q_E=\frac{S_r}{S_m}\mathbb P_r(E),\qquad
 h(y)\cdot h(v)=\frac{T^r(y,v)}{\sqrt{T^r(y,y)T^r(v,v)}},\qquad
             f_j=\mathbf1_E(Y_j)h(Y_j)-\mathbb E_\mu[\mathbf1_E(Y_j)h(Y_j)] .
\]
Here \(h\) is the unit Gram feature in a separable real Hilbert space, \(Y_j\) is the spatial slice and the mean of \(f_j\) is zero. Put \(F=m^{-1}\sum_{j=0}^{m-1} f_j\).

Given the exterior \(z\), suppose the integrated variables are conditionally independent blocks with Poincaré coefficients at most \(C_*\). Write \(\rho\) for the exterior law, \(G(z)=\mathbb E_z F\) for the conditional average and \(W\) for the matrix of YM-R238 (5), or any measurable uniformly elliptic positive matrix \(0<W\preceq W_{1/2}=(I+2\sum_b H_b)^{-1}\) from Section 2. Ellipticity here is at each fixed volume and coupling. At any time \(\xi>0\) let
\[
 \mathcal R_{\rho,W}(G;\xi)=
   \sup_u\left[2\langle G,u\rangle_\rho-\|u\|_{2,\rho}^2
                           -\xi\int\langle du,Wdu\rangle\,d\rho\right],
 \qquad \ell=\max(1,\sqrt{6t\xi}) .
\]
The supremum uses the gradient form domain, with components summed in the feature space. The following is a sufficient condition for \(K_m=2\log S_m-\log S_{2m}<1/20\),
\[
 \boxed{\displaystyle
 Q_E\left[
 \mathcal R_{\rho,W}(G;\xi)
 +\frac{\|F-G\|_{2,\mu}^2}{1+\xi/(2C_*)}
 +24e\pi^2\,(\ell/m)^3\right]\le1/128 .}                          \tag{1}
\]
In \(\|F-G\|_{2,\mu}\) the exterior function is lifted to the full field. The second term tends to zero on the simultaneous meshes specified below and \(\ell/m\) can be of order \(1/L\) at fixed physical multiplier \(L\). The first term and the relative reference \(Q_E\) still require estimates.

## Labels

**conjectured**. Finite paper argument using YM-R254 (4)–(6) and the product conditional geometry of YM-R238. The joint moments of YM-R241 enter only the optional dual estimates. No lattice calculation, formal replay or claim of a physical mass gap.

## Evidence

### 1. Filtering directly with a resolvent

Write \(\mathcal L\) for the full nonnegative Wilson gradient generator and \(B=(I+\xi\mathcal L)^{-1}\). Use Haar coordinates on positive links with unit round quaternion metrics and density proportional to \(\exp(t\sum_p\operatorname{ReTr}U_p/2)\). The closed energy form is the sum of all link gradient squares. The resolvent is a positive contraction commuting with the site gauges and cyclic time shift. Put \(M_E=\langle f_0,f_r\rangle_\mu\). As in YM-R254, same-component transfer positivity gives
\[
 M_E\le\sum_j w_j\langle f_0,f_j\rangle_\mu,\qquad
                      w_j=(1-\cos(2\pi j/m))/m .
\]
For the contribution with \(B\) inserted on the right, the Fourier coefficients give \(\langle F,BF\rangle_\mu\) minus the average of the nonnegative contributions at the two first harmonics. Thus that contribution is at most \(\mathcal R_{\mu,I}(F;\xi)\) by completing the square in the full energy norm. This is a use of positivity on the field space, after using positivity of the transfer on slice space. No spectral gap hypothesis is used.

Let \(\kappa=1/\ell\le1\), \(b=3t(\cosh\kappa-1)\le3t\kappa^2\), so \(b\xi\le1/2\). Use the scalar spectral identity
\[
                  I-B=\int_0^\infty e^{-a}(I-e^{-a\xi\mathcal L})\,da
\]
in the pairing at time distance \(d_j=\min(j,m-j)>0\). By the finite-time propagation estimate YM-R254 (6), the absolute contribution at \(j\) before weighting is bounded by
\[
  \|f_0\|_2^2\min\left(1,\frac1{2(1-b\xi)\sinh(d_j/\ell)}\right)
                         \le3e^{-d_j/\ell} .
\]
Indeed \(\|f_0\|_2^2\le1\), and \(\min(1,1/\sinh x)\le3 e^{-x}\) for \(x>0\). The estimate applies to rough \(E\) by slice approximation. Since \(w_0=0\), \(w_j\le2\pi^2 d_j^2/m^3\) and there are at most two sites per distance, the error is at most \(24e\pi^2(\ell/m)^3\). Here \(\sum_{d\ge1}d^2e^{-d/\ell}\le2e\ell^3\) by integration on \([d,d+1]\). Therefore
\[
              M_E\le\mathcal R_{\mu,I}(F;\xi)+24e\pi^2(\ell/m)^3.    \tag{2}
\]
The same estimate holds for any square-integrable centered slice feature of second norm at most one with its own opposite covariance. The trace implication below uses the chosen feature.

### 2. Conditional elimination and the derivative matrix

Write \(Y\) in this section for the integrated link variables and \(z\) for all the remaining links. Work with a fixed product conditional law at \(z\), smooth positive densities and smooth dependence on \(z\). The expectation over all blocks at \(z\) is \(\mathbb E_z\). Use \(d_b\) for the gradient on block \(b\) and \(s_{b,v}\) for the derivative in exterior direction \(v\) of the unnormalized log weight of that block. Let
\[
 V_b[v,v]={\rm Var}_b s_{b,v},\qquad
 H_b[v,v]=\sup_{\mathbb E_b|d_b h|^2>0}
                 \frac{|{\rm Cov}_b(h,s_{b,v})|^2}{\mathbb E_b|d_b h|^2}
                  \le C_b V_b[v,v],\qquad C_b\le C_* .
\]
The supremum uses smooth functions on that block at the specified exterior. By Riesz representation in the completion of smooth functions modulo constants in gradient norm it is a quadratic form. Measurability follows from a countable dense set of smooth tests and polarization. It is equivalently the pairing of the centered score with its inverse conditional generator on the mean-zero space.

If \(u\) is smooth and \(g=\mathbb E_z u\), the scalar derivative is
\[
         dg[v]=\mathbb E_z d_z u[v]+\sum_b{\rm Cov}_z(u,s_{b,v}).
\]
Averaging the individual block estimates over the other blocks and applying Cauchy–Schwarz gives
\[
 |dg[v]|\le |v|\sqrt{\mathbb E_z|d_z u|^2}
                +\sum_b\sqrt{H_b[v,v]\,\mathbb E_z|d_bu|^2}.
\]
For \(0<\eta<1\) set
\[
               W_\eta=\left(I+(1-\eta)^{-1}\sum_b H_b\right)^{-1}.
\]
Cauchy–Schwarz over these terms, then the supremum over \(v\), gives for any \(0<W\preceq W_\eta\)
\[
      \int\langle dg,Wdg\rangle\,d\rho
        \le\int\left(|d_z u|^2+(1-\eta)|d_Y u|^2\right)d\mu .        \tag{3}
\]
The same statement holds componentwise for Hilbert-valued functions. At \(\eta=1/2\), \(W=(I+4\sum_b C_bV_b)^{-1}\) of YM-R238 satisfies the order assumption. No likelihood oscillation bound enters (3).

For clarity, the version with \(\eta=0\) and \(W_0=(I+\sum H_b)^{-1}\) is optimal for the pointwise derivative inequality on unrestricted smooth scalar tests. At one exterior value the independent data are the value function \(u(Y)\) and the exterior derivative \(a(Y)\). Any smooth pair is realized by a function affine to first order in a local exterior chart with a cutoff. The squared input norm is \(\mathbb E_z(|a|^2+|d_Yu|^2)\). In the dual direction \(v\), the norm squared of the derivative functional is exactly \(|v|^2+\sum_b H_b[v,v]\). The first term is attained by constant \(a\) parallel to \(v\). The block functionals have orthogonal representatives lifted from the individual blocks, since they use disjoint derivatives and the laws factor. Their pairing with any test is the required covariance by conditional integration. Approximation by smooth functions gives equality of the dual norms. Thus any matrix for the pointwise inequality with unit input coefficient must be at most \(W_0\) by inversion of form order. This local assertion does not constrain an integrated inequality on a smaller function class.

For the conditional fluctuation \(u-g\), variance tensorization gives
\(\|u-g\|_{2,\mu}^2\le C_*\int |d_Yu|^2d\mu\). Resolve the linear and norm terms in the variational expression for \(\mathcal R_{\mu,I}\) orthogonally into their conditional means and remainders. Use (3) for the mean and the fraction \(\eta\) of the integrated-link energy for the remainder. Taking the two suprema independently with \(0<W\preceq W_\eta\) proves
\[
  \boxed{\quad
    \mathcal R_{\rho,I}(G;\xi)\le\mathcal R_{\mu,I}(F;\xi)
       \le\mathcal R_{\rho,W}(G;\xi)
                       +\frac{\|F-G\|_{2,\mu}^2}{1+\eta\xi/C_*}.\quad} \tag{4}
\]
The lower bound uses only exterior test functions in the full variational formula. The upper bound can first be taken over smooth tests, which are dense in the full form domain. For fixed box and coupling we use measurable coefficients with finite positive ellipticity bounds there, as provided by the uniform finite block constants. Smooth functions are then dense on the exterior as well.

Use \(\eta=1/2\) in (4). Equations (2) and (4) give the bracket in (1) as an upper bound on \(M_E\). By YM-R254 (4) one needs \(Q_E M_E\le1/128\) and \(\mathbb P_m(E)\ge127/128\), proving (1). Neither an optimizer of an entropy problem nor a small spectral projection of every test was required.

### 3. Symmetries and further harmonics

Compute the time average **before** the conditional expectation. The chosen packing need not be invariant under a time step. In the variational expression for \(G\), one may average the test over the site gauges when the matrix is equivariant, since the linear term is unchanged and the penalty decreases by convexity. A subgroup of time shifts preserving the packing and coefficient can be used in the same way. For the packing of YM-R240 a two-step shift preserves the geometry. Under the same symmetry of the coefficients one may average exterior tests over even shifts. The lifted \(G\) may still contain harmonic \(m/2\) as well as zero. All spatial center sectors are allowed. On the quotient of YM-R245 the same resolvent value is obtained with root-invariant \(G,u\), coefficient \(\bar W=J W J^*\), and the quotient law by the exact energy identity and Haar factorization. The lower bound in (4) uses the original exterior metric, which in the quotient would give \(JJ^*\).

Alternatively take \(\Lambda=1/\xi\), and \(\Pi_j\) the full time harmonic projections on complexified fields. Put
\[
   F_{\mathcal I}=\sum_{j\in\mathcal I}\Pi_j f_0,\qquad
   \mathcal I=\{j:|j|\le s,\ j\ {\rm even}\},\qquad
   G_{\mathcal I}=\mathbb E_z F_{\mathcal I},\qquad 2s<m .
\]
The sum is a single real feature since the list is symmetric. Its squared norm is at most one. On the spectrum of the full field, \(\mathbf1_{(0,\Lambda)}(u)\le2/(1+\xi u)\) for \(u\ge0\). Thus the low term \(D_s\) of YM-R254 (7) or (8) is bounded by
\[
        2\mathcal R_{\rho,W}(G_{\mathcal I};\xi)
                   +\frac{2\|F_{\mathcal I}-G_{\mathcal I}\|_{2,\mu}^2}
                                {1+\eta\xi/C_*}.                   \tag{5}
\]
No factor counting the harmonics multiplies the second term. This uses the orthogonal projection on the full field before conditioning, without assuming orthogonality of the different exterior conditional averages. One can use the exponential error of YM-R254 (8) with \(x=m/\max(1,\sqrt{t\xi})\ge32\), \(s=\lfloor x/16\rfloor\). For \(W\preceq W_\eta\) the cost is the right side of (5) plus \(e^{-x/64}+2e^{-13x/64}+(2s+1)2^{-s}\). The direct estimate (2) avoids the factor two for a single average and gives a separate explicit error.

### 4. A dual test using the true marginal

Write \(d^*_\rho\) for the Hilbert adjoint of the exterior gradient in \(L^2(\rho)\), so it includes the negative log density derivative. Let \(V\) be a feature-valued exterior one-form, with both \(V,d^*_\rho V\) square-integrable. The following formula uses the full variational class, which gives the same answer as invariant tests for an equivariant matrix and an invariant source,
\[
  \mathcal R_{\rho,W}(G;\xi)
       =\inf_V\left(\|G-d^*_\rho V\|_{2,\rho}^2+
                \xi^{-1}\int\langle V,W^{-1} V\rangle\,d\rho\right). \tag{6}
\]
For the upper bound split the pairing with a test into that with \(G-d^*_\rho V\) and that of its gradient with \(V\). Completing squares gives the claim. Equality uses \(u=(I+\xi\,d^*_\rho Wd)^{-1}G\), in the closed form sense, and \(V=\xi Wdu\). The weak equation gives \(G-d^*_\rho V=u\) in second norm and the desired value. This works with rough coefficients and Hilbert-valued data by the same energy argument.

For the seven-link input of YM-R241 at \(\eta=1/2\) take the matrix of YM-R238 with its improved block coefficients. For every fixed \(1<p<14013/1600\),
\[
 \int\langle V,W^{-1}V\rangle\,d\rho
    \le A_0\|V\|_{2,\rho}^2+
       6 a_p(t)\sum_e
         \big\||V_e|\big\|_{L^{2p/(p-1)}(\rho)}^2 ,\qquad
      A_0=1+864\cdot436^2,\qquad a_p(t)\le C_p e^{-c_p t}.           \tag{7}
\]
Indeed use \(W^{-1}\preceq\operatorname{diag}(B_e^{-1})\), \(B_e^{-1}\le A_0+\sum_b n_{be}R_b\) and Hölder with \(\|R_b\|_p\le a_p(t)\), \(\sum_b n_{be}=6\). The same bound applies to the inverse quotient coefficient on retained slots. At \(p=35/4\) the test on the one-form uses exponent \(70/31\), dual to the \(70/39\) in YM-R241. A direct candidate is \(V=(\xi/A_0)d u\), \(u=(I+(\xi/A_0)d^*_\rho d)^{-1}G\). The first two terms in (6)–(7), meaning the squared residual and \(A_0\|V\|^2/\xi\), then sum to \(\mathcal R_{\rho,I}(G;\xi/A_0)\). The additional term in (7) must still be bounded. In quotient coordinates one may use the ordinary chord metric for this candidate, keeping (6) in the actual quotient metric.

### 5. A spatially regular alternative to higher integrability

For the fixed periodic slots of YM-R249 and their deterministic link partition \(\mathcal Q\), take \(n\) exterior links and \(|Q|\ge s_0\). For each configuration suppose
\[
   \sum_Q |Q|\max_{e\in Q}|V_e|^2\le C_V\|V\|^2,\qquad
                            \|V\|^2=\sum_e|V_e|^2\le U^2 .           \tag{8}
\]
The norms at a link include all feature coordinates. For example (8)'s first inequality follows componentwise for the low cell frequencies of YM-R249 with arbitrary local rotations. There is no derivative of a rotation in the metric term, but every dependence on the field is retained in \(d^*_\rho V\) in (6). In particular a merely measurable rotation may be inadmissible for that term.

For \(T>0\) put \(h_Q=|Q|^{-1}\sum_b L_{bQ}R_b,\ L_{bQ}=\sum_{e\in Q}n_{be}\). For the truncated \(h_Q^T\) using \(\min(R_b,T)\), the joint estimate on distinct blocks gives for \(v\ge1\),
\[
           \Pr(h_Q^T>v)\le e^{-|Q|v/(216T)}
\]
once \(6(e-1)a_p(t)\le1/2\). Indeed the exponential chord expansion at parameter \(|Q|/(108T)\) is bounded by \(\exp(6(e-1)a_p(t)|Q|/(108T))\), since \(L_{bQ}\le108\) and the sum of weights is \(6|Q|\). For the remainder use \(\mathbb E[(R_b-T)_+]\le a_p(t)^p/T^{p-1}\). Integrating the tail above one, then summing over at most \(n/s_0\) boxes, gives
\[
  \mathbb E\left[\left(\max_Q h_Q-1\right)_+\right]
       \le H_n:=\frac{n}{s_0}
            \left(\frac{216T}{s_0}e^{-s_0/(216T)}
                            +\frac{6a_p(t)^p}{T^{p-1}}\right).       \tag{9}
\]
No independence of the boxes is needed. The terms from each box in the metric excess over \(A_0 I\) are bounded by \(|Q|h_Q\max_{e\in Q}|V_e|^2\). Consequently
\[
  \xi^{-1}\int\langle V,W^{-1}V\rangle\,d\rho
     \le\frac{A_0+C_V}{\xi}\|V\|_{2,\rho}^2+
                      \frac{C_V U^2 H_n}{\xi} .                    \tag{10}
\]
Here the moment and incidence assumptions are those of YM-R241, including on the retained forest links. The argument uses \(V\) in the **dual** problem. The bound \(G_e\le S\) for the likelihood gradients of YM-R249 is not assumed for the solution of a resolvent equation.

In the geometry of YM-R249 choose box sides between \(R=\lceil m^\delta\rceil\) and \(2R\) on the cell torus, \(s_0=R^4\), \(T=s_0/(\log n)^2\), \(n\asymp m^4\). At \(t\sim a\log M\), \(a>0,\ m=LM\), the second term of \(H_n\) is bounded by \(C n^{1-p\delta}(\log n)^{2p-2}a_p(t)^p\), and the first decays faster than every inverse power. If \(C_V\) is bounded and \(U^2/\xi=O(n^\gamma(\log n)^k)\) for fixed \(\gamma\ge0,\ k\ge0\), the last term in (10) is \(o(1)\) for
\[
                      (1+\gamma)/p\le\delta<1 .
\]
This includes \(\gamma=0,\ \delta=1/8,\ p=35/4\), and allows \(\gamma=1/2,\ \delta=1/5\) at that \(p\). This is only a sufficient regularity condition. Neither (8) nor an approximation of \(G\) by the weighted divergence of such a field has been established on Wilson exteriors.

### 6. Scale and remaining input

At \(\xi=c M^2/t,\ c>0\), fixed \(L\) and \(m=LM\) even, use a seven-link packing with \(C_*\le C_{\max}=(1+(1+t^2/2)e^{3t})/3\) by YM-R238 (1). For \(t\sim a\log M,\ 0<a<2/3\), the conditional loss in (1) before multiplication by \(Q_E\) is at most \(2C_*/\xi\le M^{3a-2+o(1)}\), since \(\|F-G\|^2\le1\). The last term of (1) is eventually \(24e\pi^2(\sqrt{6c}/L)^3\). If \(\mathbb P_m(E)\ge127/128\) and \(Q_E\le B(L)=o(L^3)\) on arbitrarily fine common meshes at arbitrarily large fixed multipliers, and \(B(L)\limsup_M\mathcal R_{\rho,W}(G;\xi)\to0\) along them, (1) holds at some sufficiently large fixed multiplier. The inner limit superior is taken on those same meshes. Equations (6), (7) or (10) give sufficient tests for this first term. In (5) the corresponding projection estimate and the exponential error of YM-R254 would allow \(\log B(L)=o(L)\) with the enlarged harmonic list. Replacing the reference or allowing it to grow with the mesh requires paying its product with **each** error.

## Not done / not checked

GAP: The small residual and flux costs in (6) and a simultaneous relative reference bound are the missing estimates. Concentration on poor exteriors matters for the inverse coefficient in this dual problem. A local matrix upper bound or a uniform bound on the number of retained coordinates does not imply those estimates. Nothing here establishes the physical seed, a continuum construction or a mass gap.

## Resume here

Construct a field \(V\) with the correct weighted divergence for the **specific** conditionally averaged transfer feature. A comparison using a different reference law must also account for the derivative of its density ratio. Keep the mean, the spatial center sectors and the order of all conditionings unchanged.
