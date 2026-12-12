# YM-R308 | Fixed heat times can miss a thermal defect

## Result

There are strictly positive symmetric transfers with nonnegative spectrum, a nearest-time crossing of strength \(t\), and the ordinary gradient form on **all** coordinates, for which
\[
 \lim_{M\to\infty}{\rm Tr}\,e^{-x^2P}=1
       \quad\text{at every fixed }x>0,\qquad
 \lim_{M\to\infty} K_m=+\infty
                                                        \tag{1}
\]
at every fixed integer multiplier \(L\ge1\). Here \(m=LM\) is the time period, the spatial side is \(2m\), \(t=a_0\log M\) with fixed \(a_0>0\), \(P=(m^2/t)\mathcal L\) for the equilibrium gradient generator, and
\[
               Z_n={\rm Tr}\,T^n,\qquad
               K_m=\log(Z_m^2/Z_{2m})
\]
uses one and the same transfer \(T\). A second tuning gives \(K_m\to\kappa\) for **any** prescribed \(0<\kappa<\infty\) at a prescribed fixed \(L_0\), still with pointwise heat convergence. This includes \(\kappa>1/20\).

Both controls admit the ensemble and three-slice comparison of YM-R300. One is a real Gaussian field. The other uses unit circles, smooth strictly positive finite densities, and exactly the nearest-time factor \(\exp[-t(1-\cos(\theta-\theta'))]\) at each site. They have no gauge projection. The spatial interactions are also nearest-neighbor, with large strengths inside growing blocks and zero strength between blocks. There are on-site mass terms and in the compact case strong exterior penalties. In the real Gaussian control one can also give the internal edges exactly the temporal strength, as shown at the end of Section 8. The examples test an inference based on the heat, the metric, positivity and the ensemble lift. They do not test the full spatial Wilson action.

Write \(H\) for the mean log diagonal of the unpinned heat compressed onto one spatial slice and \(\Gamma\) for the corresponding ensemble capacity. Then
\[
        0\le\Gamma(x^2m^2/t)\le H(x^2m^2/t)
                           \le\log{\rm Tr}\,e^{-x^2P}.
\]
Each control has \(N\) independent collective modes and a scaled curvature \(A\) defined below. For every fixed \(L\), \(A/\log N\to\infty\). At any fixed \(0<\epsilon<1\) the following hold for positive \(x\), which may vary with the mesh.
\[
\begin{array}{ll}
 x^2 A\ge(1+\epsilon)\log N
       &\Longrightarrow\quad {\rm Tr}\,e^{-x^2P}\longrightarrow1,\\
 x^2 A\le(1-\epsilon)\log N
       &\Longrightarrow\quad H(x^2m^2/t)\longrightarrow\infty,\\
 x^2 A\ge2
       &\Longrightarrow\quad \Gamma(x^2m^2/t)\le M^{-1},\\
 x^2 A\le 1/4096
       &\Longrightarrow\quad \Gamma(x^2m^2/t)\ge N/1024 .
\end{array}                                                     \tag{2}
\]
The last two bounds hold for all sufficiently fine meshes. Even the ensemble test has a short-scale obstruction. The two transition scales differ by a growing factor.

For the visible count of YM-R302 the controls attain logarithmic powers \(0<p\le1\). Within products of Gaussian normal modes with a polynomial bound on the number of spatial coordinates, \(p>1\) already suffices for the thermal implication when the fixed low energies disappear. Section 9 specifies the quantifiers, including the role of varying the multiplier. The general interacting problem between that power and the sufficient \(p>2\) of YM-R302 remains open.

## Labels

**conjectured**. Paper controls for YM-R300, YM-R301 and YM-R302. All operators act at finite lattice size before limits. No measurements or formal replay. No assertion about a physical mass gap.

## Evidence

### 1. Two tunings and the spatial law

Take \(M=k^4\) for even \(k\) tending to infinity. It is convenient to use all integers \(1\le L\le M\), so every fixed multiplier is eventually present. Put
\[
   V=(2m)^3,\qquad D=mV,\qquad S=k^9=M^{9/4},\qquad
   N=V/S=8L^3 M^{3/4}.
\]
Tile the spatial torus by cubes of side \(k^3\). On \(\mathbb R^V\) let \(\Pi\) be orthogonal projection onto the constants in each cube, a space of dimension \(N\). An individual spatial cube will be called a block. Write \(\nabla_{\rm sp}\) for the unscaled forward differences on spatial edges with both ends in the same block, using open boundaries. Define
\[
 \mu=2\sinh(\omega/2),\qquad
 A=m^2\mu^2,\qquad g=t\mu^2,\qquad
 U_G(x)=\tfrac t2\big(\mu^2|x|^2+S^2|\nabla_{\rm sp}x|^2\big).
\]
For a path of length \(l=k^3\) sites with open ends the eigenvalues of its difference form are \(4\sin^2(\pi j/(2l))\), \(0\le j<l\), by substituting \(\cos(\pi j(i+1/2)/l)\), \(0\le i<l\). The three directions add. In particular
\[
       S^2\nabla_{\rm sp}^*\nabla_{\rm sp}
                    \succeq (4S^2/k^6)(1-\Pi)
                    \succeq 4S(1-\Pi).
\]
The scalar \(\mu>0\) is a mass parameter. Choose either
\[
 \begin{aligned}
 &\tfrac12<\alpha<1,\qquad \omega=(\log M)^\alpha/M,
                                                       &&\text{or}\\
 &\alpha=1,\qquad
 \omega=\frac{\log(2N_0/\kappa)}{L_0M},\qquad
                  N_0=8L_0^3M^{3/4}.
 \end{aligned}                                                  \tag{3}
\]
The second definition is used only for sufficiently large \(M\). In both cases \(\mu\to0\), \(m\mu\to\infty\) and \(A\asymp L^2(\log M)^{2\alpha}\) with constants independent of \(1\le L\le M\). Neither tuning uses the running multiplier \(L\) in its coefficients.

Use the symmetric integral kernel
\[
              T(x,y)=\exp[-U(x)/2-U(y)/2-W(x,y)] .
\]
For real sites use Lebesgue measure, \(U=U_G\), \(W=t|x-y|^2/2\). On unit circles use angular measure and \(W=t\sum_i(1-\cos(x_i-y_i))\). A constant multiple of each one-site measure cancels from \(K_m\). To define the circular \(U\) let \(\delta=\pi/8\) and take an odd smooth periodic \(\chi\) equal to the angle on \([-\delta,\delta]\), with \(|\chi'|\le2\). For example smooth an odd triangular wave of slopes \(1,-1\), equal to the angle for \(|x|\le\pi/2\), by an even periodic mollifier of radius below \(\pi/4\). Take even smooth periodic \(b\) zero on \([-\delta,\delta]\) and strictly increasing for \(\delta<x<\pi\), for example \(\exp[-1/(\cos\delta-\cos x)]\) outside the central arc. Use
\[
              U(x)=\tfrac12 t\mu^2|\chi(x)|^2
             +t S^2\sum_{e\ {\rm internal}}
                     (1-\cos((\nabla_{\rm sp}x)_e))
             +B_M\sum_i b(x_i)
                                                               \tag{4}
\]
with \(\chi\) applied coordinatewise. Sections 4–7 select a finite \(B_M>0\) working for all \(1\le L\le M\). The examples factor across entire spatial blocks, each with its whole time history.

Both kinetic convolutions are positive operators. For Gaussians use the positive Fourier multiplier, or factor as two half convolutions. For the circular factor, expansion of
\(\exp[(t/2)(e^{ix}+e^{-ix})]\) gives strictly positive Fourier coefficients with finite sum. Multiplying each side by the positive half weight preserves positivity. The square-root convolution times the half weight is Hilbert–Schmidt by its constant finite squared row integral and integrability of \(e^{-U}\). Thus the transfers are trace class, positivity improving and injective. The ring integrals are their traces by kernel composition. In particular reflection across time cuts has a positive transfer.

### 2. Gaussian thermal cost and one-step information

The real Gaussian rings of length \(n\) diagonalize into \(N\) oscillators of mass \(\mu\) and \(V-N\) with masses at least \(\sqrt S\). A mode of mass \(\nu\) has precision \(t(\nabla_{\rm time}^*\nabla_{\rm time}+\nu^2)\), with the unscaled forward difference. Set \(v=2\operatorname{arsinh}(\nu/2)\). The determinant after removing \(t\) is
\[
       \prod_{j=0}^{n-1}\big(\nu^2+4\sin^2(\pi j/n)\big)
                   =4\sinh^2(nv/2).
\]
Indeed each factor is \(e^v|1-e^{-v+2\pi i j/n}|^2\). The Gaussian integral therefore gives
\[
             K_m=\sum_{\rm modes}
                    \log\frac{1+e^{-mv}}{1-e^{-mv}} .             \tag{5}
\]
At fixed \(L\), the transverse modes contribute \(O(Ve^{-c m\log S})\) and the total is asymptotic to \(2N e^{-m\omega}\). This diverges in the first tuning of (3). In the second it tends to \(\kappa\) at \(L_0\), to infinity below \(L_0\), and to zero above \(L_0\).

For later use the covariance of a single mode at separation \(0\le j\le m\) is
\[
     \frac{e^{-jv}+e^{-(m-j)v}}{2t\sinh(v)(1-e^{-mv})} .           \tag{6}
\]
Apply the cyclic precision to verify the formula, using \(2+\nu^2=2\cosh v\). The adjacent correlation \(c_1\) is the ratio of (6) at \(1\) and \(0\). The one-step information of a mode is \(-\frac12\log(1-c_1^2)\) by the two-dimensional Gaussian determinant. For the collective modes \(1-c_1=(1-e^{-v})(1-e^{-(m-1)v})/(1+e^{-mv})\asymp\mu\). For transverse modes \(c_1=O(S^{-1})\). Hence
\[
            I_1=I(X_0:X_1)\le C(N\log M+V/S^2)
                                 \le12V\log(1+t)
                                                               \tag{7}
\]
eventually, where \(X_j\) is the spatial field at time \(j\). The orthogonal spatial transformation preserves the full observation.

### 3. Why the ensemble lift applies

Let \(\eta\) be the probability on the whole period \(m\) and \(\mathcal L\) the nonnegative generator with form \(\int |df|^2d\eta\), in the original unit metrics. Write \(J f=f(X_0)\) for the isometric lift from the slice marginal. Define \(H(\theta)\) as the mean log diagonal of \(J^*e^{-\theta\mathcal L}J\) relative to that marginal, using the conditional half-heat kernel as in YM-R301. For a finite label \(C\) let \(\pi_i>0\) be its probabilities and \(h_i\) the smooth positive conditional field likelihoods, with
\(\int h_i d\eta=1\) and \(\sum_i\pi_i h_i=1\) pointwise. Use
\[
               \Gamma(\theta)=
          \sup_C\left\{I(C:X_0)-\theta
                   \sum_i\pi_i\int|d\sqrt{h_i}|^2d\eta\right\}.
\]
All information uses natural logarithms.

Here are details checking the hypotheses of YM-R300. There are no additional temporal variables. Embed the site value as \(u(x)=x\) on the line or \(u(x)=(\cos x,\sin x)\) on the circle. At an interior center of its arc use
\[
 V_i=(u(X_i),u(X_i)),\quad W_i=(u(X_{i-1}),u(X_{i+1})),\quad
 Z_{i,s}=\sqrt t(e^sV_i+e^{-s}W_i)+G
\]
with fresh standard Gaussian noise \(G\). The incident density is \(\exp(tV_i\cdot W_i)\) times one factor on the center and one on its exterior. This statement includes the two quadratic one-end terms for the unbounded sites. Given the observation, the Gaussian cross term cancels the full bilinear interaction. The remaining squares and linear terms are separate functions of the two banks. The conditional integrals are positive and finite, by Gaussian confinement on the line. Hence the center and its exterior are independent given the observation under the original marginal. This argument does not condition on the label. Also \(\sum_i|dV_i(\xi)|^2,\sum_i|dW_i(\xi)|^2\le2|\xi|^2\). Thus the gradient constants of YM-R300 suffice. For the circle the same observation at time zero with \(s=0\) gives (7) directly. The squared signal is at most \(8Vt\) in dimension \(4V\). Comparing its conditional normal with the centered normal of covariance \((1+2t)I\) bounds field-to-output information by \(2V\log(1+2t)\), and the observation separates \(X_0\) from \(X_1\).

The compact case now uses YM-R300 with trivial symmetry. For the real case the following details justify the unbounded extension.

* All the arc and Markov relative entropies are finite Gaussian expressions. The top eigenfunction in each normal coordinate is a positive Gaussian. Indeed substituting \(\exp(-t b x^2/2)\) gives \(b^2=(1+\nu^2/2)^2-1\) with the positive root, and strict positivity of the kernel identifies the top eigenfunction. Finite Borel partitions exhaust the observed information on Euclidean space by the partition formula for relative entropy.
* In the conditional Gaussian derivatives of YM-R300 (7), given one bank, the known shift can first be subtracted. At almost every conditioning value the reference input is Gaussian, and adding a positive-probability label gives a density bounded relative to that Gaussian. On compact amplitude intervals the output and its shift derivatives have Gaussian tails, and the log density has at most quadratic growth by restricting input to a ball of positive probability. This permits differentiation and integration by parts for each conditional channel as in YM-R297. Integrate the nonnegative squared differences of conditional means by Tonelli over amplitudes and conditioning values. Their integrated identities give the required absolute continuity on compact intervals. Second moments are finite after averaging by conditional Jensen. Zero-probability conditional labels can be omitted.
* For fixed priors every feasible likelihood is bounded by \(1/\pi_i\). The constraint set is weak-star compact in a finite product of \(L^\infty(\eta)\), metrizable there by separability of \(L^1(\eta)\). For each amplitude and output the conditional Gaussian density is a continuous linear functional of the likelihood. Relative to the fixed output probability, the likelihood ratio \(r\) lies in \([0,1/\pi_i]\), so \(r\log r\) is bounded. Dominated convergence gives continuity of the averaged output entropy. The input entropy penalty is lower semicontinuous by convex duality, using bounded test functions. Thus the optimizer of YM-R300 Section 5 exists. For this optimizer its log output ratios are bounded in absolute value by \(C(1+|z|^2)\) uniformly on the compact amplitude range. This follows from the same ball lower bounds, now for the unconditional field and each label. Convolution with the fresh Gaussian gives smooth logits with polynomial growth of every derivative. The linearized optimizer formula YM-R300 (14) still holds. In the normalization minimization the largest offset bounds the objective below up to an integrable logit and a prior constant on the zero-prior-mean hyperplane. The positive normalized likelihoods are bounded, with log derivatives of polynomial growth. The gradient argument therefore has finite integrals.
* The comparison \(\Gamma\le H\) uses the fiber inequality of YM-R271. In the Gaussian case full heat at positive time is a product of Ornstein–Uhlenbeck kernels, with finite trace by the Hermite expansion. For clarity, eigenvalues of \(\mathcal L\) are sums with nonnegative integer multiplicities of the precision eigenvalues, by diagonalizing the covariance and applying the one-variable orthogonal Hermite polynomials. Completeness follows from density of polynomials for a nondegenerate finite Gaussian, since orthogonality to all monomials forces the entire Laplace transform of the signed density to vanish. Half-heat evaluation \(E_y\) into each fiber conditional on \(X_0=y\) is Hilbert–Schmidt for almost every \(y\) by integration of the full trace. Its positive kernel square \(E_y E_y^*\) is dominated as a form by multiplication by its row sum \(W_\theta\), by the integrated squared difference in YM-R271. Truncating \(W_\theta^{-1/2}\) first and then using monotone convergence gives \(\int|E_y f|^2/W_\theta\le\|f\|^2\) on that fiber. The log row sum is quadratic up to lower-order terms by Gaussian integration. Equivalently the row sum is the conditional transition density of the observed endpoint evaluated at the starting slice, divided by its marginal density.
* For \(h=h_i\) put \(h_0(y)=\mathbb E[h\mid X_0=y]\), \(F=\log h_0-\log W_\theta\). Then \(\|M_{e^{F/2}}e^{-\theta\mathcal L/2}\|\le1\) by the preceding fiber inequality integrated against \(h_0\). The same holds with \(e^F\) replaced by \((\min(e^F,n)+\varepsilon)/(1+\varepsilon)\), since heat is a contraction. For this bounded positive multiplier bounded away from zero, multiply by the adjoint, conjugate and take the operator logarithm as in YM-R271 (4), adding a positive scalar to both operators first. This gives the \(h\,d\eta\) mean of its logarithm at most \(\theta\int|d\sqrt h|^2d\eta\). Let \(n\to\infty\), then \(\varepsilon\downarrow0\). Integrability follows from \(\int h|\log h_0|d\eta=\int h_0|\log h_0|d\eta<\infty\), the bound on \(h\) and the quadratic row sum logarithm. The barycenter cancels the label dependence of the row term. Conditional Jensen then gives \(\Gamma\le H\). The diagonal is a squared conditional half-heat norm at least one since heat preserves constants. Its mean is the compressed trace. Hence \(H\le\log{\rm Tr}\,e^{-\theta\mathcal L}\).

In particular, with \(I_j=I(X_0:X_j)\), \(z_m=\log(Z_m/\|T\|^m)\), \(1\le a<b\le m/2\), \(d=b-a-1\ge28\) and \(14/d\le q<1\), the comparison is
\[
   (1-q/2)I_b+q z_m/2
     \le q I_a+(1-q)\Gamma\!\left(\frac{q^3d^2}{576t(1-q)}\right).
                                                               \tag{8}
\]
The Markov reveal, weights and cancellation of arc costs in YM-R300 use no other spatial property. The initial bound (7) is also sufficient for the finite profile implication in YM-R301.

### 4. The central box and the circular partition

For a ring with \(n=m,2m\) let \(\Omega_n=[-\delta,\delta]^{nV}\) with reflecting boundary. Interpolate each difference price inside this cube. For a temporal difference \(z\) take
\[
          t\big((1-u)z^2/2+u(1-\cos z)\big),\qquad 0\le u\le1,
\]
and multiply the same expression by \(S^2\) for an internal spatial difference. Keep the on-site mass quadratic throughout. The total potential \(F_u\) has Hessian at least
\[
       B=t\big(c\nabla_{\rm time}^*\nabla_{\rm time}
                    +\mu^2\Pi+S(1-\Pi)\big)\succeq g I ,
                    \qquad c=\cos(2\delta)>0.                     \tag{9}
\]
Spatial operators act at every time. Indeed \(|z|\le2\delta\) and we have the stronger lower matrix
\[
       B'=t\big(c\nabla_{\rm time}^*\nabla_{\rm time}
                   +\mu^2 I+c S^2\nabla_{\rm sp}^*\nabla_{\rm sp}\big)
                     \succeq B
\]
by the spatial gap in Section 1 and \(4c\ge1\).

We give the required variance and counting arguments. Use \(L_u=-\Delta+\nabla F_u\cdot\nabla\) with Neumann boundary and its normalized probability. The integrated identity is
\[
    \|L_u f\|_2^2
       =\int \big(\|\nabla^2 f\|_{\rm HS}^2+
                  \nabla^2F_u(\nabla f,\nabla f)\big)\,d\eta_u .
                                                               \tag{10}
\]
Indeed commute the gradient through the drift Laplacian and integrate by parts. The normal derivative of \(|\nabla f|^2\) vanishes on flat faces for smooth Neumann tests. At each fixed size weights and their reciprocals are bounded on the cube. The form has compact resolvent by the ordinary cosine basis and the \(H^1\) embedding into \(L^2\) on a box. Eigenfunctions have ordinary Neumann Laplacian in \(L^2\) since the drift is bounded. Cosine approximation then gives convergence in \(H^2\), so (10) applies to their finite spans. Taking the supremum of \(2\langle h,L_u f\rangle-\|L_u f\|_2^2\) on those spans and using (9) gives
\[
          {\rm Var}(h)\le\int \nabla h\cdot B^{-1}\nabla h\,d\eta_u .
                                                               \tag{11}
\]

For a single-site temporal difference \(z\), its squared dual norm in (11) is at most \(C/(tS)\). The spatial constant projection of that site has squared norm \(1/S\), and a temporal difference has squared dual norm at most \(1/c\) against \(c\nabla_{\rm time}^*\nabla_{\rm time}+\mu^2\), by Fourier expansion. The transverse part uses \(S\) directly. For a spatial difference use (11) with \(B'\). Each individual edge functional \(z\) has squared dual norm at most \(1/(ctS^2)\), since \(ctS^2 z(x)^2\le x\cdot B'x\) for every vector \(x\). Symmetry gives zero mean. If the indicated dual norm squared is at most \(v\), applying (11) to \(z\) and \(z^2\) gives \(\mathbb E z^4\le5v^2\). Since \(0\le z^2/2-(1-\cos z)\le z^4/24\), each term in the log partition derivative is bounded by \(C/(tS^2)\), using the extra coefficient \(S^2\) for spatial differences. There are at most \(4nV\) terms. Thus
\[
       0\le\log Z_{n,{\rm box,circ}}-\log Z_{n,{\rm box,G}}
                                  \le C nV/(tS^2).                \tag{12}
\]
This tends to zero for fixed \(L\). Per block the bound is \(C n/(tS)\).

For the unrestricted Gaussian, a coordinate has variance at most \(1/(tS\mu^2)+1/(tS)\), by (9) with \(c=1\) and the projection weight. Its probability to leave the cube, union bounded over coordinates, is at most \(2nV e^{-c_1t S\mu^2}\) for some \(c_1>0\) and all sufficiently large \(M\). This vanishes faster than any power of \(M\), even for \(L\le M\). The unnormalized circular integrand on the cube dominates the Gaussian one. Consequently the two normalized one-block laws, comparing the circular box with the unrestricted Gaussian, have total variation distance at most
\[
                 C n/(tS)+O(M^{-j})                              \tag{13}
\]
for any fixed \(j\). This follows by inserting first the restricted Gaussian and then normalizing the pointwise domination, with the ratio bounded by (12). At fixed \(L\) the circular box already has \(K_m\) equal to (5) up to \(o(1)\) in absolute error.

### 5. Heat counting and selection of finite exterior penalties

First consider the circular box at \(n=m\). Write \(C_{\rm box}(\lambda)\) for the number of Neumann eigenvalues through \(\lambda\), including the constant at zero, with zero count for negative arguments. For eigenvalues \(\beta_i\) of the lower matrix \(B\) in (9),
\[
      C_{\rm box}(\lambda)-1
            \le \sum_{i=1}^D C_{\rm box}(\lambda-\beta_i)
                       \qquad(\lambda\ge0).                       \tag{14}
\]
Indeed the gradients of nonconstant eigenvectors through \(\lambda\) form a space of dimension \(C_{\rm box}(\lambda)-1\). On it (10) bounds the form of \(L_u\otimes I+B\) by \(\lambda\) times the squared norm, since \(\|L_u f\|^2\le\lambda\int|\nabla f|^2\) on the original spectral space. The component functions need only belong to the Neumann form domain. Diagonalize the constant matrix and use the min-max principle. Thus the gap is at least \(g\) and
\[
        C_{\rm box}(\lambda)\le(1+D)^{\lfloor\lambda/g\rfloor}.
                                                               \tag{15}
\]
For \(0\le\lambda<g\) the count is one, and each step uses \(1+D C_{\rm box}(\lambda-g)\). More precisely, integrating (14) against \(\theta e^{-\theta\lambda}\,d\lambda\) gives
\[
      {\rm Tr}\,e^{-\theta L_u}
          \le (1-\textstyle\sum_i e^{-\theta\beta_i})^{-1}
                 \quad\text{if }\sum_i e^{-\theta\beta_i}<1 .     \tag{16}
\]
The trace at positive time is finite by comparison of the bounded density with uniform measure on the cube and the cosine spectrum. The same two bounds hold for the real Gaussian by its Hermite spectrum. Every nonconstant multi-index can have one positive entry removed, giving the counting inequality.

We next justify using the box bounds in the circular control, without a hard boundary in the final model. Fix a finite mesh and multiplier. For now write \(B_*\) for the coefficient of the exterior penalties in (4). The reference density is a product of \(w(s)=e^{-B_* b(s)}\). The remaining smooth positive factor is bounded above and below by constants independent of \(B_*\) at this size. On \([\delta,\pi]\),
\[
 \int_\delta^\pi |f(x)|^2w(x)\,dx
  \le 2I_*|f(\delta)|^2+
        2J_*\int_\delta^\pi |f'(x)|^2w(x)\,dx ,
\]
where
\[
 I_*=\int_\delta^\pi w(x)\,dx,\qquad
 J_*=\int_{\delta\le s\le x\le\pi}
                         e^{-B_*(b(x)-b(s))}\,ds\,dx .
\]
This is weighted Cauchy applied to \(f(x)-f(\delta)\). Both coefficients tend to zero by strict increase outside and dominated convergence. The endpoint value is controlled by the ordinary \(H^1\) norm on the central arc. Apply also on the left, then integrate over all other coordinates and sum the finitely many directions. For functions with bounded weighted norm and energy the mass outside the central cube goes to zero. This holds with the remaining factor by its two bounds.

Write eigenvalues with multiplicity starting at index zero. For each fixed index the lower limit of the circular eigenvalue as \(B_*\to\infty\) is at least its box counterpart. Indeed, along any bounded subsequence realizing a lower limit, restrict all eigenvectors through that index to the central cube. Their \(H^1\) norms there are bounded. Compactness gives strong \(L^2\) limits after passage to a common subsequence, orthonormal in the box probability by the mass estimate and convergence of normalizations. Weak lower semicontinuity bounds the form of every linear combination by the limiting maximum eigenvalue times its squared norm. Min-max proves the claim. The argument holds also for one spatial block.

For high indices we need a bound uniform in \(B_*\). Partition each half-circle into \(h\) intervals of length \(\pi/h\), ordered outward from zero. Requiring a function to vanish at the inner endpoint of each interval has codimension at most \(2h\) in the one-dimensional form domain. On this subspace
\[
          \int |f|^2w\le(\pi/h)^2\int |f'|^2 w .
\]
Integrate from the inner endpoint and use monotonicity of the weight toward the outer endpoint. Thus the eigenvalue at index \(2h\) is at least \(h^2/\pi^2\). The same bound works on each of the three single-coordinate intervals cut at \(\pm\delta\), with Neumann conditions, by partitioning the central arc as well and using outward orientation on each tail. The product reference has additive spectrum. With the remaining potential of oscillation at most \(C t S^2 D\le C m^9\), comparison of numerator and denominator of Rayleigh quotients costs at most its exponential. For the full count \(C_{\rm all}(R)\) of \(P\), including the constant, this proves
\[
      \log C_{\rm all}(R)
               \le C m^4\big(m^9+\log(1+R)\big),\qquad R\ge1.     \tag{17}
\]
Indeed a product eigenvalue under \(e^{C m^9}tR/m^2\) uses each one-dimensional index under that energy. The same coarse estimate holds on each product rectangle with Neumann conditions. This also gives a finite uniform trace bound at each positive time for a fixed mesh, independent of \(B_*\). For the real Gaussian (17) follows from the Hermite count with each scaled one-particle eigenvalue at least \(A\ge1\).

Set \(\varepsilon_M=M^{-1/16}\). Choose \(B_M\) sufficiently large that

* the two circular log partitions at \(m,2m\) differ from their central box values by at most \(M^{-1}\) each,
* the full period-\(m\) circular eigenvalues, scaled by \(m^2/t\), are at least \(1-\varepsilon_M\) times the corresponding box eigenvalues through and including the first box index above \(2m^{20}\),
* the one-block gap at period \(m\) is at least \((1-\varepsilon_M)g\) in unscaled units.

This is possible by dominated convergence and the finite-index lower limits. Sections 6 and 7 impose further conditions valid for all sufficiently large \(B_M\). At each \(M\) there are only finitely many \(L\le M\), so one choice suffices. This completes the circular thermal comparison with (5). In particular an invisible extra high-index contribution from an exterior layer cannot be assumed away. The bounds just established give both the low-index comparison and control of the remaining trace.

For the first line of (2), it suffices by monotonicity to take \(x^2A=(1+\epsilon)\log N\). At fixed \(L\), (17) implies that the trace above scaled \(R=m^{20}\) tends to zero. Indeed for \(R\ge m^{20}\) the right side of (17) is \(o(x^2 R)\) uniformly, since \(x^2\) is bounded below by a constant times \(1/\log m\). Integrating \(x^2 e^{-x^2R} C_{\rm all}(R)\) over the tail gives the claim. Below the cutoff use the box comparison at \(y^2=(1-\varepsilon_M)x^2\). The sum in (16) with \(\theta=y^2m^2/t\) is at most
\[
        C N e^{-y^2 A}(1+1/y)+D e^{-y^2 m^2 S}.
\]
The temporal Fourier sum uses \(\sin(\pi j/m)\ge 2\min(j,m-j)/m\) and comparison of a Gaussian sum with its integral. This bound tends to zero, since \(y^2A\ge(1+\epsilon/2)\log N\) eventually. The argument also applies directly to the real Gaussian. This proves the upper trace assertion.

### 6. Visible vectors and the lower bound on the log diagonal

On one block define
\[
          s_j=S^{-1/2}\sum_{i\ {\rm in\ block}}\chi(X_{j,i}),
                    \qquad f=m^{-1}\sum_{j=0}^{m-1}s_j ,
\]
with \(\chi\) the identity on the real line. These have mean zero by simultaneous sign reversal. Time stationarity gives \(\mathbb E[f s_0]=\mathbb E f^2\). For either model we can ensure
\[
 \begin{aligned}
  \int|df|^2d\eta&\le(1+C\varepsilon_M)/m,\qquad
     \mathbb E f^2\ge(1-C\varepsilon_M)/(m g),\\
  \mathbb E f^4&\le C/(m g)^2,\qquad
     \mathbb E s_0^2\le C/(t\mu).
 \end{aligned}                                                   \tag{18}
\]
For the real Gaussian the first two are equalities with zero errors by the normalized constant time mode. In the box the gradient square is \(1/m\). The second moment lower bound follows by domination of the unnormalized Gaussian integrand and the one-block partition comparison (12). The discarded Gaussian second moment is at most the full second moment times \(\sqrt{3}\) times the square root of the tail probability, by its Gaussian fourth moment. The one-block partition error \(C m/(tS)\) is \(o(\varepsilon_M)\) even up to \(L=M\). For the upper bounds apply (11) to \(f,f^2\) and to \(s_0\), using
\[
      \mathbb E s_0^2\le
          \frac1{tm}\sum_{j=0}^{m-1}
                       (\mu^2+4c\sin^2(\pi j/m))^{-1}
                            \le \frac C{t\mu}.
\]
The last estimate follows by comparison with the integral of \(1/(\mu^2+c' u^2)\) and \(m\mu\ge1\). These upper bounds also hold for the real Gaussian. All quantities in (18) at fixed size converge in the circular law to their box values as \(B_M\to\infty\), so the bounds persist with the indicated tolerances by enlarging \(B_M\).

Normalize \(f\) to \(f_0=f/\sqrt{\mathbb E f^2}\). Let \(Q\) project onto the nonconstant one-block eigenvectors of \(\mathcal L\) through \((1+\sqrt{\varepsilon_M})g\). The gap lower bound and the Rayleigh quotient in (18) give
\[
                  \|(1-Q)f_0\|_2^2\le C\sqrt{\varepsilon_M}.
\]
Indeed the spectral excess over the lower edge \((1-\varepsilon_M)g\) is at most \(C\varepsilon_M g\). Let \(v=Q f_0/\|Q f_0\|_2\). For the projection \(J_{\rm bl}^*\) onto the observed block at time zero, write \(a=J_{\rm bl}^* f_0\), \(a'=J_{\rm bl}^*v\). By Cauchy against \(s_0\),
\[
   \mathbb E a^2\ge\frac{\mathbb E f^2}{\mathbb E s_0^2}
             \ge c_2/\sqrt A,\qquad
   \mathbb E a^4\le C,\qquad \|a-a'\|_2^2\le C\sqrt{\varepsilon_M}.
\]
From here on take \(L\) fixed. Thus \(\mathbb E(a')^2\ge c_3/\sqrt A\). Also
\[
      \mathbb E\min((a')^2,1)\ge c_4/A .
\]
Indeed \((\mathbb E a^2)^2\le\mathbb E\min(a^2,1)\,\mathbb E(a^2+a^4)\). Clipping the absolute value at one is a contraction in \(L^2\), and \(\sqrt{\varepsilon_M}=o(1/A)\).

By the spectral expansion the one-block diagonal at scaled time \(x^2\) is at least \(1+e^{-(1+\sqrt{\varepsilon_M})x^2A}(a')^2\), using Cauchy on the indicated spectral subspace. The observation diagonal is the squared half-heat norm, so this inequality also follows by Bessel on the smoothed conditional law. Use \(\log(1+u)\ge(\log2)\min(u,1)\) for \(u\ge0\). The full diagonal factors across independent blocks, hence
\[
            H(x^2m^2/t)\ge
           \frac{c_5 N}{A}\exp[-(1+\sqrt{\varepsilon_M})x^2 A].
                                                               \tag{19}
\]
This proves the second line of (2). The clipping argument is needed for a lower bound on the **mean logarithm**.

### 7. Short scales for the ensemble capacity itself

Take \(n_*=\lfloor1/(4\mu)\rfloor\). Eventually \(1/(5\mu)\le n_*<m\). Within one block put
\[
      X=\sqrt{t\mu}\,s_0,\qquad
      Y=\frac{\sqrt{t\mu}}{n_*}\sum_{j=0}^{n_*-1}s_j .
\]
For the real Gaussian, (6) gives \({\rm Var}(X),{\rm Var}(Y)\le2/3\) and \({\rm Cov}(X,Y)\ge1/3\) eventually. Indeed the variance of \(X\) tends to \(1/2\), and the smallest covariance with the indicated individual sites in time is asymptotically at least \(e^{-1/4}/2\), since \(\omega/\mu\to1\). Thus
\[
 \mathbb E[\sin X\sin Y]
       =e^{-({\rm Var}(X)+{\rm Var}(Y))/2}\sinh({\rm Cov}(X,Y))
                   \ge e^{-2/3}/3 > 1/8.
\]
By (13), boundedness and then convergence in \(B_M\), we may require \(\mathbb E[\sin X\sin Y]\ge1/8\) also for the compact law. The functions agree on the central box.

Use a fair binary label with field likelihoods \(1\pm\sin Y/2\). They are positive and normalized by symmetry, with pointwise mean one. For \(|s|<1\), \(((1+s)\log(1+s)+(1-s)\log(1-s))/2\ge s^2/2\) by two derivatives. The observed information is at least
\[
    \tfrac18\mathbb E|\mathbb E[\sin Y\mid X_0]|^2
             \ge \tfrac18(\mathbb E[\sin X\sin Y])^2
             \ge 1/512 .
\]
Here \(X_0\) denotes the observed spatial field. Since \(|\chi'|\le2\), \(|dY|^2\le4t\mu/n_*\le20g\), so each square-root likelihood energy is at most \(20g/8\). For \(x^2 A\le1/4096\) the difference is greater than \(1/1024\). Use independent labels on the \(N\) blocks. Product likelihoods preserve the exact barycenter, and the energies and informations add. This proves the last line of (2).

For the other direction the real Gaussian and the central circular box have the logarithmic Sobolev bound
\[
             {\rm Ent}_\eta h\le(2/g)\int|d\sqrt h|^2d\eta
                                                               \tag{20}
\]
for normalized positive likelihoods. We recall a proof to make the boundary issue precise. On Euclidean space take a smooth potential with Hessian between \(g I\) and a finite constant times the identity. Its equilibrium semigroup \(P_s\) with diffusion coefficient \(\sqrt2\) and drift minus the gradient has derivative flow of norm at most \(e^{-g s}\), by differentiating the flow for a common driving path. The bounded Hessian ensures a globally Lipschitz drift. Weighted Cauchy gives
\[
           |dP_s h|^2/(P_s h)
                        \le e^{-2gs}P_s(|dh|^2/h).
\]
For smooth bounded Lipschitz \(h\) bounded below by a positive number, entropy has derivative \(-\int |dP_s h|^2/(P_s h)\) by integration by parts. The entropy tends to zero by coupling with a stationary initial condition using the same noise and distance contraction. Invariance follows by integration by parts for the gradient drift, with the Gaussian tails from uniform convexity. Integrating gives (20). The real Gaussian case for bounded likelihoods of finite energy follows by approximating the square root with compactly supported smooth cutoffs and a small positive constant, then normalizing. Finite label priors guarantee bounded likelihoods.

For the central box, on every temporal and internal spatial edge extend the function \(1-\cos z\) beyond \(|z|=2\delta\) by matching value and first derivative with second derivative \(c\) on the two tails. Retain each edge coefficient and the quadratic on-site potential everywhere. Add \(l\sum_i (|x_i|-\delta)_+^2\) in all space-time coordinates. These potentials have the same lower Hessian bound (9) and for each \(l\) a finite upper bound, in the weak sense. Smooth by convolution with an even compact mollifier and pass first to the limit in the smoothing and then \(l\to\infty\). Uniform convexity and symmetry give an integrable Gaussian majorant after subtracting the potential value at zero. For the circular likelihoods one can use their smooth periodic extensions, bounded and bounded away from zero at fixed size. Dominated convergence in (20), normalizing for each law, proves the required box inequality.

It would be insufficient to deduce (20) for every finite exterior penalty from convergence of the low spectrum. Instead let \(R_0\) be the finite discrete rectangle label recording which of the central, left and right intervals contains each angle. Condition on each rectangle with probability \(p_R\), ignoring boundaries of measure zero. For the central rectangle use (20). On each other rectangle, with its conditional density and reflecting boundary, use at \(\theta_*=2/g\)
\[
 I(C:U_{\rm full}\mid R_0=R)
   \le\theta_*\bar E_R+\log{\rm Tr}\,e^{-\theta_*\mathcal L_R}.
                                                               \tag{21}
\]
Here \(U_{\rm full}\) denotes the whole field and \(\bar E_R\) the conditional ensemble energy. To verify (21), the half-heat is Hilbert–Schmidt by (17). If \(d_R(u)\) is the squared row norm of half-heat, then \(d_R\ge1\) almost everywhere since constants are preserved. For each conditional likelihood \(h\), \(|P_{\theta_*/2}f|^2\le d_R\|f\|_2^2\), hence \(\|M_{\sqrt{h/d_R}}P_{\theta_*/2}\|\le1\). The logarithm argument of Section 3 now bounds \({\rm Ent}(h)\) by its energy times \(\theta_*\) plus \(\int h\log d_R\). This applies on the Neumann form domain, with no boundary derivative condition on \(h\). Average using the conditional barycenter, and apply Jensen to \(\log d_R\) to obtain (21).

Conditional likelihoods are \(h_i\) divided by their conditional means. The updated priors multiply by those means, so \(\sum_R p_R\bar E_R=\bar E\) exactly. The information chain rule, (20) and (21) give
\[
      \Gamma(\theta_*)\le {\rm Entropy}(R_0)
        +\sum_{R\ne\Omega_m}p_R
                 \log{\rm Tr}\, e^{-\theta_*\mathcal L_R}.
\]
At each fixed size the traces on the right are bounded independently of \(B_M\) by (17). There are only finitely many rectangles, and the probability outside the central cube tends to zero. Require this error to be at most \(M^{-1}\) when selecting \(B_M\). This is the final requirement on (4). In the real model (20) already gives \(\Gamma(\theta_*)=0\). By monotonicity this proves the remaining line of (2).

For comparison take \(h=1/160\), \(J_0=\lceil4\log_{3/2}m\rceil\) as in YM-R301. In the first tuning \(h/J_0=o(1/\sqrt A)\) at fixed \(L\). In the second at \(L=L_0\), \(\sqrt A/\log M\to3/4\), so again \(h/J_0\le1/(128\sqrt A)\) eventually. Hence even with the smaller capacity,
\[
 \frac1h\int_{h/J_0}^{h}\log(1+\Gamma(x^2m^2/t))\,dx
       \ge \frac{\log(1+N/1024)}{128h\sqrt A}.
                                                               \tag{22}
\]
This diverges in the first case and has positive lower limit in the second. The estimate comes from explicit finite ensembles, without invoking the contrapositive of the profile criterion.

### 8. How many low modes are visible?

Let
\[
          \mathcal N(R)={\rm Tr}_0\big(J^*{\bf1}_{P\le R}J\big)
\]
omit the constant, as in YM-R302. At each fixed \(R\), even the full nonconstant count vanishes eventually at fixed \(L\) by the gap. Both controls satisfy the following logarithmic bound with sharp uniform power \(p=2\alpha-1\).
\[
           \log(1+\mathcal N(R))
                     \le C R/\log^p(2+R),\qquad R\ge1.             \tag{23}
\]
For \(R\le m^{20}\), the left side is bounded by the full log count, at most \(2R\log(1+D)/A\) by (15) and the soft-wall comparison. Use \(M\le m\le M^2\) and \(A\gtrsim L^2(\log M)^{2\alpha}\) to get (23), uniformly for \(1\le L\le M\). Above \(m^{20}\), (17) gives (23), since \(m^4(m^9+\log(1+R))\le C R/\log(2+R)\) there.

For sharpness work at any one fixed \(L\). In each of \(k_*\) distinct blocks take the low vector \(v\) of Section 6, and put the constant in the others. All such products are orthonormal, lie in the nonconstant spectral subspace through \(2k_* A\), and have squared conditional projection at least \((c_3/\sqrt A)^{k_*}\). The generators add and the time-zero observations factor. A trace over this orthonormal subset therefore gives
\[
       \mathcal N(2k_*A)\ge
                  \binom{N}{k_*}(c_3/\sqrt A)^{k_*}.              \tag{24}
\]
For \(k_*=\lfloor\sqrt N\rfloor\) and \(R=2k_* A\), the logarithm on the left of (23) is at least \(c_L k_*\log N\) since \(\binom{N}{k_*}\ge(N/k_*)^{k_*}\). This is at least \(c'_L R/\log^{2\alpha-1}(2+R)\) as \(\log R\asymp\log M\). Thus no larger power in (23) works, even when counting only modes visible at one slice.

The real Gaussian example also works with coefficient one in place of \(S^2\) on **all** internal spatial edges. Indeed every nonconstant spatial mass is then at least \(2/k^3\), so its thermal exponent \(m v\) is at least \(c L k\). This absorbs the polynomial mode count in (5). The smallest scaled transverse energy is at least \(4L^2 k^2\), so in the proof of the upper heat threshold one can replace \(D e^{-y^2m^2S}\) by \(D e^{-4y^2 L^2 k^2}\). This still vanishes at the stated threshold for fixed \(L\). Equations (15), (17) and (23) use only the gap in the Gaussian case. All one-block lower bounds use the unchanged constant spatial coordinate. For (7), the transverse masses are bounded above by a common constant and the adjacent information of such a mode is at most \(C+\tfrac12\log_+(1/\nu)\) by (6). For a nonzero spatial index \((j_1,j_2,j_3)\) in the open cube, let \(j\) be the largest component. The mass is at least \(2j/k^3\) and there are at most \(C j^2\) such indices. The sum of \(j^2(1+\log(k^3/j))\) from \(1\) to \(k^3-1\) is \(O(k^9)\), by grouping \(j/k^3\) in dyadic intervals. Thus the transverse information costs \(O(V)\), still within \(12V\log(1+t)\) eventually. This variant has equal temporal and internal spatial quadratic strengths, with the block boundaries left open. The compact partition comparison (12) uses the larger internal strengths.

### 9. A converse confined to real Gaussian products

Take any real Gaussian product of the type in Section 2, with arbitrary positive masses \(\nu_i\), common kinetic coefficient \(t\), and at most polynomially many spatial normal coordinates in \(m\). An orthogonal change of spatial coordinates preserving the full observation is harmless. Put \(A_i=m^2\nu_i^2\). Suppose (23) holds with common \(p>1\) and constant \(C\). Assume also the disappearance of each fixed visible cutoff, either along a sequence with \(m\to\infty\) or in the iterated sense
\[
             \lim_{L\to\infty}\limsup_{M\to\infty}
                         \mathcal N(R)=0\qquad(R\ge1).
\]
In the latter case the growth hypothesis holds on a common family containing all sufficiently large eligible \(L\) and all sufficiently fine meshes for each. Then \(K_m\to0\) in the corresponding sense.

For mode \(i\) the standardized temporal constant coordinate \(Y_i\) is an eigenvector at scaled energy \(A_i\). Its squared projection onto the observed slice is
\[
       w_i=\left(\sum_{j=0}^{m-1}
                \frac{\nu_i^2}{\nu_i^2+4\sin^2(\pi j/m)}\right)^{-1}
                \ge \frac{c}{1+\sqrt{A_i}} .                      \tag{25}
\]
Indeed Gaussian conditional expectation is linear, and (25) is the ratio of the constant Fourier contribution to the total variance at time zero. Bound the sum using \(\sin(\pi j/m)\ge2\min(j,m-j)/m\) and comparison with the integral of \(A_i/(A_i+16u^2)\). In particular the smallest \(A_i\) must diverge in the stated sense. The latter fact also follows if one assumes just vanishing of \(\Gamma(x^2m^2/t)\) at every fixed \(x>0\) in place of fixed-cutoff vanishing. Use \(1\pm\sin Y_i/2\) and test against the sine of the standardized time-zero coordinate. Their sine covariance is \(e^{-1}\sinh(\sqrt{w_i})\). The calculation of Section 7 gives
\[
     \Gamma(x^2m^2/t)\ge \tfrac18(e^{-2}w_i-x^2 A_i).
\]
At bounded \(A_i\) choose a sufficiently small positive fixed \(x\). Vanishing of the larger \(H\) or of the full trace excess suffices as well.

For \(B\ge1\) put \(n(B)=\#\{i:A_i\le B\}\), and write \(n=n(B)\). We claim
\[
                 \log(1+n)\le C' B^{1/(p+1)}.                    \tag{26}
\]
For bounded \(n\) there is nothing to prove. For \(k_*=\lfloor\sqrt n\rfloor\), the products in (24) now give
\[
   \log(1+\mathcal N(k_* B))
        \ge k_*\big(\log(n/k_*)-\log((1+\sqrt B)/c)\big).
\]
If \(\log n\le C_1\log(2+B)\) for a sufficiently large fixed \(C_1\), (26) follows directly. Otherwise this lower bound is at least \(k_*\log n/4\). Apply (23) and \(\log(2+k_* B)\ge c'\log n\) to get (26).

For \(\nu_i\le1\), the exponential in (5) is at most \(\exp(-c\sqrt{A_i})\). Its tail above \(B\) is uniformly bounded by
\[
     \sum_{j\ge\lfloor B\rfloor}
        \exp\big(C'(j+1)^{1/(p+1)}-c\sqrt j\big),
\]
which tends to zero since \(p>1\). For \(\nu_i>1\) the polynomial count times \(e^{-c m}\) tends to zero. The bounded-energy part disappears by (25), and \(\log((1+u)/(1-u))\le4u\) for \(0\le u\le1/2\). Formula (5) proves the converse.

There are two different endpoint statements at \(p=1\).

* At fixed \(L=L_0\) the second tuning in (3) realizes every prescribed finite limit \(\kappa>0\), together with the common bound at \(p=1\). At larger \(L\) that particular family recovers \(K_m\to0\). Its fixed-\(L_0\) failure alone would not disprove a criterion allowing the choice of a larger multiplier.
* If the spatial masses may be specified separately at each multiplier, the real product with \(\omega=\log(2N/\kappa)/m\) has \(K_m\to\kappa\) at **every** fixed \(L\). Here \(A\asymp(\log m)^2\) uniformly for \(1\le L\le M\) and the other modes in the original block model have masses at least \(\sqrt S\). The Hermite count (15), (17) and the upper trace estimate of Section 5 give (23) at \(p=1\) and vanishing at every fixed positive heat fraction. This variant changes the spatial potential with the multiplier even at a fixed fine mesh. For every \(p<1\) in (23), the first tuning of (3) with \(2\alpha-1\ge p\) already gives failure at all multipliers without that extra variation.

One can see the effect of a linkage across sizes in a restricted Gaussian class. Suppose all multipliers use identical lists of masses at a fixed mesh up to replication by \(L^3\), starting at \(L=1\). If (23) at \(p=1\) holds at \(L=1\) and each fixed visible cutoff disappears there, (26) gives a base count at most \(\exp(C'\sqrt B)\). At fixed \(L\) the base energy \(B\) is multiplied by \(L^2\), so the previous shell sum for masses below one is bounded using \(L^3\exp(C'\sqrt{j+1}-cL\sqrt j)\) in each base shell. For every sufficiently large fixed \(L\) this is summable and the low shells disappear. This proves recovery there. It explains why the multiplicity convention matters at the borderline. No such replication assumption is made for interacting gauge fields.

## Not done / not checked

GAP: The spatial interaction and the symmetry of the Wilson law could impose further control on the spectrum or on which low modes can coexist. The examples have prescribed block stiffness and no Gauss constraint. They rule out extracting a positive lower bound at a fixed heat fraction from a thermal defect by the displayed general lift and transfer properties alone. The product converse does not extend here to the interacting case. No bound on the actual Wilson profile or seed is obtained.

## Resume here

Check the two uses of the exterior rectangles separately. The low-index spectral comparison in Section 5 is needed for the trace and projected eigenvectors. Section 7 uses the true ensemble barycenter to control information on rare rectangles even with arbitrary label counts. For a possible interacting converse, the unproved input is an efficient replacement for the independent products in (24) and (25), or another way to deduce a thermal count from a visible one.
