# YM-SEED71qvzr. Weighting the pair heat spectrum by the observed slice

## Result

Use SEED71qvzp with the same trial v, \(L,\mathcal G,\rho\), pair diffusion H and ambient dimension \(p=12N\). At a pair point \(w=(x,y)\), put
\[
  b_t(w)=(1-t)x+ty,\qquad \sigma_t^2=t(1-t)/\beta,\qquad
  n_t(z)=\int\phi_{\sigma_t^2}(z-b_t(w))\,d\rho(w).
\]
Here \(\phi_c\) is the Gaussian density with covariance \(cI\). Take \(0\le a<1/2\), set \(I=(a,1-a)\), and write
\[
         l=1-2a,\qquad s=\frac{ml}{2\beta},\qquad q=e^{-2ml\gamma_*}.
\]
Let \(\psi_j,\lambda_j\) denote a real orthonormal invariant eigenbasis of H and the corresponding eigenvalues, starting with \(\psi_1=1,\ \lambda_1=0\). Define
\[
 \begin{split}
     B_{jt}(z)&=\int\psi_j(w)
             \phi_{\sigma_t^2(1+q)}(z-b_t(w))\,d\rho(w),\\
     A_j(t)&=\int |B_{jt}(z)|^2/n_t(z)\,dz,\qquad
     D_q=\left(\frac{1+q}{1-q}\right)^{p/2}.
 \end{split}
\]
I obtain
\[
 \boxed{\quad
    S_m^{\mathcal G}\le L^m
       \left\{\frac{D_q}{l}\int_I\sum_{j\ge1}
                    e^{-s\lambda_j} A_j(t)\,dt-1\right\}.
       \quad}                                                      \tag{1}
\]
The displayed bracket has value at most \((1-q)^{-p}\operatorname{Tr}_{\mathcal G}e^{-sH}-1\), so one can retain the improvement without paying a larger guaranteed cost. At \(q=0\) the weights in the formula for \(A_j\) become the squared norms of the conditional projections of the pair eigenfunctions onto the noisy intermediate observation. For finite q use the broadened Gaussian in the numerator only.

Section 4 gives an example in the actual finite Wilson geometry where the full heat trace can be forced arbitrarily large by a poor choice of trial with arbitrarily accurate pointwise upper ratio. The weighted expression converges to the one for the original trial at each fixed cutoff. This distinguishes the two tests even for smooth gauge-invariant inputs.

## Labels

**Conjectured** pending independent review. **Source-claims** for SEED71qvzp. The weighted projection and the narrow trial example arose in a parallel analysis of possible failures of the full heat bound. The PI and author-side readers verified the joint projection, Gaussian comparison, rotating coupling and varying-measure argument. All calculations here are at finite regulator unless an additional family of regulators is specified.

## Evidence and dependencies

~~~sh
N=docs/plans/yang-mills-mass-gap/notes
git show df1a78c8f:"$N/YM-SEED71qvzp-pair-heat.md"
~~~

### 1. Compressing before taking the trace

Retain only I in the nonnegative right side of SEED71qvzp (5). By the same ordered-energy argument followed by scalar Jensen in t, this gives
\[
       \sum_{i>1}\xi_i^m
         \le l^{-1}\int_I\left(\sum_i e^{-s\mu_i(t)}-1\right)\,dt .
\]
For fixed t let \(J_t f(w,G)=f(b_t(w)+\sigma_t G)\) be the isometry into the pair times standard Gaussian. Take the invariant eigenvectors of the ambient form at t. For each, its energy dominates the energy of its lift for \(H+4\beta\gamma_*{\cal N}_G\) by the form calculation in SEED71qvzp §3. Apply spectral Jensen to each lifted vector, with the decreasing convex exponential. Summing gives
\[
         \sum_i e^{-s\mu_i(t)}
            \le\operatorname{Tr}_{\mathcal G}
              J_t^*(e^{-sH}\otimes q^{{\cal N}_G})J_t .            \tag{2}
\]
This keeps the subspace of functions of the observed linear combination. A trace over the full pair times Gaussian would include additional degrees of freedom.

Write \(k_s(w,w')\) for the heat kernel of H with respect to \(\rho\). It is smooth and nonnegative. Let \(\Phi_{q,t}(u,v)\) be the joint Lebesgue density of two centered Gaussian vectors with individual covariances \(\sigma_t^2 I_p\) and cross covariance \(q\sigma_t^2 I_p\). This is the stationary two-point law of the scaled number-operator semigroup, as follows for instance by its Hermite generating function. The right side of (2) is the group average of
\[
      \int\!\!\int k_s(w,w')
          \int\frac{\Phi_{q,t}(z-b_t(w),g z-b_t(w'))}{n_t(z)}
                    \,dz\,d\rho(w)d\rho(w').                       \tag{3}
\]
Indeed the numerator integrated against the pair kernel gives the joint observation density. Divide at both endpoints by the one-point density for the kernel on \(L^2(n_t\,dz)\), then integrate its twisted diagonal. For a direct trace justification use the half-time factor. Condition on the middle pair and the middle Gaussian, take two independent copies of the half-time evolution and multiply their observation densities. Squaring the half-time kernel gives the ordinary Hilbert–Schmidt norm and pairing with the group translate gives (3). The finite integrals are justified by the bound below. All group actions on the observations are orthogonal and preserve \(n_t\).

The largest eigenvalue of the joint covariance is \((1+q)\sigma_t^2\). Comparing its density to independent Gaussians with that covariance gives
\[
       \Phi_{q,t}(u,v)\le D_q
          \phi_{(1+q)\sigma_t^2}(u)\phi_{(1+q)\sigma_t^2}(v).
\]
This comparison uses positivity of (3) before spectral expansion. In the independent expression, rotate the second pair variable by \(g^{-1}\) and average. This projects the pair heat kernel onto \(\mathcal G\)-invariants. For each z the resulting quadratic form on
\(w\mapsto\phi_{(1+q)\sigma_t^2}(z-b_t(w))\)
has the positive spectral expansion in (1). This proves (1) by monotone integration, since \(u_i\le L\xi_i\) for the excited transfer levels. In particular only here can one keep just the invariant pair eigenfunctions.

### 2. Weight and tail controls

Cauchy with the original Gaussian kernel inside \(n_t\) gives
\[
             A_j(t)\le(1-q^2)^{-p/2} .                             \tag{4}
\]
Indeed integrate the squared broadened Gaussian divided by its original version with the same center. The resulting density is \((1-q^2)^{-p/2}\phi_{\sigma_t^2(1+q)/(1-q)}\). Equation (4) proves the claimed comparison of upper bounds, handles the constant and makes the trace calculation finite for every t.

For an estimate on **all** weights before any heat decay, apply Bessel inside the z integral. After division by \(n_t\), bound the ratio of the two integrals by the supremum of the pointwise ratios. Every center lies in \([-1,1]^p\). The integral of the supremum of a one-dimensional Gaussian density of standard deviation d over these centers is \(1+\sqrt{2/\pi}/d\). It follows that
\[
       \sum_j A_j(t)\le(1-q^2)^{-p/2}
                    (1+\sqrt{2/\pi}/\sigma_t)^p .                  \tag{5}
\]
For \(a>0\), in the bracket of (1) the entire tail with \(\lambda_j>R\) thus costs at most
\[
          e^{-sR}(1-q)^{-p}
                 (1+\sqrt{2\beta/(\pi a(1-a))})^p .
\]
This explicit bound can be large. It counts no raw multiplicity above R.

There is also a local estimate. For a measurable set E of pair points and any orthonormal family supported there, the sum of its unheated weights is at most
\[
  (1-q^2)^{-p/2}
      \int_E\left[\int
      \exp\left(-\frac{|b_t(w)-b_t(w')|^2}{(1-q)\sigma_t^2}\right)
                                      d\rho(w')\right]^{-1}d\rho(w). \tag{6}
\]
To prove this, apply Bessel after restricting the broadened observation kernel to E. For a fixed w the inverse of
\(\int\phi_{(1+q)\sigma_t^2}(z-b_t(w))^2/n_t(z)\,dz\)
is concave in the positive denominator \(n_t\). Indeed it is the infimum of \(\int f^2 n_t\) over f with integral one against that broadened density. Apply concavity to the mixture and complete the Gaussian square. The estimate distinguishes the mass of a small trapping region from the mass of nearby pairs having a similar observation.

### 3. A coupling criterion at the same time

One can dispense with the eigenbasis in (1). Sample \(w_0\sim\rho\). Conditional on it let W have the half-time diffusion law at \(s/2\) started at a uniform group translate of \(w_0\). Couple this with \(W'\) of law \(\rho\) at every \(w_0\). Use a jointly measurable family of couplings in t and the start. Pointwise upper bounds valid at each t can also be integrated using any measurable upper envelope. The weighted spectral sum in (1) equals
\[
         E_{w_0}\int
        \frac{(E[\phi_{(1+q)\sigma_t^2}(z-b_t(W))\mid w_0])^2}
                   {n_t(z)}\,dz
\]
by the semigroup property and the commuting group projection. Use the two Gaussian components at \(W,W'\) in numerator and denominator. Cauchy over the conditional coupling followed by Gaussian integration yields
\[
   S_m^{\mathcal G}\le L^m\left\{
      \frac{(1-q)^{-p}}l\int_I E
       \exp\left(\frac{\operatorname{dist}_{\mathcal G}
                         (b_t(W),b_t(W'))^2}{(1-q)\sigma_t^2}\right)
                                  \,dt-1\right\}.                 \tag{7}
\]
Here \(\operatorname{dist}_{\mathcal G}(x,y)=\min_g|x-gy|\). To use this distance first align the second output by a minimizing group element, then rotate the two outputs by one fresh common Haar element. This preserves both required marginals since they are separately invariant conditional on \(w_0\). Equivalently use measurable approximate minimizers from finite nets and pass to the limit with t fixed. The mean in (7) is over true starts, with the same conditional marginals. Small ordinary distance alone is insufficient because of the exponential.

### 4. Artificial slow states can disappear from the weighted trace

Fix a finite Wilson box and \(\beta,\gamma,a\) with \(a>0\). Keep the pair metric independent of v. Start at the positive invariant Perron function \(\psi\). Choose any prescribed finite integer k. We construct smooth positive invariant \(v_j\) with all the following properties.
\[
 \begin{split}
     &\sup Tv_j/v_j\longrightarrow\lambda ,\\
     &\liminf_j\operatorname{Tr}_{\mathcal G}
                          e^{-sH_{\rho_j,\gamma}}\ge k+1,\\
     &\text{the weighted expression inside braces in (1) converges}\\
     &\text{to its value at the Perron function.}
 \end{split}                                                       \tag{8}
\]
All constants in this example can depend on the fixed regulator and k. Choosing a different sufficiently small scale for each k also gives a sequence with full heat trace tending to infinity and weighted bound converging at that fixed cutoff. The ratio condition is one-sided. At the bump centers the ratio itself tends to zero since the numerator stays bounded. There is no claim that the short-cylinder choice in SEED71qvzp has this pathology.

Use three spatial plaquette prices with mutually disjoint link supports, also disjoint from the half translates. Assume the box fits them. Average each with its half translate, obtaining an invariant three-vector \(c(x)\). Each original price is \(1-\operatorname{Re}U_f\) of a Haar holonomy under the reference measure. By independence and convolution the reference density of c is bounded above and below by positive constants on a fixed compact interior cube of \((0,2)^3\). Pick k distinct centers inside. Use disjoint smooth bumps \(h_i(x)\) of c, in \([0,1]\), supported in the \(\epsilon\)-balls around the centers, equal to one on their half-sized balls. The integrals and support masses are comparable to \(\epsilon^3\). Let \(\eta\downarrow0,\ \epsilon=\eta^2\) and put
\[
             v_\eta=\psi(1+\eta\epsilon^{-3}\sum_i h_i).
\]
The ground transition has a bounded density against Haar at this fixed box. Thus \(\sup Tv_\eta/v_\eta\le\lambda(1+C\eta)\), and the ratio is at least \(\lambda\) somewhere by the ground-state test. The resulting pair law dominates \(c_\eta\rho\) where \(\rho\) is the original one and \(c_\eta\to1\). Indeed \(c_\eta\) is the reciprocal normalizer after inserting both bump factors, so \(1-c_\eta=O(\eta)\) by the bounded two-slice density and the two independent Haar integrations.

Each bump set has new first marginal mass at least \(c'\eta\). Use k invariant scalar plateau functions of the first raw slice, equal to one on the supports, dropping to zero between radii \(2\epsilon\) and \(3\epsilon\). Their supports are disjoint. Wherever each gradient is nonzero the first marginal has bounded density, since all the original bumps there vanish. The energy of each plateau is \(O(\epsilon)\) by its \(O(\epsilon^{-1})\) gradient on \(O(\epsilon^3)\) volume. The total support mass is \(O(\eta)\), so the centered span has variance bounded below by \(c''\eta\) times the squared coefficient norm. Min–max gives k invariant excited diffusion eigenvalues at most \(C\epsilon/\eta\). This proves the second assertion in (8).

For the last assertion use the following continuity fact. On a fixed compact manifold let smooth probability measures \(\rho_j\ge c_j\rho,\ c_j\to1\), use one fixed smooth elliptic form metric, and write \(H_j,H\) for the corresponding weighted diffusion operators. For fixed smooth f and \(0\le t\le s\),
\[
              \|e^{-tH_j} f-e^{-tH}f\|_{L^2(\rho_j)}
                    \le C_{s,f}\sqrt{1-c_j}.                       \tag{9}
\]
Indeed put \(u=e^{-tH}f,\ v=e^{-tH_j}f-u\). In the weak equation for v tested on v the forcing is minus the integral of
\(v\partial_t u+\langle\nabla v,\nabla u\rangle_{\rm metric}\)
against \(\rho_j-c_j\rho\), since the term with \(\rho\) is zero. The derivatives of u are uniformly bounded on this fixed interval, and the residual measure is positive of mass \(1-c_j\) and dominated by \(\rho_j\). Cauchy and Young give
\(\partial_t\|v\|_2^2+\mathcal E_j(v)\le C\|v\|_2^2+C_{s,f}(1-c_j)\). Integrate from zero.

Apply (9) to the group average of \(w\mapsto\phi_{(1+q)\sigma_t^2}(z-b_t(w))\) at fixed z,t. Each quadratic form in §1 converges, since the measures also converge in total variation. The denominators converge pointwise. Uniformly for \(t\in I\) the squared-kernel expression divided by \(n_t(z)\) is bounded by an integrable Gaussian envelope with constants depending on the fixed cutoff and a. Indeed centers lie in a fixed bounded set, and \(1+q<2\). For instance outside a fixed large ball the exponent is at most
\(-[(1+q)^{-1}-1/2]|z|^2/\sigma_t^2+O(|z|+1)\).
Dominated convergence proves (8).

## Not done

**GAP.** The weighted sum requires control of the excited pair heat response to the indicated functions of the actual intermediate observation. It need not follow from a small ordinary probability of atypical slices. No thermal threshold crossing on a physical family or continuum mass bound has been obtained.
