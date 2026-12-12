# YM-R219 | A smooth chain with nearly complete retention of relative entropy

## Result

There are smooth nearest-neighbor Gibbs laws on products of unit circles for which the ordinary Poincaré coefficient \(C_P\) is bounded, the mixed-time Hessian row bound is \(t=O(n^{3/2})\), and an input at time zero retains a fraction tending to one of its relative entropy at time \(n\). Thus \(n/\sqrt{t C_P}\to\infty\) need not produce contraction in relative entropy.

There is also a version with mixed-time Hessian row bound \(t_n=a\log n\), for any \(a>0\), and \(C_P=O(n^{3/2}/t_n)\). This version uses a growing number of circles on each layer and very strong interactions **within** a layer. Both examples have local time interactions and can be placed on a ring of length \(2n\) with an inactive return arc.

## Labels

**conjectured**. Paper comparison for the general inference from the hypotheses of a separated covariance estimate such as YM-R198. The ordinary Poincaré inequality, the mixed-time row bound and compact smooth spins are the inputs being tested. The examples lack the isotropic Wilson action and its gauge symmetry. No measurement or formal replay.

## Evidence

### 1. A rare input and a directed cost

Use normalized Haar \(d\sigma=d\theta/(2\pi)\) on each unit circle with \(-\pi\le\theta\le\pi\), identifying the endpoints. First take the Lipschitz function
\[
   q(\theta)=\min\{1,\max\{0,3|\theta|/\pi-1\}\}.
\]
The low arc \(L=\{q=0\}\) and the high arc \(H=\{q=1\}\) each have probability \(1/3\). The pushforward of \(3\sigma\) under \(q\) is the sum of the atoms of mass one at zero and one and Lebesgue measure on \((0,1)\).

On the chain \(0,\ldots,n\) put \(u_i=q(\theta_i)\) and define
\[
 \begin{split}
   K&=n^{5/4},\qquad J=n^{3/2},\\
   E(u)&=8\sum_{i=0}^n u_i + K u_n
                  +J\sum_{i=0}^{n-1}u_i(1-u_{i+1}),\\
   d\mu&=Z^{-1}e^{-E(u)}\,d\sigma^{\otimes(n+1)} .
 \end{split}                                                       \tag{1}
\]
Constants below are independent of \(n\) for all sufficiently large \(n\). We will smooth the law after obtaining uniform estimates. The directed term makes a transition from high to low costly. The small field favoring low values at every site helps to control the unconditioned variance.

For \(0\le i\le n\), \(0\le w\le1\), set
\[
  R_i(w)=3^i\int
     \exp\left(\sum_{j<i}
       \left[\mathbf1_{\{u_j>0\}}-8u_j-Ju_j(1-u_{j+1})\right]\right)
                \prod_{j<i}d\sigma(\theta_j),\qquad u_i=w .
\]
Here \(R_0=1\). These weighted integrals satisfy
\[
                         \sup_{i\le n,w}R_i(w)\le c_1 .             \tag{2}
\]
Indeed, with \(a_w=8+J(1-w)\),
\[
  R_{i+1}(w)= R_i(0)+e^{1-a_w}R_i(1)
                         +e\int_0^1 e^{-a_w z}R_i(z)\,dz .
\]
Let \(m_i=\sup_w R_i(w)\), \(r_i=R_i(0)\). Then \(m_{i+1}\le r_i+\rho m_i\) for \(\rho=e(e^{-8}+1/8)<1\), whereas \(r_i\le r_{i+1}\le r_i+c m_i/J\) by taking \(w=0\). Induction gives \(m_i\le r_i/(1-\rho)\) and \(r_i\le(1+c/(J(1-\rho)))^i\), proving (2). It follows by discarding the extra positive weights in \(R_n\) and integrating the last spin that
\[
             3^{-(n+1)}\le Z\le c_1\,3^{-n}.                       \tag{3}
\]
The lower bound uses the all-low box.

Consider the input event \(A=\{\theta_0\in H\}\) and the distant event \(B=\{q(\theta_n)\ge1-\epsilon_n\}\), where \(\epsilon_n=n^{-1/8}\). Then
\[
 \begin{split}
    \log(1/\mu(A))&\le K+8(n+1)+\log(3c_1),\\
    \mu(B)&\le 3c_1 e^{-K(1-\epsilon_n)},\\
    \mu(B^c\mid A)&\le
             3^{n+1}\exp\{K+8(n+1)-J\epsilon_n\}=o(1).             \tag{4}
 \end{split}
\]
For the first inequality the all-high box has unnormalized mass \(3^{-(n+1)}e^{-K-8(n+1)}\). The second uses (2) at \(n\) and (3). For the third, \(\sum_{i<n}u_i(1-u_{i+1})\ge u_0-u_n\) by \(0\le u_i\le1\). On \(A\cap B^c\) this gives at least \(\epsilon_n\). In the conditional probability the normalizer cancels exactly. With integration against product **probability** Haar,
\[
  \mu(B^c\mid A)
  =\frac{\int_{A\cap B^c} e^{-E}}{\int_A e^{-E}}
  \le \frac{e^{-J\epsilon_n}}{3^{-(n+1)}e^{-K-8(n+1)}} .
\]
The numerator uses just the upper bound one on the product Haar mass of the event. Now \(J\epsilon_n=n^{11/8}\) dominates \(K\) and \(n\).

Take the law \(\nu=\mu(\cdot\mid A)\). Its input divergence is \(\log(1/\mu(A))\). The divergence at \(\theta_n\) is at least the binary divergence on \(B\), hence at least
\(\nu(B)\log(1/\mu(B))-\log 2\). By (4) and data processing,
\[
              \frac{D_{\rm KL}(\nu_{\theta_n}\Vert\mu_{\theta_n})}
                            {D_{\rm KL}(\nu\Vert\mu)}\longrightarrow1 .
                                                                    \tag{5}
\]
Both divergences are asymptotic to \(K\). The calculation persists for any law on these spins whose density relative to \(\mu\) is bounded above and below by fixed positive constants, using that law's own conditioning and reference in (5). Each probability bound changes by at most a fixed factor.

### 2. A uniform Poincaré coefficient

We prove
\[
               \operatorname{Var}_{\mu} f
                  \le c_2\sum_{i=0}^n\int|\partial_i f|^2d\mu       \tag{6}
\]
for smooth \(f\) with the metric of unit circles. Start from \(\theta\) with law \(\mu\). For each \(i\), if \(u_i>0\) replace \(\theta_i\) by an independent uniform sample \(z_i\) from \(L\). Otherwise keep \(z_i=\theta_i\). The final \(z\) has product law \(\sigma_L^{\otimes(n+1)}\), where \(d\sigma_L=3\mathbf1_L d\sigma\). Indeed conditional on the active set \(\{i:u_i>0\}\) and all active values, the remaining angles already have independent uniform low laws, because (1) is constant in their positions within \(L\).

Clear the active positions in increasing order. Write
\[
 \Delta_i=f(z_{<i},\theta_i,\theta_{>i})-f(z_{<i},z_i,\theta_{>i}),
 \qquad k_i=\#\{j<i:u_j>0\}.
\]
For an inactive position \(\Delta_i=0\). Cauchy–Schwarz over the active steps gives
\[
     |f(\theta)-f(z)|^2
            \le(1-e^{-1})^{-1}\sum_{i:u_i>0} e^{k_i}|\Delta_i|^2 .
\]
We estimate the mean of a term at \(i\). After fixing the original tail \(\theta_{\ge i}\), the weighted integration over \(\theta_{<i}\), together with the earlier replacements, gives the factor
\[
                3^{-i}R_i(u_i)\,d\sigma_L^{\otimes i}(z_{<i}).
\]
This follows by conditioning on the earlier active set and its values as above. The factor \(3^{-i}\) cancels the density \(3^i\) of the new low prefix against unrestricted Haar on that box. Bound \(R_i\) by (2). The remaining action is exactly the energy with the prefix low. The only dependence on \(\theta_i\) now has weight \(e^{-b q(\theta_i)}\) with \(b=8+J(1-u_{i+1})\) for \(i<n\) and \(b=8+K\) at \(i=n\).

For every \(b\ge0\), smooth \(F\) on the circle and \(y\in L\), the interval between \(x\) and \(y\) in \([-\pi,\pi]\), for \(x\notin L\), has \(q(s)\le q(x)\) throughout. Thus
\[
    \int_{x\notin L}e^{-b q(x)}|F(x)-F(y)|^2 d\sigma(x)
         \le (2\pi)^2\int e^{-b q(s)} |F'(s)|^2d\sigma(s)
\]
by integration of \(F'\) on that interval and Cauchy–Schwarz. Apply this at fixed prefix and future and average \(y=z_i\) in \(\sigma_L\). With the original normalizer \(Z\), the resulting gradient integral on the low prefix is bounded by the full integral. This proves
\[
      \mathbb E|f(\theta)-f(z)|^2
                           \le c\sum_i\int |\partial_i f|^2d\mu .
\]

Center at the mean of \(f(z)\) and use the squared triangle inequality. The remaining variance of \(f(z)\) is bounded by a constant times its sum of gradient integrals under the low product law. The one-dimensional inequality on \(L\) follows by integrating squared differences along intervals as above. The product bound follows by iterating conditional variance and Jensen on derivatives of averages. By (3) the low product law is the conditional law on a box of \(\mu\)-probability at least \(1/(3c_1)\). Therefore its gradient integral is at most \(3c_1\) times the full one. This proves (6) with no factor growing with the chain length.

### 3. Smoothing and the first comparison

Smooth \(q\) by periodic convolution with a nonnegative smooth probability kernel supported in angular distance \(n^{-4}\) from zero, obtained by rescaling a fixed smooth bump. Write \(q_*\) for the result. We have
\[
      0\le q_*\le1,\quad
      \|q_*-q\|_\infty\le n^{-4},\quad
      \|q_*'\|_\infty\le3/\pi,\quad \|q_*''\|_\infty\le c n^4 .
\]
The last bound follows by putting one derivative on the Lipschitz function and the other on the kernel. Substituting \(q_*\) in (1) gives a smooth energy \(E_*(\theta)\), differing uniformly from the original by \(O((n+1)(1+J)n^{-4}+K n^{-4})=o(1)\). Normalizing changes the density ratio by at most a further \(e^{o(1)}\) factor. Inequality (6) transfers with a bounded factor, by writing the variance as the infimum of the squared distance to constants and comparing both measures in the gradient integral. Equation (5) transfers by (4), retaining the original measurable events \(A,B\).

Only neighboring coordinates have mixed derivatives of the energy, of magnitude at most \(J(3/\pi)^2\). Thus one may take \(t=2J\) as a mixed-time Hessian absolute row bound. Add independent Haar circles at times \(n+1,\ldots,2n-1\) to form the claimed ring. This leaves (5) unchanged. The added circles have a common finite Poincaré coefficient by the interval bound, and tensorization preserves a uniform bound. The two data times now have circular distance \(n\) and \(n/\sqrt{t C_P}\ge c n^{1/4}\).

### 4. Reducing the mixed-time rows to logarithmic size

Fix \(a>0\) and write \(t_n=a\log n\), \(p=\lceil 2J/t_n\rceil\), \(\kappa=n^{24}\). At each active time \(i=0,\ldots,n\) take \(p\) unit circles \(\phi_{i,1},\ldots,\phi_{i,p}\), with product Haar before weighting. The energy is
\[
 \mathcal E(\phi)=
       \frac1p\sum_{b=1}^p E_*(\phi_{0,b},\ldots,\phi_{n,b})
       +\kappa\sum_{i=0}^n\sum_{b=2}^p
                   (1-\cos(\phi_{i,b}-\phi_{i,b-1})).               \tag{7}
\]
This is a nearest-neighbor array, open in the additional spatial direction. One may again add \(p\) independent circles at each unused time of the ring. The sum of the absolute mixed derivatives to **other times** in any row of the physical coordinates \(\phi\) is at most \(2J/p\le t_n\). The large second term acts only at equal times. Let \(\widetilde\mu\) denote the normalized Gibbs law of the active array.

Use leader angles \(\theta_i=\phi_{i,1}\) and relative angles \(\delta_{i,b}=\phi_{i,b}-\phi_{i,b-1}\) for \(b\ge2\), all taken modulo \(2\pi\). This triangular transformation preserves product Haar. Write \(W(\theta,\delta)\) for the first term of (7). The following bounds, intentionally loose, hold uniformly for large \(n\):
\[
 \begin{split}
   &p=O(n^2),\qquad 0\le W,E_*\le c n^3,\qquad
     |\partial_{\theta_i}W|,\ |\partial_{\delta_{i,b}}W|\le c n^2,\\
   &\sup_j\sum_{k\ne j}|\partial_{\delta_j}\partial_{\delta_k}W|
                                                            \le c n^8 .
 \end{split}                                                       \tag{8}
\]
Here \(j,k\) index individual relative angles. Indeed a first derivative in a leader or an increment moves a subset of the copies at that time with unit speed, in an average over all \(p\) copies. The corresponding one-copy first derivative is \(O(1+K+J)\). A second derivative can meet only the same or neighboring times, and is bounded by \(c(1+K+J)(1+n^4)\le c' n^6\) by Section 3. At most \(3p\) relative coordinates are in these times. This proves (8).

First, the leader marginal of \(\widetilde\mu\) has density ratio \(e^{O(1/n)}\) uniformly against the smooth chain of Section 3. To prove this let \(\rho\) be the product law of independent increments with density proportional to \(\exp[-\kappa(1-\cos x)]\). The unnormalized leader factor is \(\int e^{-W(\theta,\delta)}d\rho\). The one-increment normalizer is at least \(c/\sqrt\kappa\) by considering \(|x|\le1/\sqrt\kappa\), and \(1-\cos x\ge 2x^2/\pi^2\) on the principal interval. Thus
\[
           \rho\!\left(\max_j|\delta_j|>n^{-6}\right)
                                  \le c n^{15}e^{-c' n^{12}} .
\]
On the complement every copy differs from its leader by circular distance at most \(p n^{-6}=O(n^{-4})\). The sum of the first derivative bounds for a single copy gives \(|W-E_*(\theta)|\le c n^{-1}\). On the exceptional set multiplying its probability by \(e^{c n^3}\) still gives \(o(1/n)\). These estimates bound the ratio to \(e^{-E_*(\theta)}\) above and below before normalization, proving the claim after normalization. Consequently the leader law has bounded Poincaré coefficient in its own unit metrics, and the input at \(\theta_0\) retains the fraction (5) at \(\theta_n\).

### 5. Poincaré bound in the physical array metrics

The marginal comparison alone does not bound fluctuations transverse to the leaders. We give the conditional estimate and the change of metrics.

Fix all leaders, and use the product unit metrics on increments for the moment. Let \(\mu^\theta\) be their conditional law and \(V\) its potential, namely \(W+\kappa\sum_j(1-\cos\delta_j)\). With all but one increment fixed, the variable \(x\) has unnormalized weight
\[
            w(x)=\exp[-\kappa(1-\cos x)-U(x)],\qquad
                                   |U'(x)|\le c n^2
\]
by (8). Its Poincaré coefficient is \(O(n^{-12})\), uniformly in the other coordinates. In fact, for \(0\le s\le x\le\pi\),
\[
  \cos s-\cos x=2\sin((x+s)/2)\sin((x-s)/2)
                     \ge 2(x-s)^2/\pi^2 .
\]
Use \(|F(x)-F(0)|^2\le(\int_0^x |F'|^2w)(\int_0^x w^{-1})\) on this arc. The factor multiplying the arc gradient integral after integration against \(w(x)\,dx\) is bounded by
\[
   \int_0^\pi\int_0^x \frac{w(x)}{w(s)}\,ds\,dx
       \le \pi\int_0^\infty e^{-2\kappa y^2/\pi^2+c n^2 y}\,dy
       \le c'\kappa^{-1/2}.
\]
The last step rescales by \(\sqrt\kappa=n^{12}\). The negative arc has the same bound after reversal of angular coordinate. Add the arcs, normalize, and take the variance about the optimal constant.

For clarity, these conditional estimates combine despite the interactions. With \(\partial_j\) the increment derivatives use the nonnegative generators
\(\mathcal L_j=-\partial_j^2+(\partial_j V)\partial_j\) and \(\mathcal L=\sum_j\mathcal L_j\). All integrals in the next calculation are under \(\mu^\theta\). Conditional integration by parts and Cauchy–Schwarz give
\[
        \int(\mathcal L_j f)^2\ge c n^{12}\int|\partial_j f|^2 .
\]
Indeed in the one-coordinate integral subtract its conditional mean from \(f\) in \(\int f\mathcal L_j f=\int|\partial_j f|^2\), then use the just-proved variance estimate. For \(j\ne k\), differentiating \(\mathcal L_k f\) and integrating by parts gives
\[
      \int(\mathcal L_j f)(\mathcal L_k f)
           =\int|\partial_j\partial_k f|^2+
                       \int(\partial_j\partial_k V)\partial_j f\,\partial_k f .
\]
The off-diagonal row sum is bounded by (8), since the locking energy is diagonal in the increments. Summing over ordered pairs and using \(2|uv|\le u^2+v^2\) proves
\[
         \int(\mathcal L f)^2
                 \ge (c n^{12}-c' n^8)\int |d_\delta f|^2 .
\]
The positive elliptic operator on this compact connected torus with smooth positive density has discrete spectrum and constants as its kernel. Applying the bound to a first nonconstant eigenfunction yields a conditional Poincaré coefficient \(O(n^{-12})\). Equivalently, the first positive Rayleigh minimum is attained by compact Sobolev embedding and its minimizer is smooth by elliptic regularity.

For a smooth test \(f\) in the original angles put \(F(\theta)=\mathbb E_{\mu^\theta} f\). A derivative in one increment moves all later copies at that time. Cauchy–Schwarz and counting copies give
\[
  |d_\delta f|^2\le p^2|d_\phi f|^2,\qquad
  \operatorname{Var}_{\mu^\theta}f
                \le c n^{-12}p^2\,\mathbb E_{\mu^\theta}|d_\phi f|^2 .
\]
For the leader derivative we have the exact formula
\[
 \partial_{\theta_i}F
   =\mathbb E_{\mu^\theta}\sum_{b=1}^p\partial_{\phi_{i,b}} f
                  -\operatorname{Cov}_{\mu^\theta}(f,\partial_{\theta_i}W).
\]
Using (8), Cauchy–Schwarz and the \(n+1\) leader times,
\[
       |d_\theta F|^2\le 2p\,\mathbb E_{\mu^\theta}|d_\phi f|^2
                                +c n^5\operatorname{Var}_{\mu^\theta}f .
\]
The variance decomposition and the leader Poincaré estimate from Section 4 now show
\[
   \operatorname{Var}_{\widetilde\mu} f
        \le c\big(p+(1+n^5)n^{-12}p^2\big)
                            \int |d_\phi f|^2d\widetilde\mu .
\]
This is \(O(p)\) in the physical metrics. Independent added circles again cost at most a fixed coefficient. Therefore \(t_n C_P=O(n^{3/2})\) while (5) holds for single physical coordinates at distance \(n\). The input law used here is the original array law tilted only by \(\mathbf1_{\{\phi_{0,1}\in H\}}/\widetilde\mu(\phi_{0,1}\in H)\). There is no conditioning on the other leaders in the entropy assertion.

### 6. Bounded input entropy and randomized reports

The conditioning in (5) has large relative entropy, but its consequence persists at any fixed positive entropy budget. Use either smooth law just constructed, writing \(P\) for that law, \(X\) for the input angle and \(Y\) for the angle at distance \(n\). Put \(p_A=P(A)\). We have
\[
  \log(1/p_A)\sim K,\qquad P(B\mid A)\to1,\qquad
                         \log(1/P(B))\ge (1-o(1))K .
\]
Fix \(c_0>0\). For large \(n\) let \(\lambda=c_0/K\) and tilt \(P\) to
\[
           Q=(1-\lambda)P+\lambda P(\cdot\mid A).
\]
This uses only \(X\). By convexity its input divergence is at most \(\lambda\log(1/p_A)=c_0+o(1)\). At the output \(Q(B)\ge(1-o(1))\lambda\) and \(Q(B)\to0\). The binary lower bound on output divergence is
\[
          Q(B)\log(1/P(B))-h_2(Q(B))\ge c_0-o(1)
\]
where \(h_2(s)=-s\log s-(1-s)\log(1-s)\). Data processing proves convergence of both divergences to \(c_0\). This uses the same pair of individual angles. A small fixed bound on input divergence alone gives no general contraction.

For the binary report \(\mathbf1_A\) the input mutual information with \(X\) is \(h_2(p_A)\sim p_A K\). Its mutual information with \(Y\) is at least \(p_A D_{\rm KL}(P_{Y\mid A}\Vert P_Y)\sim p_A K\). Thus their ratio tends to one, though their magnitudes vanish.

One can even keep the information of a report of the input bounded away from zero with all report-conditioned input divergences bounded individually. This last observation uses exponentially many copies. Take
\[
                  N=\left\lfloor\frac{c_0}{p_A K}\right\rfloor
\]
independent arrays at the same parameters. The Poincaré coefficient and mixed row bound are preserved by tensorization and disjointness. Write \(X^N,Y^N\) for the two lists of angles. If exactly one \(A\) occurs, report its index \(R\). Otherwise report an independent uniform index in \(1,\ldots,N\). The index is uniform and the probability of a unique occurrence is
\[
              \zeta=Np_A(1-p_A)^{N-1}\sim c_0/K .
\]
For every \(j\), the input likelihood ratio given \(R=j\) is \(N\) on a unique occurrence at \(j\), zero on unique occurrences elsewhere, and one on the remaining event. Its divergence is exactly \(\zeta\log N\to c_0\). At the output, the conditional probability of \(B\) in copy \(j\) is at least \(\zeta P(B\mid A)\) and tends to zero. Indeed the contribution from the nonunique case is bounded by \(P(B)\) by uniform randomization there. The same binary lower bound and data processing give conditional output divergence tending to \(c_0\), uniformly over \(j\). Thus \(I(R;X^N)\) and \(I(R;Y^N)\) both tend to \(c_0\). This is an external randomized report of the input. The number of copies grows much faster than a physical spatial cross section.

### 7. Homogeneous time by independent shifted copies

The use of an inactive return arc can be removed in a variant with additional spatial variables. Take \(2n\) independent active chains from Sections 1–3 or arrays from Sections 4–5, indexed by \(j\) modulo \(2n\). Put the variable at age \(a=0,\ldots,n\) of copy \(j\) at the time \(i=j+a\) modulo \(2n\). At every time the slice now has an identical list of ages, every slot belongs to one chain, and all temporal edges go from \((i,a)\) to \((i+1,a+1)\). These couplings and onsite fields are independent of \(i\). The input at \((0,0)\) predicts the output at \((n,n)\) as in (5). Disjointness and tensorization leave both bounds unchanged. This rearrangement gives time translation invariance with an internal age label. It gives no reversible positive semidefinite transfer.

## Not done / not checked

The comparison rules out a dimension-independent estimate tending to zero with \(n/\sqrt{t C_P}\) for arbitrary likelihoods, even with a fixed positive divergence budget, under the stated general time-local assumptions. It is compatible with small maximal correlation. It does not test the actual screening likelihoods in YM-R209. The example supplies no counterexample to the logarithmic Sobolev hypothesis or Gaussian factorization used in YM-R216.

GAP: the active chain uses end fields, a preferred time orientation in (1), and a return arc without interactions. The logarithmic variant additionally uses the large same-time coefficient in (7). We have no corresponding obstruction under full space and time homogeneity, Wilson isotropy or a common logarithmic bound on all Hessian rows. No statement about a physical Yang–Mills gap follows.

## Resume here

Investigate whether the actual screening likelihoods can exclude the extreme likelihood ratios on rare events used in Section 6, or whether the Wilson interaction gives an entropy estimate directly for the restricted densities in YM-R216.
