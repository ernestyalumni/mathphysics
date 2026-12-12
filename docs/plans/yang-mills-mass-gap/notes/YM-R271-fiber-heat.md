# YM-R271 | A heat return test on one observed level

## Result

Consider a compact product with smooth strictly positive probability density \(\eta(dy,dz)=\rho(dy)\eta_y(dz)\), in product metrics. The observed coordinates are \(y\), and \(z\) denotes all remaining coordinates. Use the nonnegative heat generator for \(\int|df|^2d\eta\), allowing restriction to a compact group of measure-preserving product isometries acting separately on these two sets of coordinates. Let \(k_\theta\) be its heat kernel relative to \(\eta\), using the invariant projection for the restricted heat. Define
\[
 \begin{aligned}
  W_\theta(y,z)&=\int k_\theta((y,z),(y,z'))\,d\eta_y(z'),\\
  A_\theta(y,y')&=\iint k_\theta((y,z),(y',z'))\,
                                  d\eta_y(z)d\eta_{y'}(z'),\\
  H_Y(\theta)&=\int\log A_\theta(y,y)\,d\rho(y).
 \end{aligned}
\]
Take a finite ensemble of smooth positive invariant likelihoods \(h_i\) with \(\int h_i d\eta=1\), priors \(\pi_i>0\) summing to one, and \(\sum_i\pi_i h_i=1\) pointwise. Set \(g_i(y)=\mathbb E_\eta[h_i\mid y]\). For \(\theta>0\),
\[
 \boxed{\quad
 \sum_i\pi_i{\rm Ent}_\rho g_i
    \le \theta\sum_i\pi_i\int|d\sqrt{h_i}|^2d\eta+
                       \int\log W_\theta\,d\eta
    \le \theta\sum_i\pi_i\int|d\sqrt{h_i}|^2d\eta+H_Y(\theta).
 \quad}                                                             \tag{1}
\]
The last diagonal is the return of the **compressed heat** on the observed coordinates. The heat first runs on the full product. Its compression need not satisfy a semigroup law. The energy on the right also uses the full product.

For YM-R268 this gives a sufficient running-coupling estimate with only a single pair of spatial slices observed at once. A sufficient upper bound on their logarithmic return is of order \((m/\sqrt{t\theta})^3\) times a common bounded function of \(t\theta/M^2\) tending to zero at infinity. Section 4 specifies the finite budget and quantifiers. Section 5 verifies this order for massive scalar Gaussian strips by a direct computation. The Wilson bound is open.

## Labels

**conjectured**. Paper calculation using the strip reduction of YM-R268 and the averaged log return question of YM-R227. That note gives the full-field heat test and describes the relation to entropy and operator inequalities. Here the multiplier is allowed to vary inside a fiber of the observation. The proof uses a symmetric kernel majorant and the logarithm order for positive operators, proved below in the form needed. No measurement or formal replay.

## Evidence

### 1. The restricted kernel in one fiber

For specificity the compact products are connected closed Riemannian manifolds in both factors, allowing a factor consisting of a single point. Use a smooth strictly positive density relative to product Riemannian volume. All conditional probabilities here are the continuous versions. The compact symmetry group, if used, acts on the first and second factors by a pair of isometries for each group element. The conditional measures are carried to each other. The group-averaging projection commutes with the full weighted Laplacian and heat. On the full \(L^2(\eta)\) write \(P_s\) for heat followed by this projection, using the identity projection in the unrestricted case. For \(s>0\) the symmetric kernel \(k_s\) is smooth, strictly positive and invariant separately in both arguments, with \(P_s1=1\). These are the standard compact elliptic heat properties used in YM-R227. Only on the invariant subspace do we take the logarithm of \(P_s\).

At fixed \(y\) define the bounded evaluation map
\[
 E_y f=(P_{\theta/2}f)(y,\cdot)\quad
        \text{from } L^2(\eta)\ \text{to } L^2(\eta_y).
\]
The map is Hilbert–Schmidt by the smooth kernel. Then \(E_y E_y^*=K_y\) has kernel \(k_\theta((y,z),(y,z'))\) relative to \(\eta_y\), by the full semigroup identity. In particular
\[
      \langle1,K_y1\rangle=A_\theta(y,y)\ge1 ,
\]
since \(E_y1=1\) and \(\|E_y^*1\|\ge\langle E_y^*1,1\rangle=1\).

With \(M_w\) denoting multiplication by \(w\), the nonnegative symmetric kernel gives the form inequality
\[
                        K_y\preceq M_{W_\theta(y,\cdot)} .           \tag{2}
\]
Indeed the difference on a test \(f\) equals the double integral of \(\frac12|f(z)-f(z')|^2 k_\theta((y,z),(y,z'))\) against two copies of the conditional probability. More generally for any positive continuous invariant \(b(y,z)\), one can take
\[
           W(y,z)=\frac{(K_y b(y,\cdot))(z)}{b(y,z)} .
\]
Apply the same calculation to \(f/b\) and put \(b(y,z)b(y,z')\) in the kernel. For \(b=1\) this is \(W_\theta\). These functions are invariant by equivariance of the conditional probabilities and continuous and bounded away from zero at fixed volume and time. From \(K_y=E_y E_y^*\preceq M_W\) it follows that
\[
       \int |(P_{\theta/2} f)(y,z)|^2 W(y,z)^{-1}\,d\eta_y(z)
                       \le\|f\|_{L^2(\eta)}^2.                      \tag{3}
\]
Indeed \(M_{W^{-1/2}}E_y\) has norm at most one by multiplying by its adjoint. No fiber evaluation of an arbitrary unsmoothed \(L^2\) function is needed.

### 2. Entropy on the observed coordinates

Fix one likelihood \(h\), and put \(g(y)=\mathbb E_\eta[h\mid y]\), \(F(y,z)=\log g(y)-\log W(y,z)\). The function \(F\) is bounded and invariant. Multiply (3) by \(g(y)\) and integrate in \(\rho\). Since \(\int g\,d\rho=1\),
\[
                \|M_{e^{F/2}} P_{\theta/2}\|\le1 .
\]
Multiplying by its adjoint in the opposite order and using congruence yields
\[
                       P_\theta\preceq M_{e^{-F}} .
\]
Restrict this inequality to the invariant subspace, where both operators preserve the subspace, and write \(P_\theta=e^{-\theta\mathcal L}\) there. For the unit vector \(f=\sqrt h\) one obtains
\[
          -\theta\langle f,\mathcal L f\rangle
                            \le-\int F h\,d\eta .                   \tag{4}
\]
For details, add \(\varepsilon I\) to both operators. For positive bounded operators bounded below by a positive scalar the logarithm preserves order by integrating
\[
           \log x=\int_0^\infty [(1+s)^{-1}-(x+s)^{-1}]\,ds .
\]
The inverse reverses order by conjugating by the square root of the smaller operator and diagonalizing the resulting operator bounded below by the identity. Sending \(\varepsilon\) down to zero on the left in the spectral expectation gives \(-\theta\langle f,\mathcal L f\rangle\) by monotone convergence after subtracting a fixed upper bound. This expectation is finite because \(f\) is smooth. On the right the limit is uniform by boundedness of \(F\). This proves (4) even though the unregularized heat has no positive uniform lower bound.

Expand (4) and use \(\int h\log g\,d\eta={\rm Ent}_\rho g\). The result is
\[
               {\rm Ent}_\rho g
                \le\theta\int|d\sqrt h|^2d\eta+\int h\log W\,d\eta .
\]
Use one common \(W\) for every label. The fixed pointwise mean removes \(h\) from the last integral after averaging. With \(W=W_\theta\), Jensen in \(\eta_y\) now gives (1). In particular \(\int\log W\,d\eta\ge0\) by the one-label constant ensemble. An infimum over the auxiliary common functions \(b\) in Section 1 is permitted before testing an ensemble bound. There is no need to minimize to obtain (1).

### 3. Scope and comparisons

Let \((J f)(y,z)=f(y)\) define the isometry from \(L^2(\rho)\) to \(L^2(\eta)\). Then \(A_\theta\) is the kernel of \(J^*P_\theta J\) relative to \(\rho\). The projected family is positive, preserves constants, and is trace class. One has
\[
  0\le H_Y(\theta)
    \le \log{\rm Tr}(J^*P_\theta J)
    \le {\rm Tr}(J^*P_\theta J)-1 .
\]
The trace identity follows from \(\|P_{\theta/2}J\|_{\rm HS}^2\), or directly by integrating the continuous positive diagonal. Also \(A_\theta(y,y)\le\|K_y\|\), by the unit-vector test in Section 1. Averaging the logarithm of the operator norm on the fiber thus gives a sufficient, possibly larger price. A bound on the compressed average log diagonal requires neither uniform control of that norm nor the trace estimate above.

With an independent unobserved factor and product heat, \(W_\theta(y,z)=A_\theta(y,y)\) equals the ordinary observed heat diagonal, since the unobserved heat kernel integrates to one. This remains true for a product of separate invariant projections. The full heat diagonal would include the unobserved factor. For a general coupled law we make no assertion that \(H_Y\) orders the full-field average log diagonal. In particular compressing the heat is different from exponentiating a generator for the observation marginal. The measured likelihood \(g_i\) may depend on variations of the conditional law throughout its fiber, and (1) charges the energy of the actual full likelihood.


For an explicit variance comparison define
\[
      a_y(x)=\int k_{\theta/2}(x,(y,z))d\eta_y(z).
\]
This is the full field density after half the indicated heat time from the conditional law of the field at the observation, with invariant projection when used. The mean is one and
\[
 A_\theta(y,y)=1+{\rm Var}_\eta(a_y),\qquad
 H_Y(\theta)=\int\log(1+{\rm Var}_\eta(a_y))\,d\rho(y).
\]
Indeed \(a_y=E_y^*1\). Thus the unlogged integral of variances against \(\rho\) is the compressed trace minus one. Also \(a_y\) at a later time is obtained by applying a further heat contraction to \(a_y\) at the earlier time. The diagonal \(A_\theta(y,y)\), and hence the average of its logarithm, is nonincreasing in \(\theta\). This argument does not compare the row-log prices at different times. With a full invariant orthonormal eigenbasis \(\phi_j\) of eigenvalues \(\lambda_j\), starting at the constant, this sum is also
\[
             \sum_{j\ge1} e^{-\theta\lambda_j}
                       \|\mathbb E_\eta[\phi_j\mid y]\|_{L^2(\rho)}^2 .
\]
The formula follows by the trace of the compressed spectral expansion. This is a heat-variance test related to YM-R199, now on the strip with no pinning of the generator. The logarithm in (1) is inside the observation average.

For coordinate observations the trace of the ordinary heat on the observation marginal is a **lower bound** on the compressed trace, in the corresponding invariant spaces. Indeed each unit eigenfunction \(u\) of the marginal generator with eigenvalue \(\lambda\) pulls back to an invariant \(Ju\) of full-field energy \(\lambda\), by the product metric. Spectral Jensen gives \(\langle Ju,P_\theta Ju\rangle\ge e^{-\theta\lambda}\). Sum in the marginal eigenbasis. This comparison of traces gives no asserted operator order between the compressed heat and the exponentiated marginal generator.

The logarithmic test can be small when the summed variances are not. Use the ordinary heat on a uniform circle and reveal only whether the point lies in an arc of probability \(p\), a measurable observation allowed by Section 6. At the observed points of masses \(p,1-p\), the return density relative to the observed probability is at most \(1/p,1/(1-p)\), respectively. Thus \(H_Y\) is at most binary entropy, tending to zero with \(p\). Yet the centered observed space has one unit vector, the normalized centered event indicator. For each \(p\) take a positive heat time sufficiently small that its pullback has heat inner product at least \(1-p\), by strong continuity at zero. The compressed trace minus one is at least \(1-p\). This comparison uses varying heat times and a discrete observation. It makes no assertion about a fixed Wilson scale.

### 4. Single-level Wilson test and finite budget

Use (2) of YM-R268, the spatial law on pairs of levels from \(u\) to \(v\) with \(1\le u<v<m/2\), and put \(d=v-u\). Both projected boundary factors remain in the density. The symmetry is a separate simultaneous spatial site action on each arm. For \(0\le i\le d\), take the observed coordinates \(Y\) to be just the pair at level \(i\), namely \(6V\) spatial links with \(V=(2m)^3\). The observation marginal is the physical law of the pair at times \(\pm(u+i)\), by the transfer identity of YM-R268. The heat in (1) is on the strip. Write \(H_{u,v,i}(\theta)\) for the resulting \(H_Y(\theta)\), and put
\[
       B_{u,v}(\theta)=
         \frac1d\sum_{i=0}^{d-1}
                \frac{H_{u,v,i}(\theta)+H_{u,v,i+1}(\theta)}2 .
\]
One can instead use a common larger strip as in YM-R268 Section 5, taking the heat and the conditional probabilities on that larger law every time. Pulling back likelihoods on the shorter strip preserves the energies, marginals on the observed levels and their relative entropies. This explains the substitution without ordering the two heat kernels.

For \(0<q<1,\ qd\ge2\), the last line of YM-R268 (1) and the weighted average of (1) above imply
\[
             I_v\le q I_u+B_{u,v}\left(\frac{q^3d^2}{4t}\right).      \tag{5}
\]
Indeed \(S\) there is the same average of the entropies of the observed levels, and \((q-1/d)q^2d^2/(2t)\ge q^3d^2/(4t)\). The change to the smaller time uses monotonicity of the variational supremum \(\Gamma_S\) before (1) is applied. One may use the smaller average of the row-log prices from (1) at the chosen time, or retain the larger time. For shorter steps the adjacent-pair charge \(P\) of YM-R268 gives an alternative at \(q^3d^2/(2t)\) observing two adjacent levels, without the condition \(qd\ge2\).

Here is a finite test. Use \(m\ge8\) even, \(J=\lceil\log_2\log_2 m\rceil\), \(N=2^J\),
\[
    d_j=\left\lfloor\frac{m}{8\cdot2^j}\right\rfloor,\qquad
    \theta_j=\frac{q^3 d_j^2}{4t},\qquad 0\le j\le J .
\]
Assume \(m\ge16N,\ qd_J\ge2\). Use the YM-R227 list of \(N\) steps of length \(d_J\) starting at one, then one step each of lengths \(d_{J-1},\ldots,d_0\). The last distance is at most \(3m/8\). Let \(B_j\) bound \(B_{u,v}(\theta_j)\) for every step there of length \(d_j\), including the \(N\) different locations for \(j=J\). Iterating (5), using the physical inequalities \(K_m\le2 I_{m/2}\), \(I_1\le12tV\) from YM-R227 (8) and data processing on the rest of the physical ring, gives
\[
 K_m\le24tV q^{N+J}+
             2\sum_{j=0}^{J-1}q^j B_j+
                    2q^J\frac{1-q^N}{1-q} B_J.                    \tag{6}
\]
Here \(K_m=\log[Z_t(m,2m,2m,2m)^2/Z_t(2m,2m,2m,2m)]\). A strict bound of \(1/20\) on (6) suffices for the six-percent seed.

For example fix any \(0<q<1/8\), including \(q=1/16\). Suppose there exist \(A<\infty,\ a>0\) and one bounded nonnegative function \(\phi\) tending to zero at infinity such that
\[
                B_j\le A\left(\frac{m}{\sqrt{t\theta_j}}\right)^3
                                \phi(t\theta_j/M^2)                 \tag{7}
\]
at the following simultaneous hits. For arbitrarily large fixed integer \(L\), take a sequence with \(M\to\infty,\ m=LM\) even and \(t/\log M\to a\), requiring (7) for every \(j\) at each hit on that ring. The sequences may depend on \(L\). Then the geometric requirements on \(m,d_J\) hold eventually, and the first term of (6) tends to zero at each fixed \(L\) since \(q^N\le m^{\log_2 q}\). With \(c=q^3/1024\), the floor bounds give
\[
                c4^{-j}m^2\le t\theta_j\le4c4^{-j}m^2 .
\]
The other terms of (6) are at most
\[
           \frac{2A c^{-3/2}}{1-q}\sum_{j\ge0}(8q)^j
                        \sup_{y\ge c4^{-j}L^2}\phi(y) .
\]
This tends to zero by dominated convergence as the fixed multipliers increase. First choose the fixed multiplier to make this bound strictly smaller than the target. Only then take the mesh parameter large on that multiplier's sequence to absorb the initial term. Consequently for one large fixed \(L\) there would be arbitrarily fine hits with \(K_m<1/20\). The small constant \(c\) limits what this sufficient bound says at any given finite size.

### 5. A massive Gaussian check

This calculation evaluates the compressed return itself. Use a real scalar field on the periodic \((m,2m,2m,2m)\) torus with precision \(t(\Delta+M^{-2}I)\), where \(\Delta\) is the nonnegative nearest-neighbor graph Laplacian. Take any nonempty subset of complete spatial slices as the strip, with its **marginal Gaussian law** and ordinary Euclidean gradient energy. Observe one or two complete slices in that strip. Use the ordinary heat with no symmetry projection. This is an unbounded Gaussian calculation independent of the compact assumptions in Sections 1 and 2.

In a real orthonormal spatial eigenbasis let \(\lambda_k\) be a spatial Laplacian eigenvalue with multiplicity. The temporal precision \(Q_k\) of the corresponding strip mode satisfies
\[
                        Q_k\succeq t(\lambda_k+M^{-2})I.
\]
Indeed the covariance of that mode on the full torus is bounded above by the reciprocal scalar, and restriction to the strip takes a principal submatrix of the covariance. The equilibrium heat flow for this Gaussian mode has transition mean \(e^{-\theta Q_k}x\) and noise covariance \(Q_k^{-1}(I-e^{-2\theta Q_k})\), by diagonalizing its Ornstein–Uhlenbeck generator. Let \(P\) select the observed times and \(\Sigma=P Q_k^{-1}P^*\). At equilibrium the pair of observed vectors at heat times zero and \(\theta\), whitened using \(\Sigma\), has symmetric cross covariance
\[
 C_k=\Sigma^{-1/2} P Q_k^{-1}e^{-\theta Q_k}P^*\Sigma^{-1/2},
 \qquad 0\preceq C_k\preceq e^{-t\theta(\lambda_k+M^{-2})}I .
\]
This pair law divided by its product of marginals is exactly the compressed kernel. Rotate both vectors by the same eigenbasis of \(C_k\). For a scalar correlation \(b\in[0,1)\) the diagonal is
\[
 (1-b^2)^{-1/2}\exp[b x^2/(1+b)]
\]
relative to a standard normal field, so the expected log diagonal is \(f(b)=-\frac12\log(1-b^2)+b/(1+b)\), increasing in \(b\). The number of these correlations per spatial mode is at most two. Put \(s=t\theta,\ R=m/\sqrt{s},\ u=s/M^2\). Then
\[
                         H_Y(\theta)\le2\sum_k f(e^{-u-s\lambda_k}).
\]
For signed frequency representatives \(\lambda_k=4\sum_{\nu=1}^3\sin^2(\pi k_\nu/(2m))\ge4|k|^2/m^2\). Counting with multiplicities in a real basis is the same as counting the full frequency list. By bounding each one-dimensional Gaussian sum by one plus its integral, for \(p\ge1\)
\[
                    \sum_k e^{-ps\lambda_k}
                          \le C(1+R^3 p^{-3/2}).
\]
Use \(f(e^{-x})\le e^{-x}+\frac12\sum_{n\ge1}e^{-2nx}/n\), sum the nonnegative terms and use \(\sum n^{-5/2}<\infty\). This gives
\[
         H_Y(\theta)\le C\left[(1+R^3)e^{-u}
                         +\log\frac1{1-e^{-2u}}\right].
\]
Since \(R^3=L^3u^{-3/2}\) when \(m=LM,\ L\ge1\), this has the form (7), uniformly in the strip and the observed times, with a constant times
\[
                (1+u^{3/2})e^{-u}
                        +u^{3/2}\log\frac1{1-e^{-2u}}
\]
as profile. It is bounded at zero and decays at infinity. The logarithm in the estimate covers the spatial zero mode. It uses a strictly positive mass at every finite mesh and would not bound a free massless zero mode. The independence by spatial mode and the precision bound used here are specific to this Gaussian law.

### 6. Noisy observations

There is an alternative to the deterministic projection in (1). Let \(\kappa(dy\mid x)\) be a fixed equivariant observation of a full compact field \(x\), with reference output \(\rho\) and conditional field law \(\eta_y\) under \(\eta(dx)\kappa(dy\mid x)\). Assume standard Borel spaces with a measurable group action. Use \(E_y f=P_{\theta/2}f\) as an element of \(L^2(\eta_y)\), and set
\[
        W(y,x)=\int k_\theta(x,x')d\eta_y(x'),\qquad
        A_\theta(y,y)=\int W(y,x)d\eta_y(x).
\]
The same kernel proof gives (3) with \(x\) in place of \((y,z)\). With \(g(y)=\int h\,d\eta_y\), define a multiplier on the full space by
\[
                F(x)=\log\int g(y)W(y,x)^{-1}\kappa(dy\mid x).
\]
It is bounded by compact positivity of \(h,k_\theta\) and invariant almost everywhere by equivariance. Indeed for each symmetry the translated disintegration is another version of the original one when transformed back. Integrating (3) against \(g\,d\rho\) gives \(\|M_{e^{F/2}}P_{\theta/2}\|\le1\). Jensen bounds \(F(x)\) below by the conditional mean of \(\log g(y)-\log W(y,x)\). Inserting in (4), then averaging over the likelihoods, gives (1) with \(\iint\log W(y,x)\,d\eta_y(x)d\rho(y)\) as first cost and \(\int\log A_\theta(y,y)d\rho(y)\) as second. In this formula the diagonal uses the displayed conditional integral, rather than an arbitrary representative of a two-variable density on a set of measure zero.

For example use the random cut index and log amplitude with the compactly supported weights in YM-R268 Section 4, normalized to a probability by dividing by \(d\), and reveal both parameters and the Gaussian observation. Its observed relative entropy averaged over labels equals the prior mean of \(\Phi/d\) in that note. By YM-R268 (5), at the optimizer the penalty \(qD\) pays the energy at \(\theta=q^3d^2/(2t)\), because \(Q\le2\) and \(J\le D\). Thus the observed return cost here can also replace \(B_{u,v}\) in (5), at this latter time and with no requirement \(qd\ge2\). The observation depends on the chosen finite weights. The optimizer has positive smooth invariant likelihoods by YM-R268 Section 3. The reference observation and its price for the chosen finite weights are independent of the priors, so the same partition refinement is valid. All assertions involving the measured conditional laws are up to null sets. No passage to an infinite-support observation is needed.

## Not done / not checked

GAP: no Wilson bound of the form (7) is proved. The compression averages over the rest of the strip with its true conditional law. The resulting kernel can retain dependence on all those coordinates through the heat. Neither computing a generator solely on a slice nor counting the observed coordinates verifies this estimate. No continuum construction or physical mass gap follows from the Gaussian calculation.

## Resume here

For the Wilson strip try to estimate either the conditional row-log price in (1) or the compressed average log diagonal by spatial frequency or by block observations at scale \(\sqrt{t\theta}\). A comparison that uses the full heat trace may count modes invisible to the observed level.
