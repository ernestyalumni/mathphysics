# YM-R204 | Stationary block counts overestimate the scalar transfer cost

## Result

Use the real massive scalar lattice of YM-R200 with precision \(t(\Delta+\mu^2 I)\), \(\mu=c/M\), fixed \(c>0\), time width \(m=LM\) and spatial sides \(2m\). Here \(L\ge1\) is a fixed integer and \(M\) grows through integers making \(m\) even. Any \(t>0\) works, including \(t\sim a\log M\). Take the stationary block of \(\ell=m\) crossings, or its ordinary marginal from a periodic time circle of any length \(H\ge\ell+2\). Write \(\mathcal L\) for the block generator of the ordinary Euclidean gradient form and \(J\) for the isometric inclusion of functions of one endpoint.

Counting all Hermite products gives, uniformly for \(W_0(c,L)\le W\le M^2\),
\[
 \begin{split}
 \log {\rm Tr}\,\mathbf 1_{\mathcal L\le tW/M^2}
                                      &\asymp_{c,L} W^{2/3},\\
 \log {\rm Tr}\big[J^*\mathbf 1_{\mathcal L\le tW/M^2}J\big]
                                      &\asymp_{c,L} W^{3/5},\\
 \log\#\{\text{transfer energies at most }W/M\}
                                      &\asymp_{c,L} W^{3/4}.
 \end{split}                                                        \tag{1}
\]
All three counts include the constant. The middle quantity before the log is a weighted count, possibly nonintegral. The comparisons mean upper and lower bounds with positive constants depending only on the indicated parameters.

At \(W=M^2\) the first two logs are of orders \(M^{4/3}\) and \(M^{6/5}\). Both exceed the order \(M\) in YM-R197 (15). The discrepancy persists down to any \(W\to\infty\) in (1), even though the ordinary block Poincaré estimate of YM-R197 (14) holds. The small-support hypothesis there also fails. The actual transfer cost is uniformly small for sufficiently large fixed \(L\).

## Labels

**conjectured**. Analytic derivation for a noncompact scalar control awaiting independent review. The example tests the strength of the hypotheses and the effect of the trace operation in YM-R197. It supplies no Wilson counterexample and does not challenge a sufficient implication under those hypotheses. No measurements or formal replay.

## Evidence

### 1. The spatial modes and the exact transfer

Here \(\Delta\) is the positive nearest-neighbor lattice Laplacian with diagonal eight in four dimensions. Use an orthonormal real spatial Fourier basis with the eigenvalue multiset indexed by \(k\in\{-m,\ldots,m-1\}^3\). A conjugate pair accounts for two real coordinates. Write
\[
 \rho_k=\mu^2+4\sum_{j=1}^3\sin^2\!\left(\frac{\pi k_j}{2m}\right),
 \qquad \omega_k=2\,{\rm arsinh}(\sqrt{\rho_k}/2).
\]
Thus \(2\cosh\omega_k=2+\rho_k\). Since \(0<\rho_k\le c^2+12\), the sine bounds on \([0,\pi/2]\) give
\[
       m\omega_k\asymp_c m\sqrt{\rho_k}\asymp_c c L+|k| .           \tag{2}
\]
For one mode, dropping the index, the transfer kernel is
\[
  \exp[-t(x-y)^2/2-t\rho(x^2+y^2)/4]
             =\exp[-t\cosh\omega\,(x^2+y^2)/2+txy] .
\]
Its positive ground function is proportional to \(e^{-t\sinh\omega\,x^2/2}\). Multiplying the kernel by the ground function at \(y\) and normalizing gives a Gaussian transition with mean \(e^{-\omega}x\) and variance \(e^{-\omega}/t\), by completing the square. Its stationary variance is \(1/(2t\sinh\omega)\). In standardized coordinates the orthonormal Hermite polynomials have transition eigenvalues \(e^{-j\omega}\) for degrees \(j=0,1,\ldots\), by conditioning their exponential generating function. They form a complete Gaussian basis, so this computation also identifies the ground level and all transfer ratios by unitary multiplication by the ground function.

For a spatial multi-index \(\alpha=(\alpha_k)\) of nonnegative integers the energy is \(K_\alpha=\sum_k\alpha_k\omega_k\). Let \(S_s=\sum_\alpha e^{-s K_\alpha}\), \(s>0\), and use \(K_m\) for the periodic cost. Then
\[
       S_s=\prod_k(1-e^{-s\omega_k})^{-1},\qquad
       K_m=2\log S_m-\log S_{2m}
               =\sum_k\log\coth(m\omega_k/2) .                     \tag{3}
\]
This agrees with YM-R200 (13). For every fixed \(\gamma>0\), (2) and summability of \(e^{-b|k|}\) for \(b>0\) give \(S_{\gamma m}-1\le C_{c,\gamma}e^{-b_{c,\gamma}L}\) with positive constants independent of \(M,L\). In particular \(K_m\le2\log S_m\) can be made smaller than \(\log(53/50)\) by choosing one sufficiently large \(L\).

### 2. Block precision and ordinary spectral count

Use \(n=\ell+1\) temporal coordinates per spatial mode, indexed \(0,\ldots,\ell\). Write \(t A_k\) for that mode's block precision. Let \(\Delta_N\) be the path Laplacian with form \(\sum_{i=0}^{\ell-1}|x_{i+1}-x_i|^2\), and \(\Pi_\partial\) the orthogonal projection onto the two endpoints. At stationarity the covariance and precision are
\[
 (A_k^{-1})_{ij}=\frac{e^{-\omega_k|i-j|}}{2\sinh\omega_k},\qquad
 A_k=\rho_k I+\Delta_N+(1-e^{-\omega_k})\Pi_\partial .
\]
These follow from the transition in Section 1 or multiplication of the matrices. In the finite periodic marginal the precision is the Schur complement after removing the exterior times. Its quadratic form is the minimum of the full quadratic form over those exterior coordinates. All terms outside the block are nonnegative, and extending by zero costs only the two boundary squares. Thus in both cases
\[
   \rho_k I+\Delta_N\le A_k\le\rho_k I+\Delta_N+\Pi_\partial .
                                                                         \tag{4}
\]
For later use write \(G_k=(A_k^{-1})_{00}\). At stationarity \(G_k=1/(2\sinh\omega_k)\). For period \(H\), summing the infinite-line Green function over its \(H\)-translates gives
\[
           G_k=\frac{\coth(H\omega_k/2)}{2\sinh\omega_k}.
                                                                         \tag{5}
\]
Indeed applying the periodic precision divided by \(t\) to this sum gives a single periodic delta function. This is a marginal covariance. By (2), \(H\ge m\) implies \(G_k\asymp_c 1/\sqrt{\rho_k}\) uniformly in all the sizes considered.

Let \(a_{k,j}\) be the eigenvalues of \(A_k\) in increasing order for \(0\le j<n\). The path eigenvalues in the lower and upper bounds of (4), after subtracting \(\rho_k\), are \(4\sin^2(\pi j/(2n))\) and \(4\sin^2(\pi(j+1)/(2(n+1)))\), respectively. They follow by substitution of cosine and sine eigenvectors with reflecting and zero exterior values. The min-max principle yields
\[
             M^2 a_{k,j}\asymp_{c,L} 1+|k|^2+j^2 .                  \tag{6}
\]
In particular \(a_{k,j}\ge c^2/M^2\). Diagonalizing the Gaussian precision and scaling each coordinate to unit variance gives the ordinary gradient eigenvalues
\[
           t\sum_{k,j} n_{k,j}a_{k,j},
                   \qquad n_{k,j}\in\mathbb Z_{\ge0} .
\]
Indeed the standardized one-variable Gaussian operator \(-\partial^2+z\partial\) has Hermite eigenvalue equal to the degree, and scaling multiplies its energy by the precision eigenvalue. The block Poincaré coefficient is at most \(M^2/(tc^2)\).

We record the counting calculation. For single-coordinate prices \(e_u\ge b(1+|u|^p)\) on a subset of \(\mathbb Z^d\), with \(p=1\) or \(2\) and \(b>0\), the log of the number of occupation lists costing at most \(W\) is bounded by
\[
        sW+\sum_{q\ge1}\frac1q\sum_u e^{-q s e_u}
                                  \le sW+C s^{-d/p}.
\]
For \(qs\le1\), compare the coordinate sums with integrals, using equivalence of finite-dimensional norms. For \(qs>1\) the positive constant in the lower price gives exponential decay while the sum over the remaining spatial factor stays bounded. This proves the last inequality by summing \(q^{-1-d/p}\). Taking \(s=W^{-p/(p+d)}\) gives order \(W^{d/(d+p)}\). Conversely a box of side \(R\) containing order \(R^d\) coordinates of price at most \(C R^p\) supplies every subset at total cost at most \(C'R^{d+p}\). With \(R=\lfloor b' W^{1/(d+p)}\rfloor\) for sufficiently small fixed \(b'>0\), these subsets give the matching logarithmic lower bound.

Apply this argument to the prices \(M^2 a_{k,j}\) with \((d,p)=(4,2)\) and to \(M\omega_k\) with \((d,p)=(3,1)\). The required integer boxes fit in the available frequencies for \(W\le M^2\) and large \(M\). This proves the first and third lines of (1). The first lower bound can also be seen directly with the interior sine functions vanishing at both endpoints, whose block Rayleigh quotients use only the interior path energy in (4).

### 3. The projected spectral count

Let the endpoint be slice zero and take \(Jf=f(X_0)\). The adjoint \(J^*\) is conditional expectation onto that slice. This section compresses the spectral projector **after** spectral calculus.

For each \(k\) let \(v_{k,j}\) be an orthonormal real eigenbasis for \(A_k\). If \(Z_{k,j}\) are the independent standard Gaussian variables in the diagonalization above, the standardized endpoint coordinate is
\[
     \frac{X_{0,k}}{\sqrt{G_k/t}}
             =\sum_j\frac{v_{k,j}(0)}{\sqrt{a_{k,j}G_k}}Z_{k,j}.
\]
Define a positive random variable \(U_k\) by sampling index \(j\) with probability \(v_{k,j}(0)^2/(a_{k,j}G_k)\) and taking value \(a_{k,j}\). The probabilities sum to one. A normalized Hermite polynomial of degree \(h\) in a unit linear combination \(\sum_j d_j Z_j\) has squared expansion coefficients equal to the multinomial probabilities with \(h\) trials and cell weights \(d_j^2\). This follows by expanding
\[
 e^{z\sum_j d_j Z_j-z^2/2}
       =\prod_j e^{zd_j Z_j-(zd_j)^2/2}.
\]
Different endpoint multi-indices \(\alpha\) correspond to disjoint sets of block Hermite labels, since the sum of the degrees in each spatial group is \(\alpha_k\). For independent copies \(U_{k,i}\), the compression of any bounded spectral function is thus diagonal in the endpoint Hermite basis, with entries
\[
       \big(J^* f(\mathcal L)J\big)_{\alpha,\alpha}
            =\mathbb E f\left(t\sum_k\sum_{i=1}^{\alpha_k}U_{k,i}\right).
                                                                         \tag{7}
\]
This includes the empty sum for the constant.

The lower bound \(U_k\ge\rho_k\) and the counting calculation of Section 2 with \((d,p)=(3,2)\) give the upper bound on the projected count. To prove the lower bound, a fixed positive fraction of the spectral weight of each endpoint coordinate must have price at most a constant times \(\rho_k\). For \(d>0\),
\[
  \mathbb E\frac{U_k}{U_k+d}
       =\frac{[(A_k+dI)^{-1}]_{00}}{G_k},\qquad
  [(A_k+dI)^{-1}]_{00}
       \le\frac1{n(\rho_k+d)}+\frac{\pi}{2\sqrt{\rho_k+d}} .        \tag{8}
\]
The resolvent identity is the definition of the weights. The bound follows by inverse comparison with the lower matrix in (4). The normalized Neumann eigenvectors have squared endpoint values \(1/n\) at \(j=0\) and at most \(2/n\) otherwise. Use \(4\sin^2(\pi j/(2n))\ge4j^2/n^2\) and the decreasing integral of \((\rho_k+d+4x^2/n^2)^{-1}\) from zero to infinity.

Since \(n\sqrt{\rho_k}\ge c\) and \(G_k\gtrsim_c1/\sqrt{\rho_k}\), taking \(d=B\rho_k\) for a sufficiently large fixed \(B=B(c)\) gives \(\mathbb P(U_k>B\rho_k)\le 2\mathbb E[U_k/(U_k+B\rho_k)]\le1/2\). Choose a box of order \(R^3\) spatial labels with \(\rho_k\lesssim_{c,L} R^2/M^2\). On a subset \(S\) of these labels take degree one and set all other degrees to zero. The weighted count at price \(C_{c,L} tR^5/M^2\) includes at least \(2^{-|S|}\) from that subset by (7). Summing over subsets gives at least \((1+1/2)^{\#\text{labels}}\). Taking \(R\) of order \(W^{1/5}\) with a sufficiently small constant proves the middle line of (1).

### 4. Which hypotheses and traces fail

At \(x=t W/M^2\) the upper bound on \(\log N(x)\) proposed in YM-R197 (15) is \(O_{c,L}(1+\sqrt W+W/M)\) for fixed constants and \(H_0=O_L(1)\). This is \(O_{c,L}(1+\sqrt W)\) up to \(W=M^2\). Both the ordinary and the weighted count in (1) violate that order as soon as \(W\to\infty\). The conclusions hold for every periodic marginal specified above. Multiplying its generator by any fixed factor in \((0,1]\), as in YM-R197 (13), can only increase these counts. Counting the full periodic field would include at least as many ordinary low modes by restriction to the marginal in the min-max principle. The compact Wilson density comparison of YM-R197 (12) is not invoked for this Gaussian law.

Write \(b=B_\ell^{-1}\) for the numerical function of YM-R197 (3). For \(0\le W\le M^2\),
\[
          m b(tW/M^2)\le L\sqrt{W/A_0},
                     \qquad A_0=2\sinh^2(1)/I>1 .
\]
Indeed \(B_\ell(k)=tA_0(k^2+k/(2\ell))\) up to \(k=1\). The ordinary centered trace of \(e^{-m b(\mathcal L)}\) is bounded below by the first count in (1) less one, times \(e^{-L\sqrt{W/A_0}}\). The same applies to \({\rm Tr}_0[J^*e^{-m b(\mathcal L)}J]\) with the second count. Both diverge with \(M\) at each fixed \(L\). Even the clipped spectral sum with summand \((e^{-m b(x)}-e^{-m\Omega})_+\) diverges if \(M\Omega\to\infty\). Take \(W=\min\{M^2,A_0(M\Omega)^2/4\}\) so the retained modes have \(b(x)\le\Omega/2\) and the subtraction costs at most a relative factor \(e^{-m\Omega/2}\). This argument makes no assertion for a cutoff restricted to \(M\Omega=O(1)\), where the separate tail term in YM-R197 (11) would need control.

The second assumption of YM-R197 (14) fails already below its change of growth at one, including the finite range version (17). Take a standard normal block coordinate \(Z\) in a lowest precision direction of eigenvalue \(t a\lesssim_{c,L}t/M^2\), and a fixed nonzero smooth bump \(\chi\) supported in \((0,1)\). For \(h\ge1\) put
\[
                   F_h=\chi\big(\sqrt h\,(Z-\sqrt{2h})\big).
\]
The support has probability at most \(e^{-h}\) by the Gaussian tail bound. The Gaussian density on the interval \([\sqrt{2h},\sqrt{2h}+1/\sqrt h]\) varies by a bounded ratio independent of \(h\). Thus
\[
              \frac{\mathcal E(F_h)}{\|F_h\|_2^2}
                      \lesssim_{\chi,c,L} t h/M^2 .
\]
Taking \(h\to\infty\) with \(h\le M\) and \(r=e^{-h}\), the proposed estimate costs at least a constant times \(t h^2/M^2\) for fixed \(H_0,D_0\). This contradicts the displayed bound. It uses a direct test and requires no compact heat row estimate.

### 5. Restricting the energy is a different operation

If the test is required to depend only on the endpoint, its gradient form is the ordinary Euclidean one in the endpoint marginal. Its eigenvalues are \(t\sum_k\alpha_k/G_k\asymp_c t K_\alpha\) by (2) and (5). Consequently its ordinary heat trace at time \(\gamma m/t\) has the correct finite scaling by (3). This restriction cannot simply replace the block form in the regression argument of YM-R197 Section 2.

In fact take spatial frequency zero, abbreviate \(G=G_0\), and set \(d_i={\rm Cov}(X_{i,0},X_{0,0})/{\rm Var}(X_{0,0})\). Then \(d_i=e^{-\omega_0 i}\) at stationarity, while in period \(H\) it equals \((e^{-\omega_0 i}+e^{-\omega_0(H-i)})/(1+e^{-\omega_0 H})\). In both cases \(\sum_{i=0}^\ell d_i^2\asymp_{c,L}M\). The test
\[
       F=\frac{\sum_{i=0}^\ell d_i X_{i,0}}
                    {\sqrt{G/t}\sum_{i=0}^\ell d_i^2}
\]
satisfies \(J^*F=X_{0,0}/\sqrt{G/t}\) by Gaussian regression. Its energy is \(t/(G\sum_i d_i^2)\), whereas the energy of \(JJ^*F\) is \(t/G\). Taking the conditional expectation can raise the gradient energy by order \(M\) in this example.

## Not done / not checked

GAP: the counterexample concerns a massive noncompact scalar law. The Wilson configuration space, gauge invariance and interactions are absent. The result distinguishes an ordinary block Poincaré bound from the additional hypotheses in YM-R197, without deciding the latter for Wilson measure. It establishes no continuum Yang–Mills claim.

## Resume here

For prescribed endpoint data \(f\), minimize the block energy over \(F\) with \(J^*F=f\). The resulting operator involves the inverse of a compressed inverse generator. Equation (7) permits a separate calculation for this operation, which need not have the obstruction of the compressed spectral trace.
