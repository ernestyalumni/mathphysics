# YM-R200r | Review of three massive scalar controls

## Result

The two readings of YM-R200 and the two joint readings of YM-R204 and YM-R205 support their scalar estimates. In the massive real Gaussian field, the conditional heat budget of YM-R199 can detect the same light-mass obstruction as the exact strip cost. On a stationary block the ordinary and endpoint-projected counts can both be too large for the sufficient bound in YM-R197. Minimizing the extension energy for prescribed conditional mean recovers the correct thermal scale under the length assumptions below. None of these conclusions supplies the corresponding estimate for the Wilson field.

## Labels

**conjectured**. Paper review. The Gaussian computations use the Euclidean gradient and one real coordinate per site. We checked the comparisons with YM-R197 and YM-R199 separately where the reading packets gave only excerpts. No measurements, formal replay or inference about priority.

## Evidence

### 1. Density, mass and the order of the pins

Use the precision \(t(\Delta+\mu^2 I)\) of YM-R200, \(t,\mu>0\), on periods \(m,2m,2m,2m\), \(m\ge8\). Here \(V=(2m)^3\), \(n=mV\), \(\tau=ts\), \(h=1+\tau\), \(u=h\mu^2\). Each pin deletes one row and column while keeping the other diagonal entries fixed. Translation by the conditional mean removes the dependence on the values revealed. Two observations drawn independently from the smoothed one-site density given the field have common variance \(g_i/t\) and covariance \(N_i/t\). Dividing their joint density on the diagonal by the true marginal and integrating gives \(1/(1-N_i/g_i)\). Centering subtracts one. In particular the contribution is \(N_i/D_i\), with \(D_i=g_i-N_i\), even at the first site. At zero heat time \(D_i=1/(8+\mu^2)\) and the derivative of \(N_i\) in \(s\) is \(-2t d_i/(8+\mu^2)^2\). This yields the energy \(t\sum_i d_i g_i\) in YM-R200 (3).

The constants of comparison hold for every deterministic order. The exact values can depend on the order. With just the origin pinned, take the two sites at distances one and two on a spatial axis. In the notation of YM-R200 Section 1, \(0<v<w\) and \(b>0\). The unweighted sum of the next two variances changes by \(b^2(1/w-1/v)<0\) on using the nearer site first. Opus correctly distinguished the derivative calculation. The free neighbor counts are \((7,7)\) in that order and \((8,6)\) in reverse. The difference of the energies in (3) is
\[
 t\big[(v-w)-7b^2/v+6b^2/w\big]<0 .
\]
All later conditional covariance matrices and free neighbor counts agree. This example needs no claim about the sign after an arbitrary prefix.

### 2. Spectral overlap and all heat times

The logarithmic derivative argument in YM-R200 (6) differentiates the sum of the logarithms of the diagonal resolvent entries twice, using the cofactor formula. The \(i\)-th contribution lies between \(r_{3,i}/r_{1,i}\) and \(2r_{3,i}/r_{1,i}\) by Cauchy–Schwarz. The diagonal resolvent \(r_{1,i}\) is bounded above and below on \(1/n\le z\le1\). The unpinned constant contributes at most one there. After a pin, the Fourier bound on a point difference controls every diagonal of the inverse and hence gives a positive spectral cutoff of order at least \(1/n\).

For one spatial frequency with \(v=z+\lambda_k^{\rm sp}\), the loss of the inverse-square trace at the temporal cut is in \([v^{-2}/2,v^{-2}]\). Interlacing gives the upper bound. In the cycle-minus-interval identity the alternating sum selects frequencies congruent to \(m\) modulo \(2m\) with nonnegative Fourier coefficients. This proves the lower bound for either parity of \(m\). The resulting trace difference is comparable to \(z^{-2}+Vz^{-1/2}\). The term \(z^{-2}\) comes from the spatial zero frequency. Multiplying by \(z^3\) gives the two orders \(z+Vz^{5/2}\) for the smoothed spectral count. Its contribution above \(Rz\) is bounded by \(8R^{-3}\Phi(Rz)\), allowing a fixed large \(R\) when \(1/n\le z\le1/R\). For \(x<R/n\) the initial atom supplies the required lower bound on the full count. Thus the cumulative estimate
\[
                  F(x)\asymp 1/n+x+V x^{5/2},\qquad 0\le x\le1
\]
includes just one atom of mass \(1/n\) at zero. The order \(x\) is the source of the logarithmic term after integrating the positive spectrum. The frequency calculation controls an aggregate over pins. Individual principal submatrices need not conserve spatial momentum.

The bound \(C/(1+\mu^2)\) on the positive-mode part of the denominator is valid. A sharper bound from the factor \(a^{-2}\), \(a=8+\mu^2\), also suffices. Only \(D_1\) can need the additional order \(1/[n(\mu^2+1/h)]\). The exact first atom in the ratio contributes
\[
 \frac{64 e^{-2\tau\mu^2}}{a^2 n\mu^2 D_1}
      \asymp
 \frac{e^{-2\tau\mu^2}}{1+\mu^2}
           \frac1{n\mu^2+u/(1+u)} .
\]
The last expression is a comparison. For \(h\le n\), all denominators have the same order, and the cumulative lower bound through \(1/h\) charges both the logarithm and \(Vh^{-3/2}/(1+u)\) in (1). The decreasing test in (10) bounds the positive spectrum from above for every \(h\). For \(h>n\) both remaining terms are \(O(1/u)\) and the atom covers this order because \(n\mu^2+u/(1+u)\le2u\). These cases include \(s=0\) and arbitrarily long heat times.

The pre-pinned massless test of Section 5 has no atom. For \(b=c_1/h\), Tonelli gives
\[
 \int_{(0,b]} x^{-1}\,dF_{\rm pin}(x)
   =F_{\rm pin}(b)/b+\int_0^b F_{\rm pin}(x)x^{-2}\,dx .
\]
Keeping only the integral from \(C_1/n\) to \(b\) loses no negative boundary term. The concern in the Opus reading would apply to integration by parts starting at a positive lower endpoint. Here the left side includes everything below that endpoint. Take \(C_1\) sufficiently large and \(c_1\) small in subtracting \(\nu_1([0,x])\le1/n+Cx^2\). The remaining cost is comparable to \(\log(n/h)+Vh^{-3/2}\) for large \(m\) and \(1\le h\le m^2\). The massless unpinned field has no normalizable constant coordinate.

### 3. Which physical scales the scalar calculation tests

For \(m=LM\) even, \(t\sim a_0\log M\), \(a_0>0\), the hypothesis \(M\mu\ge c>0\) gives YM-R200 (12) on \(1\le ts\le m^2/4\) with constants depending on \(c\). This covers the full YM-R199 list eventually. The two temporal neighbors give the one-form error at most \(2t(\cosh\kappa-1)\), within the coefficient three used there. With \(S=(m/2-1)^2/t\), the factor \(S\mathcal E_0\) is independent of \(t\) at fixed mass and sizes. The initial derivative cost in the budget is \(O_c(m^{-3/2})\) after the exponential cutoff. The other summands have the stated summable majorant and decrease at fixed index on increasing \(L\). These checks use the Gaussian initial energy in place of the compact estimate of YM-R199 (3).

The product of the temporal eigenvalues at each frequency is \(4\sinh^2(j\omega_k/2)\) for period \(j\). This gives the same \(K_m=\sum_k\log\coth(m\omega_k/2)\) in YM-R200 and YM-R204. For a mass depending only on \(M\), the simultaneous profile at arbitrarily fine hits for arbitrarily large fixed multipliers is equivalent in this example to \(\limsup_M M\mu(M)>0\). The positive limsup supplies a subsequence bounded below and even multipliers suffice. If \(M\mu\to0\), the logarithmic term diverges at \(s=S\) at every fixed \(L\), and the spatial zero mode alone sends \(K_m\) to infinity. If \(M\mu\to c>0\) finite, the limiting cost stays positive at fixed \(L\) and then decreases to zero as \(L\) increases. No interchange of these limits is required.

The decay exponent in lattice units is \(\omega_0=2\,{\rm arsinh}(\mu/2)\), asymptotic to \(\mu\) at small mass. Under the convention \(t\Delta+\widetilde\mu^2 I\) one must substitute \(\mu=|\widetilde\mu|/\sqrt t\), so \(\widetilde\mu=c/M\) with \(t\to\infty\) is on the obstructed side. Successful subsequences alone give no bound on the complementary meshes.

### 4. Ordinary and projected counts on a block

For YM-R204 take \(\mu=c/M\), \(c>0\), fixed \(L\), \(\ell=m\), and now \(n=\ell+1\). The stationary precision at a spatial frequency has endpoint entries \(t e^{\omega_k}\). For a periodic marginal of length \(H\ge\ell+2\), minimizing over exterior values bounds the precision divided by \(t\) below by \(\rho_k I+\Delta_N\). Extending by zero adds at most the two endpoint squares, even with a single exterior site. The eigenvalue comparison \(M^2 a_{k,j}\asymp_{c,L}1+|k|^2+j^2\) follows. The generating function upper bound and subsets of a box of side proportional to \(W^{1/(d+p)}\) give logarithmic orders \(W^{d/(d+p)}\). Use \((d,p)=(4,2)\) for the ordinary gradient spectrum and \((3,1)\) for transfer energies, counting occupations with multiplicity. All boxes fit for \(W_0(c,L)\le W\le M^2\).

The endpoint compression in (7) is a weighted count. Distinct endpoint occupation lists use disjoint block Hermite products, and within each list the squared coefficients are multinomial probabilities. Thus a price \(t\sum_{k,i}U_{k,i}\) is sampled with independent occurrences. The bound \(U_k\ge\rho_k\) gives the upper logarithmic order \(W^{3/5}\). For the lower bound, with \(d=B\rho_k\), (8) gives
\[
 \mathbb P(U_k>B\rho_k)\le
 2G_k^{-1}\left(\frac1{n(1+B)\rho_k}
                   +\frac{\pi}{2\sqrt{(1+B)\rho_k}}\right)\le\tfrac12
\]
for large fixed \(B=B(c)\), since \(n\sqrt{\rho_k}\ge c\) at this length. A box of order \(R^3\) labels contributes at least \((3/2)^{\#\text{labels}}\) by summing \(2^{-|S|}\) over subsets \(S\). Taking \(R\) proportional to \(W^{1/5}\) gives the lower bound. This low-price probability argument needs the block length condition.

At \(x=tW/M^2\), YM-R197 (15) gives order at most \(1+\sqrt W+W/M\) for fixed constants and bounded \(H_0\) at fixed \(L\). Both scalar block counts exceed that order along \(W\to\infty\) with \(M\to\infty\) in the stated range. Only the ordinary count has the immediate min-max comparison to a larger periodic field. Since \(x\le t<B_\ell(1)\), the inverse \(b(x)\) lies on the quadratic branch and \(mb(x)\le L\sqrt{W/A_0}\). Both centered nonlinear traces diverge. With clipping, \(W=\min(M^2,A_0(M\Omega)^2/4)\) still tends to infinity if \(M\Omega\to\infty\), and the relative subtraction is at most \(e^{-m\Omega/2}\). This argument leaves the bounded \(M\Omega\) case of YM-R197 (11) open.

### 5. Minimizing before applying the thermal weight

In YM-R205 let \(f\in L^2(\pi)\) and minimize over the Gaussian first Sobolev form domain. Centering the data centers every feasible extension. Constants cost zero. On the centered space \(R=J^*\mathcal L^{-1}J\) is positive, bounded and injective. In the endpoint Hermite basis its diagonal entries are \(R_\alpha=\mathbb E[(t Z_\alpha)^{-1}]\), where \(Z_\alpha\) is the sum of the sampled prices before multiplication by \(t\). Bessel's inequality with the displayed orthonormal vectors and the explicit minimizing extension give
\[
 {\rm dom}\,Q^{1/2}={\rm Ran}\,R^{1/2}
   =\{f:\sum_{\alpha\ne0}|f_\alpha|^2/R_\alpha<\infty\},
 \qquad {\rm dom}\,Q={\rm Ran}\,R,\qquad Q=R^{-1}.
\]
The inverse acts on the full sum before averaging. Restricting gradients to functions of the endpoint instead can raise energy by a factor of order \(M\) in the regression example of YM-R204 Section 5.

The inequality \(A(\rho)+dI\le A(\rho+d)\) follows by minimizing the perturbed exterior energy. Inversion reverses it. This gives the lower resolvent bound in YM-R205 (7). The bound \(U_k\ge h_k/n\) follows from \({\rm Tr}\,A_k^{-1}=n/h_k\). With \(F_n(z)=\min(z,\sqrt z)+z/n\), (5) controls the product of transforms above by \(\exp[-d_cP_\alpha F_n(z)]\). For \(D_\alpha=\min(P_\alpha^2,P_\alpha)+P_\alpha/n\), the product is at least \(1/2\) up to \(\delta/D_\alpha\) for small fixed \(\delta>0\) by summing the individual defects. Integration gives \(q_\alpha\asymp_c t D_\alpha\) uniformly over occupations and all allowed lengths.

Convexity and monotonicity of \(B_\ell\) give \(b(q_\alpha)\asymp_c P_\alpha\). Comparison with the additive transfer energy \(K_\alpha\) uses stationarity or \(H\ge m\). When \(H/M\to0\) the factor \(\tanh(H\omega_0/2)\) tends to zero. In the long-period or stationary case the centered trace lies between \(S_{D_c m}-1\) and \(S_{d_c m}-1\). Each tends to zero uniformly in \(M\) as \(L\) increases, since \(m\omega_k\gtrsim_c cL+|k|\) keeps the largest exponential strictly below one and bounds the sum by a geometric tail. This is comparison up to constants in the thermal scale. At \(\ell=m\), the logarithmic quotient count has order \(W^{3/8}\) by using the transfer count at budget comparable to \(\sqrt W\).

### 6. Small supports and reading record

On the ordinary block the normalized bump near \(Z=\sqrt{2h}\) in a lowest standardized coordinate has support probability at most \(e^{-h}\) and energy \(O_{c,L}(th/M^2)\). The quadratic input in YM-R197 (14) or (17) would require order \(th^2/M^2\) for \(h\to\infty\), \(h\le M\), with fixed parameters. On the endpoint quotient, at stationarity or \(H\ge m\), the Gaussian entropy inequality gives \(E_{\rm std}\ge h/2\) and \(\sum_\alpha P_\alpha |f_\alpha|^2\ge h_0 E_{\rm std}\), with \(h_0\asymp_c1/M\). Jensen with the convex function \(u^2/(1+u)\) gives the lower order in YM-R205 (10), including the separate linear term \(th/(Mn)\). The zero-frequency bump has first and second Hermite degree moments \(O(h)\) and \(O(h^2)\), giving the matching upper order. At \(\ell=m\) this costs order \(t h^2/M^2\) for \(1\le h\le M\), then \(th/M\) for \(h\gg M\). The finite profile (17) would charge an additional factor of order \(\log M\) at \(h=M\log M\).

The table records SHA-256 identifiers for two readings of YM-R200 and two readings covering YM-R204 and YM-R205 together.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R200 | Kimi K3.1 Pro | ee8a6e36752389aa19c6a776c28d6c1d48db8b769c56b4f8b600e9e2314b0a07 | 5135ddd71504963dd34e80592e50d3575dc5fe35c5d5818aa0b1bf98b6cd0c56 |
| R200 | Opus 5.5 | ee8a6e36752389aa19c6a776c28d6c1d48db8b769c56b4f8b600e9e2314b0a07 | 616722a9b52036c089ff7270bca9f0088f3132d55c9cf2a4cac108704ca08948 |
| R204 | Kimi K3.1 Pro | 6695c9157f3df9a21123b38a9a3102fdb09fc6f2ea856a646689eff44849e881 | 91b8a856a0417335006d3e1c79bed85a11f361c5cd7a92711aebbe0e04ac6b32 |
| R204 | Opus 5.5 | 6695c9157f3df9a21123b38a9a3102fdb09fc6f2ea856a646689eff44849e881 | 9e2df4d48391def0d2a9813d79dcad6696ff80163890bd0a12dc0c7133127e10 |

## Not done / not checked

GAP: The comparisons use linear Gaussian conditional means, fixed principal submatrices and independent Hermite occupations. No Wilson comparison with these spectral weights or small-support prices has been established. The failures of the stronger scalar inputs leave the conditional implications intact. There is no continuum construction, uniqueness statement or physical mass gap here.

## Resume here

Compare endpoint spectral estimates before and after averaging the inverse. A successful Wilson argument would need a quantitative substitute for the Gaussian occupation weights or a separate estimate on the relevant endpoint resolvent.
