# YM-R200 | Conditional heat variances for a massive Gaussian field

## Result

For a real Gaussian field on a four-dimensional torus of lengths \(m,2m,2m,2m\), reveal one spatial slice in **any deterministic order**. Use the heat variance sum \(\mathcal B(s)\) of YM-R199 (2) with the one-site densities taken against Lebesgue measure. Write \(V=(2m)^3,\ n=mV\), and use the precision \(t(\Delta+\mu^2 I)\) with the positive nearest-neighbor Laplacian, \(t>0,\ \mu>0\). Put \(\tau=ts,\ h=1+\tau,\ u=h\mu^2\). For all \(s\ge0\) and integers \(m\ge8\),
\[
 \boxed{\displaystyle
 \mathcal B(s)\asymp \frac{e^{-2\tau\mu^2}}{1+\mu^2}
 \left[
     \frac{1}{n\mu^2+u/(1+u)}
     +\log(1+1/u)
     +\frac{V}{h^{3/2}(1+u)}
 \right].}                                                        \tag{1}
\]
Here \(\asymp\) means two inequalities with positive absolute constants, independent of all the displayed parameters and the order. We use \(\lesssim\) for a one-sided bound with such a constant. The three terms distinguish the first unpinned constant mode, the accumulation of low positive modes during pinning, and the contribution of the spatial spectrum.

At \(m=LM\), a lattice mass \(\mu\ge c/M\) for fixed \(c>0\) gives the profile requested in YM-R199 with exponential decrease. If \(M\mu\to0\), the sum at the largest heat time diverges at every fixed \(L\). Even removing the free constant mode by pinning one site in advance leaves a logarithmic obstruction for the massless field. Section 7 checks the exact Gaussian transfer cost separately. The comparison is a calibration of the proposed Wilson criterion.

## Labels

**conjectured**. Paper argument from a parallel Codex investigation for the Gaussian law, including the true conditional density normalization and a count of the spectral overlaps at successive pins. The profile comparison uses the dyadic estimates of YM-R199. No numerical runs, formal replay or Wilson mass-gap claim.

## Evidence

### 1. Conditional density and heat flow

Write \(x\) for a field of real site variables. Our convention is
\[
 (\Delta x)_v=8x_v-\sum_{w\sim v}x_w .
\]
Order the \(V\) sites at time zero and at step \(i\) condition on the preceding \(i-1\) values. Let \(L_i\) be the principal submatrix of \(\Delta\) on the free sites, keeping diagonal eight, \(e_i\) the coordinate vector of the next site, and
\[
 A_i=L_i+\mu^2 I,\qquad Q_i=t A_i,\qquad
 a=8+\mu^2,\qquad g_i=(A_i^{-1})_{ii}.
\]
Here and below subscript \(ii\) means the next site's diagonal entry. The conditional law has covariance \(Q_i^{-1}\). Subtract its mean from all free variables and the corresponding mean from the density argument \(z\). This translation conjugates the heat flow and leaves the integrated variance invariant, so there is no dependence on the values of the prefix.

For the centered conditional law, write \(F_{i,z}(x)\) for the density at \(z\) of the next coordinate given all other free variables. Completing the square gives the normal density with mean \(\ell_i^* x\) and variance \(1/(ta)\), where
\[
                \ell_i=(I-A_i/a)e_i .
\]
Its own-site coefficient vanishes. The marginal density \(p_i(z)\) is normal with variance \(g_i/t\). Use the reversible heat semigroup \(P_s^i\) for the ordinary gradient energy. Its transition from \(x\) is a Gaussian with mean \(e^{-sQ_i}x\) and covariance \(Q_i^{-1}(I-e^{-2sQ_i})\). Diagonalizing \(Q_i\) verifies this formula in each coordinate by the scalar heat equation with linear drift.

Define the probability measure \(\nu_i\) on \([0,16]\) by \(\int f(\lambda)d\nu_i=\langle e_i,f(L_i)e_i\rangle\). The interval follows from positivity and the row bound on \(L_i\). Put
\[
 \begin{aligned}
 N_i&=\int\frac{(8-\lambda)^2}{a^2}\,
          \frac{e^{-2\tau(\lambda+\mu^2)}}{\lambda+\mu^2}\,d\nu_i(\lambda),
       & D_i&=g_i-N_i,\qquad \rho_i=N_i/g_i .
 \end{aligned}
\]
In terms of \(G_i=Q_i^{-1}\) and \(q=ta\), the ratio is exactly
\[
          \rho_i=
   \frac{[G_i(I-Q_i/q)^2e^{-2sQ_i}]_{ii}}{(G_i)_{ii}} .
\]
Indeed \(P_s^i F_{i,z}(x)\), as a density in \(z\), has mean \(\ell_i^*e^{-sQ_i} x\) of stationary variance \(N_i/t\) and remaining variance \(D_i/t\). In particular \(D_i(0)=1/a\), \(0\le\rho_i<1\).

For \(f_{i,z}=F_{i,z}-p_i(z)\), the summand of YM-R199 (2) is
\[
 \mathcal B_i(s)=\int_{\mathbb R}
        \frac{\|P_s^i f_{i,z}\|_2^2}{p_i(z)}\,dz
          =\frac{\rho_i}{1-\rho_i}=\frac{N_i}{D_i}.                 \tag{2}
\]
To see the normalization, draw two observations independently given \(x\) from the smoothed density and average over \(x\). They are jointly Gaussian with correlation \(\rho_i\) and equal marginal variance \(g_i/t\). In units of marginal standard deviation the joint density at \((z,z)\) divided by the one-dimensional marginal is
\[
 \frac{1}{\sqrt{2\pi(1-\rho_i^2)}}
       \exp\!\left[-\frac{1-\rho_i}{2(1+\rho_i)}z^2\right].
\]
Its integral is \(1/(1-\rho_i)\). Centering subtracts one. Thus \(\mathcal B=\sum_i\mathcal B_i\) uses the true marginal divisor, even at the first site.

We also obtain
\[
 \mathcal B_i(0)=a g_i-1,\qquad
 \mathcal E_0=\sum_i\int\frac{\|df_{i,z}\|_2^2}{p_i(z)}\,dz
                =t\sum_i d_i g_i,                                 \tag{3}
\]
where \(d_i\) counts free neighbors of the site, between two and eight. Indeed \(\|(8I-L_i)e_i\|^2=d_i\), so \(N_i'(0)=-2t d_i/a^2\) in heat time \(s\). Use \(-\mathcal B_i'(0)/2\) in (2). This differentiation gives the integrated energy by spectral calculus, since \((1-e^{-2s\lambda})/(2s)\) increases to \(\lambda\) as \(s\downarrow0\).

The exact sum need not be independent of the order. Pin one site and compare as the next two sites its neighbors at displacements one and two along a fixed spatial direction. In the inverse of the pinned \(A_i\), let their variances be \(v,w\) and their covariance be \(b\). Their combined contributions to \(\sum_i g_i\) in the two orders are \(v+w-b^2/v\) and \(v+w-b^2/w\). All later covariances coincide. Here \(b>0\) by the positive walk expansion of the inverse, since the two sites are adjacent and \(a>8\). Also \(v<w\). Indeed the unpinned variance is translation invariant and conditioning subtracts the squared Green entry to the pin divided by the pin variance. That entry is strictly larger at displacement one than at two. Fourier transform the three transverse directions, leaving a one-dimensional cycle Green function in each mode. Each such function is positive by its walk expansion and symmetric about zero. Its second difference away from zero equals the positive shifted mass squared times the function, so it decreases strictly to the midpoint. At zero transverse displacement the required Green entries are averages of these functions. Thus (3) separates the orders at zero heat time. The uniform statements below concern comparisons with order-independent quantities.

### 2. Green functions and a count of the overlaps

Let \(F(x)=\sum_i\nu_i([0,x])\). The central estimate is
\[
       F(x)\asymp n^{-1}+x+Vx^{5/2}\qquad(0\le x\le1).
                                                                        \tag{4}
\]
The atom at zero is exactly \(1/n\), entirely from the first index. After any pin the only zero-energy constant satisfying that Dirichlet condition is zero. For the strictly positive spectrum,
\[
                 F_+(x)=F(x)-1/n\lesssim x+Vx^{5/2}
                      \qquad (x>0).                                 \tag{5}
\]

We first record uniform diagonal bounds. On the full torus the eigenvalues are sums of \(4\sin^2(\pi k_j/N_j)\) with \(N_j\) the corresponding period. Choose one representative of each frequency with \(|k_j|\le N_j/2\). These eigenvalues are comparable to \(|k|^2/m^2\). The positive-mode inverse has diagonal at most an absolute constant since
\[
      \frac1n\sum_{k\ne0}\frac{1}{\lambda_k}
      \lesssim \frac{m^2}{n}\sum_{1\le j\le 2m}\frac{j^3}{j^2}
      \lesssim 1 .
\]
One may use shells of the maximum norm for this count. The unpinned positive spectral mass at any site below \(x\le1\) is at most \(C x^2\), by counting the nonzero frequencies in a ball of radius \(C m\sqrt x\) and dividing by \(n\).

For \(i\ge2\) the inverse \(L_i^{-1}\) has every diagonal entry bounded by an absolute constant. For a field vanishing at the first pin \(p\), write \(f(y)=f(y)-f(p)\). Cauchy–Schwarz on the nonzero Fourier modes gives
\[
     |f(y)|^2\le\left(\frac4n\sum_{k\ne0}\lambda_k^{-1}\right)
                          \langle f,\Delta f\rangle .
\]
Maximizing the quotient on the free variables gives the assertion and further pins preserve it. Thus all positive eigenvalues of every \(L_i\) are at least \(c_0/n\) for some absolute \(c_0>0\), by the trace bound on the inverse in pinned boxes and the explicit frequencies in the full box. Also for
\[
       r_{j,i}(z)=[(L_i+z I)^{-j}]_{ii},\qquad 1/n\le z\le1,
\]
we have \(r_{1,i}(z)\asymp1\). The first atom contributes at most one in this range, and the lower bound follows from \(\lambda\le16\).

### 3. Two differentiations and the cut spectrum

Let \(L_{\rm cut}\) be the principal submatrix obtained by removing the entire slice. The diagonal cofactor identity gives
\[
     \log\det(L_{\rm cut}+z I)-\log\det(\Delta+z I)
                          =\sum_{i=1}^V\log r_{1,i}(z).
\]
Differentiate twice. Since \(r'_{1,i}=-r_{2,i}\) and \(r''_{1,i}=2r_{3,i}\),
\[
 \begin{aligned}
 H(z)&=\operatorname{Tr}(\Delta+z I)^{-2}
                     -\operatorname{Tr}(L_{\rm cut}+z I)^{-2}\\
 &=\sum_i\left[\frac{2r_{3,i}}{r_{1,i}}
                         -\left(\frac{r_{2,i}}{r_{1,i}}\right)^2\right]
       \asymp \sum_i r_{3,i}(z)
                     \qquad (1/n\le z\le1).
 \end{aligned}                                                     \tag{6}
\]
Indeed \(r_{2,i}^2\le r_{1,i}r_{3,i}\) by Cauchy–Schwarz. The trace difference is independent of the revealing order.

Take one spatial Fourier mode with Laplacian eigenvalue \(\lambda_k^{\rm sp}\) and put \(v=z+\lambda_k^{\rm sp}\). The cycle has temporal eigenvalues \(2-2\cos(2\pi j/m)\), \(0\le j<m\). The pinned interval has eigenvalues \(2-2\cos(\pi j/m)\), \(1\le j<m\), from the sine vectors. The contribution to \(H(z)\) is between \(\tfrac12v^{-2}\) and \(v^{-2}\). For the upper bound, the ordered eigenvalues of the principal submatrix interlace the full ones by the min-max characterization, so the trace loss of the decreasing inverse square is at most the top inverse square. For the lower bound write \(\phi(\theta)=(v+2-2\cos\theta)^{-2}\). The contribution is exactly
\[
       \frac12[\phi(0)+\phi(\pi)]
            +\frac12\sum_{j=0}^{2m-1}(-1)^j\phi(\pi j/m).
\]
The alternating sum is nonnegative. Expand \((v+2)^{-2}(1-2\cos\theta/(v+2))^{-2}\) in its absolutely convergent series. All Fourier coefficients are nonnegative since each power of cosine has this property. The alternating sum selects frequencies equal to \(m\) modulo \(2m\), with multiplier \(2m\).

It follows that
\[
 H(z)\asymp\sum_k(z+\lambda_k^{\rm sp})^{-2}
          \asymp z^{-2}+V z^{-1/2}\qquad(1/n\le z\le1).              \tag{7}
\]
The zero spatial mode gives \(z^{-2}\). For \(z<m^{-2}\) the remaining sum is \(O(m^4)\) by summing \(C m^4 j^2/j^4\) over positive shells, while \(V z^{-1/2}\lesssim z^{-2}\). For \(z\ge m^{-2}\) the number of frequencies of maximum norm at most \(m\sqrt z\) is comparable to \((m\sqrt z)^3\), each with \(z+\lambda_k^{\rm sp}\asymp z\). The shells beyond this range contribute at most \(C m^4/(m\sqrt z)\).

### 4. From the trace difference to individual heat tests

With \(dF=\sum_i d\nu_i\), (6)–(7) give
\[
         \Phi(z):=\int\left(\frac z{\lambda+z}\right)^3dF(\lambda)
                      \asymp z+Vz^{5/2}\qquad(1/n\le z\le1).
\]
The bound \(F(z)\le8\Phi(z)\) is immediate. For \(R>1,\ 1/n\le z\le 1/R\), the integral over \(\lambda>Rz\) is at most
\[
       \frac8{R^3}\Phi(Rz)\lesssim R^{-2}z+R^{-1/2}Vz^{5/2}.
\]
Choose \(R\) an absolute constant sufficiently large to leave at least half of \(\Phi(z)\) on \([0,Rz]\). This proves the lower estimate of (4) for \(R/n\le x\le1\) with \(z=x/R\). For \(x<R/n\), \(x+Vx^{5/2}\lesssim_R1/n\), so the zero atom suffices for the lower bound. The upper bound below \(1/n\) follows from \(F(1/n)\). For (5), use the positive spectral cutoff \(c_0/n\) from section 2, and \(F(x)\le V\) above one.

For the denominator in (2),
\[
 D_i=\frac1a+\int\frac{(8-\lambda)^2}{a^2}
             \frac{1-e^{-2\tau(\lambda+\mu^2)}}{\lambda+\mu^2}
                         \,d\nu_i(\lambda).
\]
The positive-mode part of the integral is at most \(C/(1+\mu^2)\) by section 2 and the total mass one. The first atom gives the only possible extra term. Consequently
\[
   D_i\asymp\frac1{1+\mu^2}\quad(i\ge2),\qquad
   D_1\asymp\frac1{1+\mu^2}+\frac1{n(\mu^2+1/h)}.                    \tag{8}
\]
Indeed the additional expression on the right is absorbed by the first if \(\tau\le1\) or \(\mu^2\ge1\). Otherwise \(h\asymp\tau,\ 8/a\asymp1\), and \(1-e^{-2\tau\mu^2}\asymp\min(1,\tau\mu^2)\). In particular all denominators are comparable to \(1/(1+\mu^2)\) when \(h\le n\).

The contribution of the atom in \(N_1/D_1\) is comparable to
\[
     \frac{e^{-2\tau\mu^2}}{1+\mu^2}\,
                       \frac1{n\mu^2+u/(1+u)} .                      \tag{9}
\]
Here the exact comparison from (8) first has \((1+\mu^2)u/(1+u)\) in the last denominator. Its extra summand is at most \(\mu^2\le n\mu^2\). Counting the atom in the numerator alone without checking the denominator would give the wrong very-long-time behavior.

For the positive modes, after removing the common prefactor \(e^{-2\tau\mu^2}/(1+\mu^2)\), (8) gives the upper bound
\[
 C\int_{(0,16]}\frac{e^{-h x}}{x+\mu^2}\,dF_+(x)
 \ \lesssim\ \int_0^\infty \frac{e^{-h x}(1+Vx^{3/2})}{x+\mu^2}\,dx
 \ \lesssim\ \log(1+1/u)+\frac{Vh^{-3/2}}{1+u}.                    \tag{10}
\]
We used \(e^{-2\tau x}\le e^{16} e^{-h x}\) on the spectrum. For the first integral comparison, an upper bound on cumulative masses implies the same bound for integrals of a nonnegative decreasing test by integrating the masses of its superlevel intervals. Apply (5) with comparison cumulative function \(C(x+Vx^{5/2})\). For the final inequality substitute \(y=h x\). On \([0,1]\) use \(\int_0^1 dy/(y+u)=\log(1+1/u)\) and \(\int_0^1 y^{3/2}dy/(y+u)\asymp1/(1+u)\). On the tail use \(y+u\ge1+u\) and the exponential decay.

For \(h\le n\), use the uniform upper bound on \(D_i\) and keep \(0\le x\le1/h\) in all numerators, so \((8-x)^2 e^{-2\tau x}\ge49e^{-2}\). With the same prefactor removed the lower bound is a constant times
\[
 \int_{[0,1/h]}\frac{dF(x)}{x+\mu^2}
 \ \gtrsim\ \frac1{n\mu^2}
                  +\int_0^{1/h}\frac{1+Vx^{3/2}}{x+\mu^2}\,dx .
\]
This is the cumulative comparison from (4) in the other direction, including the atom. The integral is comparable to the final two terms in (1). For \(h>n\), both terms are at most a constant times \(1/u\) because \(V h^{-3/2}\le1\). They are already covered by (9) since \(n\mu^2+u/(1+u)\le2u\). This completes (1).

### 5. The obstruction persists after one pin

At \(\mu=0\) there is no unpinned Gaussian probability measure on all site values. Imposing a zero spatial-temporal average changes the conditional density problem, since then one site is determined by the others. A different well-defined test fixes the first site to zero **before** starting, with the same Laplacian and no mass, and reveals sites \(2,\ldots,V\). Denote its sum by \(\mathcal B_{\rm pin}\). For all sufficiently large \(m\) and \(1\le h\le m^2\),
\[
       \mathcal B_{\rm pin}(s)\asymp
                   \log(n/h)+V h^{-3/2}.                            \tag{11}
\]
Here \(n\) remains the original four-volume. The matrices for the remaining sites are the same \(L_i\), now invertible, and (2), (8) still hold there with \(\mu=0\).

Indeed write \(F_{\rm pin}(x)=F(x)-\nu_1([0,x])\). It vanishes below \(c_0/n\) and is at most \(C(x+Vx^{5/2})\) by (5). Also \(\nu_1([0,x])\le1/n+C x^2\) for \(x\le1\) by section 2. Thus
\[
       F_{\rm pin}(x)\gtrsim x+Vx^{5/2}
              \qquad (C_1/n\le x\le c_1)
\]
for an absolute sufficiently large \(C_1\) and small \(c_1>0\), by (4). The upper estimate in (10) now uses \(e^{-h x}/x\) with the cumulative majorant \(C(x+Vx^{5/2})\mathbf1_{\{x\ge c_0/n\}}\). The jump contributes \(O(1)\), and the remaining integral costs \(O(1+\log(n/h)+Vh^{-3/2})\). For a lower bound keep \(x\le c_1/h\), reducing \(c_1\) to at most one. The integral of \(x^{-1}\,dF_{\rm pin}(x)\) on this interval dominates
\[
             \int_{C_1/n}^{c_1/h} F_{\rm pin}(x)\,\frac{dx}{x^2}
                 \gtrsim \log(n/h)+Vh^{-3/2}.
\]
Indeed \(n/h\ge 8m^2\), so the endpoint ratio tends to infinity uniformly. At \(h\asymp m^2\) the result grows as \(\log m\). By (3), section 2 and contractivity, each individual summand after the first pin is bounded by an absolute constant in this massless case. Discarding any fixed number of further initial summands preserves the logarithmic growth.

### 6. The YM-R199 profile and the full budget

Take \(m=LM\) even, \(t\sim a_0\log M\) with \(a_0>0\), and the entire spatial slice in any deterministic order, so \(w=0\), \(D=m/2-1\), \(S=D^2/t\). First assume \(\mu M\ge c>0\). For \(1\le\tau\le m^2/4\) we have \(h\le m^2\) and
\[
 \log(1+1/u)\le\frac{M^2}{c^2 h}\lesssim_c V h^{-3/2},
       \qquad
 \frac1{n\mu^2}\le\frac{M^2}{n c^2}\lesssim_c V h^{-3/2}.
\]
Consequently (1) gives
\[
        \mathcal B(s)\le C_c \frac{V}{(ts)^{3/2}}
                                    e^{-2c^2 ts/M^2}.                \tag{12}
\]
This covers the whole dyadic list of YM-R199 with common constants even when \(L\) varies. On the other hand, if \(\mu M\to0\), then at **every** fixed \(L\) the time \(s=S\) has \(u\to0\) and the logarithm in (1) diverges with prefactor tending to one. Even a common bound without final decrease fails on that sequence. With a mass specified as a function of the mesh alone, arbitrarily fine hits for arbitrarily large fixed multipliers as in YM-R199 are possible precisely when \(\limsup_{M\to\infty} M\mu>0\). For sufficiency choose a subsequence with the displayed lower bound on \(M\mu\) and even multipliers.

For clarity, the finite budget of YM-R199 works in this Gaussian example with its own \(\mathcal E_0\) from (3). To verify the ingredients, the time transfer on two spatial fields is
\[
 T(x,y)=\exp[-t\|x-y\|^2/2-t(W(x)+W(y))/4],
 \qquad W(x)=\langle x,(\Delta_{\rm sp}+\mu^2 I)x\rangle .
\]
This is symmetric and Hilbert–Schmidt. With \(Z_j\) the integral at time length \(j\) and the same spatial size, the opposite slices have density \(Q(x,y)^2\) with \(Q=T^{m/2}/\sqrt{Z_m}\) and \(e^{-K_m}=Z_{2m}/Z_m^2=\operatorname{Tr} Q^4\) using operator powers. The square roots of the marginal densities are unit vectors \(f,g\). Jensen gives \(e^{-I(X;Y)/2}\le\langle f,Qg\rangle\le(\operatorname{Tr} Q^4)^{1/4}\), the last step by the operator norm. The chain rule revealing the sites of \(X\), followed by \(\log r\le r-1\) for their conditional density ratios, gives exactly the projection bound of YM-R199 (4). Indeed the density given the prefix and \(Y\) is the conditional expectation of \(F_{i,z}\) given \(Y\) under the pinned law.

For the centered pinned Gaussian let \(\mathscr L=d^*d\) be its scalar generator. Its one-form generator is \(\mathscr L\otimes I+Q_i\) by the commutator \([\partial_r,\partial_j^*]=(Q_i)_{jr}\). The gradient of the heat flow evolves by this operator, also directly from the Gaussian transition in section 1. In the weighted one-form estimate of YM-R199 section 2 the multiplier is constant on each time slice and the exponent differences across adjacent times have modulus at most \(\kappa\). In the symmetric part of the conjugated operator, each mixed matrix entry changes by its entry times the factor \(\cosh(\text{exponent difference})-1\). Only two temporal neighbors can contribute per row and the off-diagonal entries have magnitude at most \(t\). The error norm is therefore at most \(2t(\cosh\kappa-1)\), within the stated \(3t\) allowance. The unweighted quadratic form on a one-form \(\omega\) dominates \(\|d^*\omega\|^2\) by \(dd^*+d^*d\). These integrations by parts apply to the smooth bounded density tests at fixed \(z\) and their derivatives, preserved by the Gaussian heat kernels. Smooth compactly supported tests of the distant fields are dense in their Gaussian \(L^2\). Thus the propagation estimate and interval argument of YM-R199 (5)–(6) apply with the same constants.

In its (7) the last term becomes \(2\sqrt{S\mathcal E_0}\,e^{-L_J}\). By (3) and section 2, \(\mathcal E_0\lesssim t(V/(1+\mu^2)+1/(n\mu^2))\). Under \(\mu M\ge c\) the last term is \(O_c(m^{-3/2})\) since \(e^{-L_J}\le m^{-4}\). For \(J=\lceil2\log_2(3072\log m)\rceil\) the other terms have the summable majorant of YM-R199 section 5, a constant times \(2^{5j/4}e^{-2^{j/2}/768}\) for each summand, with the \(S\) term separate. By (12) each fixed-index bound tends to zero as \(L\) grows. This checks the full sufficient test after a fixed enlargement. No choice of the multiplier needs to depend on a particular mesh within the chosen subsequence.

### 7. Independent partition check and the mass convention

In the same spatial box write \(\cosh\omega_k=1+(\mu^2+\lambda_k^{\rm sp})/2\). Direct Gaussian integration gives
\[
     Z_j=(2\pi/t)^{jV/2}\prod_k[2\sinh(j\omega_k/2)]^{-1},
       \qquad K_m=\sum_k\log\coth(m\omega_k/2).                     \tag{13}
\]
Indeed the product of the temporal eigenvalues at fixed \(k\) is
\[
 \prod_{\ell=0}^{j-1} e^{\omega_k}
          |1-e^{-\omega_k+2\pi\mathrm i\ell/j}|^2
    =e^{j\omega_k}(1-e^{-j\omega_k})^2 .
\]
Taking \(2\log Z_m-\log Z_{2m}\) cancels the Gaussian normalization.

If \(M\mu\to0\), the spatial constant mode alone sends \(K_m\) to infinity at fixed \(L\). If \(M\mu\to c>0\) finite, at each fixed \(L\)
\[
 K_m\ \longrightarrow\
   \sum_{k\in\mathbb Z^3}
       \log\coth\!\left(\tfrac12\sqrt{(Lc)^2+\pi^2|k|^2}\right).
\]
For each fixed integer frequency this follows from the sine formula and \(\omega=2\operatorname{arsinh}(\sqrt{\mu^2+\lambda^{\rm sp}}/2)\). For large \(M\), \(m\omega_k\ge c_2(Lc+|k|)\) with an absolute \(c_2>0\), using \(\mu\le1\), the finite frequency range and \(\mu M\ge c/2\). The function \(\log\coth(y/2)=\log[(1+e^{-y})/(1-e^{-y})]\) is \(O(e^{-y})\) for \(y\ge1\). This gives summable domination and also shows that the positive fixed-\(L\) limit tends to zero as \(L\) grows. For \(\mu M\ge c\) the same upper control follows by monotonicity in \(\mu\). Thus the cost and the weighted profile here detect the same light-mass obstruction without an assertion that a single heat value controls the cost.

The mass in (1) is **inside** the common factor \(t\). For a precision written \(t\Delta+\widetilde\mu^2 I\), use \(\mu=\widetilde\mu/\sqrt t\). In particular \(\widetilde\mu=c/M\) with \(t\to\infty\) lies on the obstructed side.

## Not done / not checked

GAP: the Gaussian conditional mean is linear, its conditional covariance is independent of the observed values and each deletion uses a principal submatrix of one fixed positive precision. These facts permit (2), (6) and the order-independent comparison (4). They do not follow for Wilson links from locality or from a bound on off-diagonal Hessian entries. The Wilson heat tests use nonlinear conditional densities and the pinned operator changes with the field. We have no Wilson analogue of the spectral overlap estimate and no physical seed or mass-gap proof.

## Resume here

Seek a substitute for (6) that controls the sum of the **overlaps** of successive conditional densities, with the true marginal divisors, by a comparison between the original measure and the one cut at the revealed slice. The count in (4) shows why the positive modes created during pinning need their own estimate even after the initial constant mode has been isolated.
