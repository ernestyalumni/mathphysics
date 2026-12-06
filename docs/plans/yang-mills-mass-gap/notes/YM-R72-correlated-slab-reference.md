# YM-R72. A rank-one slab reference with a Wilson boundary law

Request R-16 of the PI. Base: the temporal-slab paper `notes/YM-R71-temporal-slabs.md` at `51e2ee2`, with the author's clarification `6b50f33` (both copies of a slab carry the same mark parameter). Evidence: `ledger/evidence/YM-R72/`. Author: claude-opus55-r72 (Claude Opus 5.5).

## Result

1. **Algebra.** For any positive, normalized, gauge-invariant references \(h_b\) and constants \(c_b>0\), the interpolation \(T_b(z)=c_b(\Pi_{h_b}+zE_b)\), \(E_b=T^{w_b}/c_b-\Pi_{h_b}\), keeps \(Z_{\rm double}=Z_{\rm short}^2\) whenever one slab parameter vanishes, so \(2\log Z_{\rm short}-\log Z_{\rm double}=O(z^m)\). The \(c_b\) and the normalization of \(h\) cancel from \(\kappa\); for \(h_\mu\propto\prod_pe^{\mu\tau(U_p)/2}\) that normalization is the spatial Wilson partition function.
2. **A small rank-one residual is the original gap.** For fixed \(h\), repeating the step lowers the residual only to \(\sqrt{1-\langle h,\psi_0\rangle^2}\) (operator norm) or \(\tanh\operatorname{osc}\log(\psi_0/h)\) (sup norm). For all \(h,c\), \(\|T^w/c-\Pi_h\|\ge r^w/(1+r^w)\), \(r=\lambda_1/\lambda_0\), with equality at the vacuum. So residual \(\delta\) at width \(w\) is attainable iff \(E_1w\ge\log((1-\delta)/\delta)\), which is \(15.7\) at R71's \(\delta\). Any R71-type bound \(\kappa\le A\,m\,r_0^{-m}\) at width \(\ell\) forces \(E_1\ge\log r_0/\ell\) in that spatial box.
3. **Replacement for the product-boundary recurrence.** With boundary law \(\nu=h^2\,\mathrm{Haar}\), recurrence (3) of R71 needs one of two inputs. The first is the re-expansion \(h^2\propto\prod_p(1+g_p)\), whose marks have size \(\approx\mu\) and so force \(\mu\lesssim\delta\). The second is a tree-graph bound on the truncated correlations of \(\nu\), i.e. strong mixing of the three-dimensional SU(2) Wilson measure at the needed coupling \(\mu\approx1.2\)–\(1.8\,\beta\).
4. **One square at \(\lambda=\beta\).** The constant reference of R71 has sup-norm floor \(0.9999\) at \(\beta=4\), whatever the width. The best Wilson boundary law reaches R71's \(\delta=1.51\cdot10^{-7}\) only for \(\beta\le0.7057\), and \(1/2\) only for \(\beta\le7.345\); the misfit sits at holonomies near \(-1\). In operator norm its floor is \(5\cdot10^{-3}\) at \(\beta=4,8\) and \(1.4\cdot10^{-3}\) at \(\beta=32\).
5. **Two adjacent squares at \(\lambda=\beta\).** Even the best product \(f(A)g(B)\) of arbitrary class functions leaves an operator floor of \(0.020,\,0.039,\,0.045,\,0.048\) at \(\beta=4,8,12,16\). These values fit \(0.0561-0.135/\beta\); the Gaussian limit is \(0.0561\). The shared link carries a residual that does not vanish at weak coupling, whereas the one-square floor tends to zero.
6. **Weak magnetic coupling.** The explicit \(\mu_1=\lambda(1+\rho_2^4)/(1-\rho_2^4)\) lowers the one-square sup floor from \(\approx\mu_1\) to \(\approx0.03\,\mu_1^2\) at \(\beta=16\). At R71's \(\delta\) the window widens from \(\lambda\beta\lesssim5\cdot10^{-7}\) to \(\lambda\beta\lesssim7\cdot10^{-3}\), still \(\lambda=O(1/\beta)\); on two squares the best product floor scales as \(\lambda^2\).
7. **Fixed boxes versus side \(2t\).** The one- and two-square gaps (limits \(3.526\), \(3.134\)) are set by the lattice spacing. That is why the exact local vacuum reaches R71's \(\delta\) there at width at most 8. On side \(2t\), item 2 demands \(E_1(2t)\,t\ge15.7\,m\), more than the gap content \(E_1(2t)\,t\ge3.79\) of the seed. **Verdict.** There is no improvement at isotropy, and no new bound on \(\kappa\) for side \(2t\). The obstruction is precise: in sup norm for the Wilson boundary law on one square, in operator norm for every product reference on two squares. Small rank-one residuals are equivalent to the original gap.

## Labels

- Items 1–3 and Lemmas A, B as general statements: **conjectured** (paper proofs below; elementary, not kernel-checked).
- One-square numbers (items 4, 6): **reproduced** in the sense of the program's finite checks. Two independent floating-point implementations (character basis with Bessel functions; positive kernels on a quadrature grid without Bessel functions) agree on eigenvalues to relative \(3\cdot10^{-14}\) and on overlaps to six printed digits. Grid refinement \(G=128\to256\) changes floors in the fourth digit at most. Sup-norm values are maxima over grid points, hence lower bounds for the true suprema up to rounding, the direction the obstruction uses.
- Two-square numbers (items 5, 6): **reproduced** with independent checks. The \(6j\) matrix elements agree with explicit Clebsch–Gordan sums (455 elements, \(5.9\cdot10^{-15}\)). The reduction to one square reproduces the one-square spectrum and overlaps to \(10^{-15}\). \(V_AV_B=V_BV_A\) holds to \(2\cdot10^{-13}\). Truncations \(K\ge10^{-16}\) and \(10^{-22}\) give identical printed digits.
- No number is interval-certified.
- The Gaussian-limit values \(3.526\), \(3.134\), \(0.0561\) and the \(1/\beta\) fit: **conjectured** (semiclassical model; consistent with the data, not proved).
- Window conversions in item 6: **conjectured** (read off from fitted constants).
- The bearing of one- and two-square floors on the side-\(2t\) torus: **conjectured**, argued in §6, not proved.

## Evidence

### Setting

Use the R71 notation: \(H=L^2(G^E)\), \(G=\mathrm{SU}(2)\), gauge projection \(P\), electric operator \(K\) (one-link eigenvalues \(\rho_n=I_n(\beta)/I_1(\beta)\) on dimension \(n\)), magnetic multiplication \(V=e^{\lambda\sum_p\tau(U_p)}\), \(\tau=\operatorname{tr}/2\). Put \(T=V^{1/2}KV^{1/2}\) on \(PH\). It is positive (all \(\rho_n>0\)) and trace class, and \(Z_n/a_0^{n|E|}=\operatorname{Tr}_H[(VK)^nP]=\operatorname{Tr}_{PH}T^n\) by cyclicity. Let \(\lambda_0>\lambda_1\ge\cdots\) be its eigenvalues on \(PH\), \(\psi_0>0\) the vacuum (Perron–Frobenius: the Haar kernel of \(T^w\) is positive), \(r=\lambda_1/\lambda_0\), \(E_1=-\log r\). Write \(\delta_{\rm R71}=1/(100\cdot257^2)=1.514\cdot10^{-7}\) for the mark bound in R71's (1).

### 1. Rank-one references: normalizations, widths, missing slab

A reference for slab \(b\) is \((c_b,h_b)\) with \(c_b>0\), \(h_b\in PH\), \(\|h_b\|=1\), \(h_b>0\). Its Haar kernel is \(c_bh_b(x)h_b(y)\). Put \(E_b=T^{w_b}/c_b-\Pi_{h_b}\) and \(T_b(z)=c_b(\Pi_{h_b}+zE_b)\); \(T_b(1)=T^{w_b}\). Define
\[
Z_{\rm s}(z)=\operatorname{Tr}\prod_{b=0}^{m-1}T_b(z_b),\qquad
Z_{\rm d}(z)=\operatorname{Tr}\Big(\prod_{b=0}^{m-1}T_b(z_b)\Big)^2 ,
\]
with the same \(z_b\), \(w_b\), \(c_b\), \(h_b\) on both copies of slab \(b\) in the double (the clarification `6b50f33`).

*Normalizations.* \(Z_{\rm s}=(\prod_bc_b)\operatorname{Tr}\prod_b(\Pi_{h_b}+z_bE_b)\) and \(Z_{\rm d}=(\prod_bc_b)^2\operatorname{Tr}(\cdots)^2\), so the \(c_b\) drop out of \(2\log Z_{\rm s}-\log Z_{\rm d}\) for every \(z\); only the normalized residual \(E_b\) matters. If one prefers the unnormalized product \(\tilde h_\mu=\prod_pe^{\mu\tau(U_p)/2}\), then \(\|\tilde h_\mu\|^2=Z_\Lambda(\mu)=\int\prod_pe^{\mu\tau(U_p)}\,dx\), the spatial Wilson partition function; replacing \((c,h)\) by \((c/Z_\Lambda(\mu),\tilde h_\mu)\) leaves \(T_b(z)\) unchanged, so \(Z_\Lambda(\mu)\) never has to be computed. On one square \(Z_\Lambda(\mu)=2I_1(\mu)/\mu\); on two adjacent squares it is the square of this, since the two plaquette holonomies of a planar graph are independent Haar variables. The optimal constants are explicit: for the kernel residual, with \(M,m'\) the supremum and infimum of \(T^w(x,y)/(h(x)h(y))\), \(c=(M+m')/2\) gives \(\sup|T^w/(c\,h\otimes h)-1|=(M-m')/(M+m')=\tanh(\tfrac12\operatorname{osc}\log(T^w/h\otimes h))\); for the operator residual at \(h=\psi_0\), \(c=\lambda_0^w+\lambda_1^w\) gives \(r^w/(1+r^w)\).

*Missing slab.* If \(z_b=0\), then \(\prod T_{b'}(z_{b'})\) is cyclically equivalent to \(c_b|h_b\rangle\langle h_b|A\) with \(A=T_{b+1}\cdots T_{b-1}\). Hence \(Z_{\rm s}=c_b\langle h_b,Ah_b\rangle\) and \(Z_{\rm d}=c_b^2\langle h_b,Ah_b\rangle^2\), so \(Z_{\rm d}=Z_{\rm s}^2\) identically in the other parameters, complex ones included. In kernel form, \(c_bh_b(x)h_b(y)\) separates the two neighboring cuts, and on the double the two cuts produce two copies of the same short integral. At \(z=0\), \(Z_{\rm s}(0)=\prod_bc_b\langle h_b,h_{b+1}\rangle>0\) because the \(h_b\) are positive, so the logarithms are defined near the origin. Exactly as in R71 every monomial of \(2\log Z_{\rm s}-\log Z_{\rm d}\) contains every \(z_b\), and at \(z_b=z\) all coefficients of degree below \(m\) vanish. Gauge invariance of \(h_b\) makes \(\Pi_{h_b}\) commute with \(P\), so the one projection per slab of R71 is unaffected. Nothing here uses \(h_b=1\).

*Repeated widths.* Since \(T^w/\lambda_0^w\to\Pi_{\psi_0}\) in trace norm, for fixed \(h\) one has \(\min_c\|T^w/c-\Pi_h\|\to\min_a\|a\Pi_{\psi_0}-\Pi_h\|=\sin\phi\), \(\cos\phi=\langle h,\psi_0\rangle\) (the two-dimensional eigenvalue problem gives the minimum at \(a=1\)). For continuous positive kernels on a compact group, \(T^w(x,y)/\lambda_0^w\to\psi_0(x)\psi_0(y)\) uniformly (for \(w\ge2\), Cauchy–Schwarz bounds the excited part by \(r^{w-2}\lambda_0^{-2}(T^2(x,x)\,T^2(y,y))^{1/2}\)), and \(\psi_0\) is bounded below by a positive constant, so the optimal kernel residual tends to \(\tanh\operatorname{osc}\log(\psi_0/h)\). Between, \(E(w)\) equals its floor plus \(O(r^w)\). Repeating a step therefore removes only excited components; it cannot remove a mismatch between \(h\) and \(\psi_0\). This is the exact form of the R71 obstacle: with \(h=1\) and \(\lambda>0\) the floor is \(\tanh\operatorname{osc}\log\psi_0>0\) at every width. At \(\lambda=0\) the constant is the exact vacuum and the R71 slabs are the case \(h=\psi_0\).

### 2. Two lower bounds

**Lemma A (rank-one floor).** For every unit \(h\) and \(c>0\), \(\delta:=\|T^w/c-\Pi_h\|\ge r^w/(1+r^w)\), with equality at \(h=\psi_0\), \(c=\lambda_0^w+\lambda_1^w\). Moreover \(\sup_{x,y}|T^w(x,y)/(c\,h(x)h(y))-1|\ge\delta\).

*Proof.* Put \(R=T^w/c-\Pi_h\). The span of \(\psi_0,\psi_1\) contains a unit \(v\perp h\), and \(\langle v,Rv\rangle=\langle v,T^wv\rangle/c\ge\lambda_1^w/c\), so \(\delta\ge\lambda_1^w/c\). Also \(\langle h,Rh\rangle\ge-\delta\) gives \(\lambda_0^w/c\ge\langle h,T^wh\rangle/c\ge1-\delta\). If \(\delta<1\), \(r^w\le\delta/(1-\delta)\), which is the claim; if \(\delta\ge1\) it is trivial. Equality: \(R=\operatorname{diag}(\lambda_0^w/c-1,\lambda_1^w/c,\ldots)\) in the eigenbasis. For the kernel: \(f\mapsto f/h\) is unitary from \(L^2(\mathrm{Haar})\) onto \(L^2(\nu)\), \(\nu=h^2\,\mathrm{Haar}\), and carries \(R\) to the operator with kernel \(T^w/(c\,h\otimes h)-1\) relative to the probability \(\nu\otimes\nu\); its norm is at most its Hilbert–Schmidt norm, hence at most its supremum. \(\square\)

So the hypothesis "some rank-one reference has residual \(\le\delta\) at width \(w\)" is equivalent to \(E_1w\ge\log((1-\delta)/\delta)\); at \(\delta_{\rm R71}\) the right side is \(15.70\).

**Lemma B (an R71-type bound certifies a gap).** Fix a spatial box and a width \(\ell\). If \(\kappa(m)=2\log\operatorname{Tr}T^{m\ell}-\log\operatorname{Tr}T^{2m\ell}\le A\,m\,r_0^{-m}\) for all large \(m\), with \(A\) independent of \(m\), then \(r^\ell\le1/r_0\).

*Proof.* With \(p_i=\lambda_i^{m\ell}/\sum_j\lambda_j^{m\ell}\), \(\kappa=-\log\sum_ip_i^2\ge-\log p_0\ge\log(1+r^{m\ell})\). Hence \(r^{m\ell}\le e^{Amr_0^{-m}}-1\); take \(m\)-th roots and let \(m\to\infty\). \(\square\)

R71's (5) has this form with \(r_0=2\), uniformly in the spatial side, so wherever it applies it proves \(E_1\ge(\log2)/\ell\) in every spatial volume. An isotropic version with any reference at width \(\ell\le t/m\) would prove \(E_1(2t)\,t\ge m\log2\). For comparison, \(\kappa\le1/45\) at side \(2t\) and time \(t\) gives \(\sum_ip_i^2\ge e^{-1/45}\), so \(p_0\ge0.978\) and \(E_1(2t)\,t\ge-\log(e^{1/45}-1)=3.79\). The seed carries more than the gap (it controls the multiplicity of low states), so neither statement implies the other; but the slab-residual hypothesis at \(\delta_{\rm R71}\) is a gap assumption stronger than the seed's gap content.

### 3. What replaces the product-boundary recurrence

Under \(f\mapsto f/h\) the slab operator has kernel \(S_b=T^{w_b}/(c_b\,h\otimes h)\) relative to \(\nu\otimes\nu\), and the reference is the constant kernel. The partition polynomials become integrals over independent \(\nu\)-distributed cuts. R71's recurrence (3) used that the expectation of a product of marks over vertex-disjoint, nonadjacent clusters factors; that needs a product measure. Two routes remain.

(i) *Exact re-expansion.* Write \(h^2\,dx=\big(\prod_pa(\mu)(1+g_p)/Z_\Lambda(\mu)\big)dx\), \(g_p=e^{\mu\tau(U_p)}/a(\mu)-1\), \(a(\mu)=2I_1(\mu)/\mu\). The constants cancel from \(\kappa\); the \(g_p\) join the mark gas with one mark per cut plaquette, and (3) holds verbatim on the enlarged graph. But \(\sup|g_p|=\mu+O(\mu^2)\), which forces \(\mu\lesssim\delta\), and the R71 magnetic marks, now \(e^{\lambda\sum_s\tau_p(s)-\mu(\tau_p(0)+\tau_p(w))/2}-1\), are not pointwise smaller. Nothing is gained pointwise.

(ii) *Connected correlations of \(\nu\).* Expanding \(\mathbb E_\nu\prod_{i\in A}f_i\) over the cluster components of \(A\) produces the joint cumulants of the cluster products under \(\nu\). If \(\nu\) satisfies a tree-graph bound \(|u_\nu(F_1,\ldots,F_k)|\le\prod_j\|F_j\|_\infty\sum_{\text{trees}}\prod_{\text{edges}}\varepsilon e^{-d/\xi}\), uniform in boundary conditions, then clusters linked by cumulants form larger polymers and (3)–(4) go through with a smaller disk, provided \(\varepsilon\) is small against the degree \(D\). For \(\nu=h_\mu^2\,\mathrm{Haar}\) on a closed three-dimensional spatial complex (Bianchi identities make the plaquette variables dependent), this is strong mixing of the three-dimensional SU(2) Wilson measure at coupling \(\mu\). It is available from convergent strong-coupling expansions at small \(\mu\) (from memory, unverified), i.e. in the same regime as (i). The one-square data below place the useful \(\mu\) at \(1.2\)–\(1.8\,\beta\) at isotropy, where such a bound would be a uniform mass gap for weakly coupled three-dimensional lattice Yang–Mills, which is open (from memory, unverified). A reference that also carries the inter-plaquette correlations of §5 makes \(\nu\) correlated even on planar boxes.

On one square, and on two squares sharing a link, the plaquette holonomies are independent Haar variables, so \(\nu_{h_\mu}\) and every product \(\nu_{f\otimes g}\) are product measures and neither route is needed there. The toy boxes below therefore isolate the shape of the reference and are the most favorable case for it.

### 4. One SU(2) square

Gauge-invariant states are class functions of the holonomy \(U\sim\operatorname{diag}(e^{i\theta},e^{-i\theta})\), Haar measure \((2/\pi)\sin^2\theta\,d\theta\). Four temporal walls give \(K\chi_n=\rho_n^4\chi_n\); \(V=e^{\lambda\cos\theta}\); \(h_\mu=e^{\mu\cos\theta/2}/\sqrt{2I_1(\mu)/\mu}\). First-order perturbation of \(T\) about \(\lambda=0\) gives \(\psi_0\propto1+\tfrac\lambda2\frac{1+\rho_2^4}{1-\rho_2^4}\cos\theta+O(\lambda^2)\), whence \(\mu_1\). The best member \(\mu_\infty\) minimizes \(\operatorname{osc}\log(\psi_0/h_\mu)\) (a convex problem); \(\mu_{\rm op}\) maximizes \(\langle h_\mu,\psi_0\rangle\). Both use \(\psi_0\) and serve only as lower bounds for the whole family.

*Method 1* (characters): \(\chi_n=\sin n\theta/\sin\theta\), \(\langle\chi_n,e^{x\cos}\chi_{n'}\rangle=I_{|n-n'|}(x)-I_{n+n'}(x)\); the nonzero spectrum of \(T\) is that of \(D\,V\,D\), \(D=\operatorname{diag}(\rho_n^2)\), truncated at \(n\le120\) with Weyl error at most \(2e^\lambda\rho_{121}^2\) (printed; at most \(1.3\cdot10^{-120}\)). *Method 2* (no Bessel functions): the class kernel of one link is \(e^{\beta\cos\theta\cos\theta'}\sinh(\beta\sin\theta\sin\theta')/(\beta\sin\theta\sin\theta'\,a_0)\) (average over the relative axis); it is composed four times by the trapezoid rule on \(\theta_k=k\pi/G\), and \(T^w\) is built by products of positive matrices, so kernel values near \(\theta=\pi\) keep their relative accuracy. The vacuum on the grid comes from \(2^{14}\) steps of positive power iteration.

Equal bare couplings \(\lambda=\beta\) (\(G=128\); kernel floors are \(w\to\infty\) limits; "op" is the operator-norm floor; the last column is the first width at which the exact one-square vacuum reaches \(\delta_{\rm R71}\)):

| \(\beta\) | \(E_1\) | kernel: \(h=1\) | \(h_\lambda\) | best \(h_\mu\) | \(\min_\mu\operatorname{osc}\log\frac{\psi_0}{h_\mu}\) | op: \(h=1\) | \(h_\lambda\) | best \(h_\mu\) | \(\psi_0\) width |
|---|---|---|---|---|---|---|---|---|---|
| 0.5 | 8.390 | 0.4623 | 2.32e-4 | 5.4e-9 | 5.4e-9 | 0.124 | 5.7e-5 | <1e-8 | 3 |
| 1 | 5.827 | 0.7643 | 6.42e-3 | 4.0e-6 | 4.0e-6 | 0.243 | 1.5e-3 | 9.4e-7 | 3 |
| 2 | 3.821 | 0.9719 | 0.1242 | 1.41e-3 | 1.41e-3 | 0.465 | 0.0246 | 2.7e-4 | 5 |
| 4 | 3.241 | 0.99992 | 0.795 | 0.0798 | 0.0800 | 0.761 | 0.115 | 5.1e-3 | 7 |
| 8 | 3.399 | \(1-10^{-10}\) | 0.99955 | 0.585 | 0.671 | 0.916 | 0.170 | 5.0e-3 | 7 |
| 16 | 3.468 | 1 | 1 | 0.985 | 2.456 | 0.971 | 0.191 | 2.7e-3 | 7 |
| 32 | 3.498 | 1 | 1 | 0.999996 | 6.607 | 0.990 | 0.200 | 1.4e-3 | 8 |

Bisection in \(\beta\) at \(\lambda=\beta\) (`one_square threshold`): the best kernel floor of the family crosses \(\delta_{\rm R71}\) at \(\beta=0.7057\) (\(\mu=0.7070\)), \(0.01\) at \(\beta=2.669\) (\(\mu=3.015\)), and \(1/2\) at \(\beta=7.345\) (\(\mu=11.00\)). The minimizing \(\mu_\infty\) is \(1.27\beta\) at \(\beta=4\) and \(1.83\beta\) at \(\beta=32\); \(\mu_{\rm op}\) is \(1.23\beta\) to \(1.40\beta\). The explicit choice \(\mu=\lambda\) (the cut slice's own action) is never the best at isotropy, and the perturbative \(\mu_1\) overshoots badly there (\(\mu_1=337\) at \(\beta=32\)).

Weak magnetic coupling (\(G=128\)):

| \(\beta\) | \(\lambda\) | \(E_1\) | \(\mu_1\) | kernel: \(h=1\) | \(h_{\mu_1}\) | best | op: \(h=1\) | \(h_{\mu_1}\) | \(\psi_0\) width |
|---|---|---|---|---|---|---|---|---|---|
| 1 | 0.5 | 5.737 | 0.5033 | 0.4647 | 3.46e-5 | 1.07e-6 | 0.125 | 8.6e-6 | 4 |
| 1 | 0.05 | 5.706 | 0.05033 | 0.0503 | 3.56e-8 | 1.10e-8 | 0.0126 | 9.3e-9 | 3 |
| 4 | 0.2 | 1.683 | 0.2923 | 0.2840 | 7.94e-4 | 6.56e-4 | 0.0728 | 1.9e-4 | 11 |
| 4 | 0.02 | 1.674 | 0.02923 | 0.0292 | 6.73e-6 | 6.60e-6 | 0.0073 | 1.7e-6 | 11 |
| 16 | 1/17 | 0.390 | 0.3079 | 0.2981 | 2.96e-3 | 2.71e-3 | 0.0765 | 7.1e-4 | 45 |
| 16 | 0.1/17 | 0.387 | 0.03079 | 0.0308 | 2.75e-5 | 2.72e-5 | 0.0077 | 6.8e-6 | 45 |

The constant-reference floor is \(\tanh\mu_1\approx\mu_1\); the \(h_{\mu_1}\) floor scales as \(\mu_1^2\) (a factor 10 in \(\lambda\) gives a factor 108 at \(\beta=16\) and 118 at \(\beta=4\)). With \(\mu_1\approx\lambda\beta/3\) for large \(\beta\), the floor \(\le\delta_{\rm R71}\) needs \(\lambda\beta\lesssim3\cdot1.5\cdot10^{-7}\) for \(h=1\) and \(\lambda\beta\lesssim3\sqrt{1.5\cdot10^{-7}/0.03}\approx7\cdot10^{-3}\) for \(h_{\mu_1}\). The window stays \(O(1/\beta)\): \(\mu_1\) is the first term of an expansion in \(\lambda/(1-\rho_2^4)\approx\lambda\beta/6\).

*What failed at isotropy on one square.* The sup norm, i.e. uniformity over all boundary holonomies including those near \(-1\), is what breaks the Wilson family: \(\log\psi_0\) is not affine in \(\cos\theta\), and the deviation grows with \(\beta\) in the tails, where \(\psi_0\) and \(h_\mu\) are both exponentially small. In \(L^2\) the family is good and improves like \(1/\beta\), because near the identity both are Gaussian. R71's analytic tail needs pointwise bounds, or at least \(L^{D+1}(\nu)\) bounds (by Hölder over a proper coloring of the mark graph), and with \(D=256\) these see the tails. Section 5 shows that on two squares even the \(L^2\) residual of every product reference stays of order \(0.05\).

### 5. Two adjacent SU(2) squares

*Model.* The squares share one spatial link. Contracting degree-two vertices leaves a theta graph: a left path of three links, the shared link, a right path of three links. Gauge-invariant states have the orthonormal spin-network basis \(|a,J,b\rangle\) (doubled spins on the three paths; triangle rule, \(a+J+b\) even), and \(K|a,J,b\rangle=\rho_{a+1}^3\rho_{J+1}\rho_{b+1}^3|a,J,b\rangle\). In the gauge where the shared link is the identity, \(e_{aJb}\propto\psi_{aJb}(A,B)=\operatorname{Tr}[P_J(D^a(A)\otimes D^b(B))]\) with \(\|\psi_{aJb}\|^2=d_J/(d_ad_b)\), \(d_x=x+1\), where \(A,B\) are the two plaquette holonomies (independent Haar) and \(P_J\) projects \(V_a\otimes V_b\) onto spin \(J\). With the Clebsch–Gordan isometries \(C_{a'}:V_{a'}\to V_k\otimes V_a\), \(\chi_k(A)\psi_{aJb}=\sum_{a',J'}x\,\psi_{a'J'b}\) with
\[
x=\operatorname{Tr}\big[(1_k\otimes P_J)(C_{a'}\otimes1)P_{J'}(C_{a'}^*\otimes1)\big]/d_{J'}\ \ge0,
\]
a trace of a product of two orthogonal projections. The recoupling coefficient between \(((k\,a)a',b)J'\) and \((k,(a\,b)J)J'\) evaluates it as \(x=d_{a'}d_J\{k\,a\,a';b\,J'\,J\}^2\). In the orthonormal basis,
\[
\langle a',J',b|\chi_k(A)|a,J,b\rangle=\sqrt{d_ad_{a'}d_Jd_{J'}}\;\{a\,J\,b;J'\,a'\,k\}^2 ,
\]
and symmetrically for \(B\). \(V_A=e^{\lambda\tau(A)}=\exp(\tfrac\lambda2\chi_{1/2}(A))\) is summed as a Taylor series of entrywise nonnegative matrices on a domain extended by \(6\lambda+30\) doubled units (no cancellation). \(V=V_AV_B\) uses the exact finite sum over the intermediate middle label. The nonzero spectrum of \(T\) is that of \(K^{1/2}VK^{1/2}\) on the basis truncated by \(K\ge\varepsilon\), with Weyl error at most \(2e^{2\lambda}\sqrt\varepsilon\). For class functions \(f,g\), \(\langle e_{aJb},f(A)g(B)\rangle=f_ag_b\sqrt{d_J/(d_ad_b)}\). Hence \(\langle\psi_0,f(A)g(B)\rangle=(Wf)^{\top}M(Wg)\), with \(W\) multiplication by \(e^{\lambda\cos\theta/2}\) in characters, \(M_{ab}=\sum_Ju_0[a,J,b]K^{1/2}[a,J,b]\sqrt{d_J/(d_ad_b)}/\sqrt{\nu_0}\), and \(u_0,\nu_0\) the top eigenpair of \(K^{1/2}VK^{1/2}\). The best product reference over all class functions is therefore the top singular value of \(WMW\), which is exact and cheap.

*Checks* (printed by the program): the \(\chi_{1/2}\) elements from the \(6j\) formula agree with explicit Clebsch–Gordan sums for all states with \(a,b\le6\) (455 elements, max difference \(5.9\cdot10^{-15}\)); freezing the right path and setting \(\lambda_B=0\) reproduces the one-square \(\lambda_0\), \(\lambda_1/\lambda_0\) and \(\langle\psi_0,h_\lambda\rangle\) of the independent one-square code to \(7\cdot10^{-16}\); \(V_AV_B\) and \(V_BV_A\), computed through different intermediate states, agree to \(2\cdot10^{-13}\); \(\langle0,0,0|V|0,0,0\rangle=(2I_1(\lambda)/\lambda)^2\). The one-square optimal \(\mu_{\rm op}\) found here by power iteration (for example \(22.0162\) at \(\beta=16\)) matches the grid code of §4.

Equal bare couplings \(\lambda=\beta\) (\(K\ge10^{-22}\); operator floors \(\sqrt{1-\text{overlap}^2}\); "bond factor" = best two-square \(h_\mu\otimes h_\mu\) overlap divided by the square of the best one-square \(h_\mu\) overlap; floors below \(10^{-7}\) are at the floating-point resolution of \(\sqrt{1-\text{overlap}^2}\)):

| \(\beta\) | basis | \(E_1\) two sq. | \(E_1\) one sq. | \(h=1\otimes1\) | best \(h_\mu\otimes h_\mu\) (\(\mu\)) | \(\phi_0\otimes\phi_0\) | best \(f\otimes g\) | bond factor |
|---|---|---|---|---|---|---|---|---|
| 0.5 | 34 | 8.3895 | 8.3900 | 0.175 | 8.6e-8 (0.500) | 1.0e-7 | 9.9e-8 | 1.000000 |
| 1 | 62 | 5.8203 | 5.8266 | 0.339 | 2.0e-5 (1.006) | 2.1e-5 | 2.0e-5 | 1.000000 |
| 2 | 123 | 3.7661 | 3.8207 | 0.621 | 1.74e-3 (2.13) | 1.88e-3 | 1.70e-3 | 0.999999 |
| 4 | 293 | 3.0814 | 3.2412 | 0.909 | 0.0216 (4.96) | 0.0215 | 0.0202 | 0.999792 |
| 6 | 497 | 3.1135 | 3.3449 | 0.971 | 0.0340 (7.90) | 0.0341 | 0.0328 | 0.999458 |
| 8 | 739 | 3.1255 | 3.3990 | 0.987 | 0.0397 (10.79) | 0.0401 | 0.0390 | 0.999237 |
| 12 | 1286 | 3.1312 | 3.4462 | 0.996 | 0.0452 (16.54) | 0.0460 | 0.0449 | 0.998989 |
| 16 | 1926 | 3.1326 | 3.4677 | 0.998 | 0.0480 (22.28) | 0.0489 | 0.0478 | 0.998856 |
| Gaussian limit | | 3.1336 | 3.5255 | 1 | | | 0.0561 | 0.998423 |

Here \(\phi_0\) is the one-square vacuum at the same couplings, the natural "product of local vacua". It is no better than the best Wilson pair, and the best product of arbitrary class functions improves on both by at most \(7\%\) (at \(\beta=4\)) and by \(0.4\%\) at \(\beta=16\). The bond factor, which would be one if the two-square vacuum were a product, decreases monotonically. Since the one-square floor of the best \(h_\mu\) tends to zero like \(1/\beta\), the two-square floor is carried by the shared link.

Weak magnetic coupling (\(K\ge10^{-22}\)):

| \(\beta\) | \(\lambda\) | \(E_1\) | \(h=1\otimes1\) | best \(h_\mu\otimes h_\mu\) | \(\phi_0\otimes\phi_0\) | best \(f\otimes g\) |
|---|---|---|---|---|---|---|
| 1 | 0.5 | 5.7349 | 0.176 | 5.5e-6 | 5.6e-6 | 5.5e-6 |
| 4 | 0.2 | 1.6809 | 0.103 | 4.5e-4 | 3.9e-4 | 3.9e-4 |
| 4 | 0.02 | 1.6740 | 0.0103 | 4.6e-6 | 3.9e-6 | 3.9e-6 |
| 16 | 1/17 | 0.3893 | 0.108 | 1.37e-3 | 9.9e-4 | 9.9e-4 |
| 16 | 0.1/17 | 0.3869 | 0.0109 | 1.4e-5 | 1.0e-5 | 1.0e-5 |

At weak magnetic coupling the vacuum is nearly a product and the residual of the best product is second order in \(\lambda\), as on one square.

*Gaussian limit.* Near the identity write \(U_p=\exp(i\,b_p\cdot\sigma)\), \(b_p\in\mathbb R^3\), and rescale \(y=\sqrt\beta\,b\). At \(\lambda=\beta\) the transfer for the plaquette variables becomes Gaussian. \(V^{1/2}\) contributes \(e^{-|y_p|^2/4}\) per plaquette, and \(K\) is a Gaussian convolution with covariance \(M\otimes1_3\), \(M=JJ^{\top}\) for the plaquette–link incidence \(J\). On one square \(M=4\); on two squares \(M=\begin{pmatrix}4&-1\\-1&4\end{pmatrix}\), with eigenvalues 3 and 5. For a mode of covariance \(m\), the fixed point of \(\omega\mapsto\tfrac12+u/(1+mu)\), \(u=\omega+\tfrac12\), gives the vacuum precision \(\omega(m)=\sqrt{1/4+1/m}\). The kernel \(e^{-(\frac14+\frac1{2m})(x^2+y^2)+xy/m}\) has Mehler ratio \(t\) with \(t+1/t=m+2\). Rotation-invariant (gauge-invariant) states need two quanta, so \(E_1=2\operatorname{arccosh}3=3.5255\) on one square and \(2\operatorname{arccosh}\tfrac52=3.1336\) on two. The two-square vacuum is \(\exp(-\tfrac12\sum Q_{ij}\,y_i\cdot y_j)\) with \(Q=\omega(M)\): \(Q_{11}=0.71729\), \(|Q_{12}|=0.04647\). Mehler's formula gives its singular values per component as \(\propto t^n\) with \(t+1/t=2Q_{11}/|Q_{12}|=30.87\), so \(t=0.03243\). The best product overlap is then \((1-t^2)^{3/2}=0.998423\), and the floor is \(0.0561\). The SU(2) data approach these values: two-square \(E_1\) is \(3.1326\) at \(\beta=16\); the floor fits \(0.0561-0.135/\beta\) to \(2.5\cdot10^{-4}\) for \(\beta\ge8\); the bond factor is \(0.99886\) at \(\beta=16\).

### 6. Fixed small boxes versus growing side

The one- and two-square gaps at isotropy stay near \(3.5\) and \(3.1\) as \(\beta\) grows; they are set by the box (one or two lattice spacings), not by the dynamics. That is why the exact local vacuum reaches \(\delta_{\rm R71}\) at width at most 8 on one square. On side \(2t\) the same reference quality requires, by Lemma A, \(E_1(2t)\ge15.7/w\), and by Lemma B an R71-type estimate at width \(\ell\le t/m\) requires \(E_1(2t)\,t\ge m\log2\).

The spatial-size dependence visible here goes the wrong way for local references. From one square to two, the best product floor at \(\beta=8\) grows from \(0\) (one square: the vacuum is a class function) and \(5.0\cdot10^{-3}\) (best \(h_\mu\)) to \(0.039\), and it does not vanish as \(\beta\to\infty\). If bond factors multiplied, the global overlap of the best product reference on a box with \(N_b\) adjacent plaquette pairs would be about \(0.9984^{N_b}\), below \(1/2\) once \(N_b\gtrsim440\), i.e. already on side 4. This is a heuristic, and it is optimistic. On a closed three-dimensional complex the Gaussian precision \(\omega(M)=\sqrt{1/4+M^{-1}}\) with \(M\sim|k|^2\) on long-wavelength transverse modes behaves like \(|k|^{-1}\), so the vacuum couples plaquettes at all distances. A local mark decomposition must then carry marks of size about \(0.05\) on every bond, far above any Kotecký–Preiss-type threshold for the mark graphs of R71 (\(\delta_{\rm R71}\) for degree 256). The input that would remove this is an accurate nonlocal reference, i.e. the vacuum correlations at the scale \(w\), which together with Lemma A is the gap assumption again.

### Commands and outputs

From `ledger/evidence/YM-R72/` (binaries go to a private build folder; Rust 1.97, no crates; both programs include `Rust/lattice-gauge/src/character.rs` by path for the Bessel series):

```
rustc -O --edition 2021 -o <build>/one_square one_square.rs
<build>/one_square threshold   > threshold.txt        # about 4 s
<build>/one_square 128 256     > one-square-G128.txt  # about 2 min
<build>/one_square 256 16      > one-square-G256.txt  # grid refinement (floors)
rustc -O --edition 2021 -o <build>/two_squares two_squares.rs
<build>/two_squares 1e-22 0.5,1,2,4,6,8,12,16 > two-squares-eps22.txt   # about 1 min
<build>/two_squares 1e-16 0.5,1,2,4,6,8,12,16 > two-squares-eps16.txt   # truncation check
```

Each block of the one-square outputs prints both methods' \(\lambda_0\) and \(\lambda_1/\lambda_0\) with their difference, the overlaps \(\langle h,\psi_0\rangle\) from both methods, the floors, the width scan (operator and kernel residuals for \(h=1,h_\lambda,h_{\mu_1}\), the best member, the vacuum, and \(r^w/(1+r^w)\)), and the first width with kernel residual \(\le\delta_{\rm R71}\). The program also checks that the operator residual of the computed vacuum equals \(r^w/(1+r^w)\) (Lemma A) to \(10^{-9}\) and prints a line when it does not; no such line occurs. The two-square outputs begin with the checks of §5, then one block per coupling.

Decisive lines:

```
isotropic best-family kernel floor crosses 1.5140e-7 at beta = 0.705723 (floor 1.5140e-7 at mu = 0.706960; G = 128)
isotropic best-family kernel floor crosses 0.500000 at beta = 7.345388 (floor 0.500000 at mu = 10.998705; G = 128)
check 1: chi_1/2 matrix elements, 6j formula vs Clebsch-Gordan sums: 455 elements, max |diff| = 5.8842e-15
beta 16.000000 lambda 16.000000 | basis  1926 | nu0 5.2844e11 nu1/nu0 0.043604 ... (E_1 3.132601) | ... comm 1.9576e-13
    overlaps with the two-square vacuum: ... best product f x g 0.998856 (floor 0.047821) ...
```

## Not done / not checked

- No interval arithmetic. Sup norms are grid maxima (lower bounds); upper bounds for the improvements in item 6 rely on grid refinement only.
- No bound on \(\kappa\) for the side-\(2t\) torus was attempted beyond the statements of §§1–2; nothing here proves that the one- or two-square floors bound marks on the torus. Section 6 gives the mechanism and a heuristic.
- The Gaussian limit is a semiclassical model; corrections were fitted, not derived. The three-dimensional Gaussian computation (best product overlap per plaquette on a periodic cube, with the Bianchi constraint) was not done.
- Route (ii) of §3: the tree-graph bound for the three-dimensional Wilson measure is cited from memory and not checked; the claim that it is open at weak coupling is from memory, unverified.
- Integrated-activity cluster expansions (Hölder over a coloring with small chromatic number) were not developed; §5 indicates that for product references they would face an \(L^2\) bond residual near \(0.05\).
- References with pair factors (for example \(e^{c\,\operatorname{tr}(AB^{-1})}\)) were not scanned on two squares; they make \(\nu\) correlated even there.

## Questions for the strategist

1. The obstruction for product references is now in operator norm, not only in sup norm, and it is \(\beta\)-independent per bond. Is a test of a nonlocal but explicit reference (the Gaussian vacuum functional with Wilson-line dressing) worth a packet, given that its boundary law has power-law correlations and route (ii) would then need a polynomial-decay cluster expansion?
2. Lemma B shows that any R71-type slab estimate certifies \(E_1\ge\log2/\ell\) in every spatial box. Should future slab proposals state the slab width relative to the expected correlation length up front?

## Resume here

Done: exact algebra (§1), Lemmas A and B (§2), the replacement analysis (§3), the one-square scan at equal and weak magnetic coupling (§4), two adjacent squares with checked spin-network matrix elements and the Gaussian limit (§5). Next, if wanted: the Gaussian best-product overlap per plaquette on a periodic cube of side \(L\) (transverse modes, Bianchi constraint) to turn §6's heuristic into a computed volume dependence; then a two-square test of a pair-factor reference to measure how much of the bond residual a local correlated \(\nu\) can absorb.
