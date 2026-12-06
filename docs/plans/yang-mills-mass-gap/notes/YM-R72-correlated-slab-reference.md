# YM-R72. A rank-one slab reference with a Wilson boundary law

Request R-16 of the PI. Base: the temporal-slab paper `notes/YM-R71-temporal-slabs.md` at `51e2ee2`, with the author's clarification `6b50f33` (both copies of a slab carry the same mark parameter). Evidence: `ledger/evidence/YM-R72/`. Author: claude-opus55-r72 (Claude Opus 5.5).

## Result

1. **Exact algebra.** For any slab widths, any constants \(c_b>0\) and any positive, normalized, gauge-invariant \(h_b\), the interpolation \(T_b(z)=c_b(\Pi_{h_b}+zE_b)\), \(E_b=T^{w_b}/c_b-\Pi_{h_b}\), keeps the R71 identity \(Z_{\rm double}=Z_{\rm short}^2\) whenever one slab parameter vanishes; hence \(2\log Z_{\rm short}-\log Z_{\rm double}=O(z^m)\). The \(c_b\) and the normalization of \(h\) (for the Wilson family \(h_\mu\propto\prod_p e^{\mu\tau(U_p)/2}\), the spatial Wilson partition function at coupling \(\mu\)) cancel from \(\kappa\) exactly. Constancy of the reference is not used.
2. **Repeated widths cannot remove a shape error, and a small residual is a gap.** For fixed \(h\) the optimal residuals converge, as \(w\to\infty\), to \(\sqrt{1-\langle h,\psi_0\rangle^2}\) (operator norm) and \(\tanh\operatorname{osc}\log(\psi_0/h)\) (kernel sup norm). For every \(h,c\): \(\|T^w/c-\Pi_h\|\ge r^w/(1+r^w)\), \(r=\lambda_1/\lambda_0\), with equality at the vacuum, and the kernel residual is at least as large. So a rank-one reference with residual \(\delta\) at width \(w\) exists **iff** \(E_1w\ge\log((1-\delta)/\delta)\): this is the original gap, not a substitute for it. Any R71-type bound \(\kappa\le A\,m\,r_0^{-m}\) at slab width \(\ell\) in a spatial box forces \(E_1\ge(\log r_0)/\ell\) in that box.
3. **Replacement for the product-boundary recurrence.** After the unitary \(f\mapsto f/h\), the reference becomes the projection onto constants in \(L^2(\nu)\), \(\nu=h^2\,\mathrm{Haar}\). Recurrence (3) of R71 then needs either the exact re-expansion \(h^2\propto\prod_p(1+g_p)\), whose boundary marks have size about \(\mu\) and force \(\mu\lesssim\delta\), or a tree-graph bound on the truncated correlations of \(\nu\), which for the Wilson family is strong mixing of the three-dimensional SU(2) Wilson measure at coupling \(\mu\). On one square or two adjacent squares \(\nu\) is a product over plaquettes, so these toy boxes test only the shape of the reference.
4. **One SU(2) square, equal bare couplings \(\lambda=\beta\)** (two independent methods agree to \(10^{-14}\)). The R71 constant reference has kernel floor \(0.46,\,0.76,\,0.97,\,0.9999\) at \(\beta=0.5,1,2,4\) and \(1-O(e^{-12})\) beyond: no width helps. Over the whole Wilson family the best kernel floor is \(\le\delta_{\rm R71}=1.514\cdot10^{-7}\) only for \(\beta\le0.7057\), \(\le0.01\) only for \(\beta\le2.669\), \(\le1/2\) only for \(\beta\le7.345\); at \(\beta=4,8,16,32\) it is \(0.080,\,0.585,\,0.985,\,1-4\cdot10^{-6}\), because \(\min_\mu\operatorname{osc}\log(\psi_0/h_\mu)=0.080,\,0.67,\,2.46,\,6.61\) grows about linearly in \(\beta\) (holonomies near \(-1\)). In the operator norm the best member does well: floor \(5.1,\,5.0,\,2.7,\,1.4\) (\(\times10^{-3}\)), decreasing like \(1/\beta\), against \(0.76\)–\(0.99\) for the constant reference.
5. **Weak magnetic coupling.** The explicit first-order choice \(\mu_1=\lambda(1+\rho_2^4)/(1-\rho_2^4)\), \(\rho_2=I_2(\beta)/I_1(\beta)\), lowers the one-square kernel floor from about \(\mu_1\) (constant reference) to about \(c_\beta\mu_1^2\), \(c_4\approx0.009\), \(c_{16}\approx0.03\). At \(\delta_{\rm R71}\) this widens the one-square window from \(\lambda\beta\lesssim5\cdot10^{-7}\) to \(\lambda\beta\lesssim7\cdot10^{-3}\); it is still \(\lambda=O(1/\beta)\).
6. **Fixed box versus side \(2t\).** On one square the exact one-square vacuum reaches \(\delta_{\rm R71}\) at widths 3–8 for every \(\beta\le32\), only because the one-square gap \(E_1\approx3.2\)–\(3.5\) is a lattice-scale gap. On side \(2t\), item 2 requires \(E_1(2t)\,t\ge15.7\,m\) for \(m\) slabs at \(\delta_{\rm R71}\), stronger than the gap content \(E_1(2t)\,t\ge3.79\) of the seed \(\kappa\le1/45\). **Verdict: no certified improvement at isotropy; a precise obstruction for the Wilson-family boundary law in the sup norm used by R71, and an exact equivalence between small rank-one residuals and the original gap.**

## Labels

- Items 1–3 as general statements: **conjectured** (paper proofs below; elementary, not kernel-checked).
- Item 4–6 numbers: **reproduced** in the sense of the program's finite checks: two independent floating-point implementations (character basis with Bessel functions; positive kernels on a quadrature grid with no Bessel functions) agree on eigenvalues to relative \(3\cdot10^{-14}\) and on overlaps to six printed digits; grid refinement \(G=128\to256\) is recorded. They are not interval-certified. Sup-norm values are maxima over grid points and therefore lower bounds for the true suprema up to rounding, which is the direction used by the obstruction.
- Item 5, the window conversion \(\lambda\beta\lesssim\ldots\): **conjectured** (read off from the fitted constants; one square only).
- The relevance of one-square floors to the side-\(2t\) torus: **conjectured**, argued below, not proved.

## Evidence

### Setting

Use the R71 notation: \(H=L^2(G^E)\), \(G=\mathrm{SU}(2)\), gauge projection \(P\), electric operator \(K\) (one-link eigenvalues \(\rho_n=I_n(\beta)/I_1(\beta)\) on dimension \(n\)), magnetic multiplication \(V=e^{\lambda\sum_p\tau(U_p)}\), \(\tau=\operatorname{tr}/2\). Put \(T=V^{1/2}KV^{1/2}\) on \(PH\). It is positive (all \(\rho_n>0\)) and trace class, and \(Z_n/a_0^{n|E|}=\operatorname{Tr}_H[(VK)^nP]=\operatorname{Tr}_{PH}T^n\) by cyclicity. Let \(\lambda_0>\lambda_1\ge\cdots\) be its eigenvalues on \(PH\), \(\psi_0>0\) the vacuum (Perron–Frobenius: the Haar kernel of \(T^w\) is positive), \(r=\lambda_1/\lambda_0\), \(E_1=-\log r\).

### 1. Rank-one references: normalizations, widths, missing slab

A reference for slab \(b\) is \((c_b,h_b)\) with \(c_b>0\), \(h_b\in PH\), \(\|h_b\|=1\), \(h_b>0\). Its Haar kernel is \(c_bh_b(x)h_b(y)\). Put \(E_b=T^{w_b}/c_b-\Pi_{h_b}\) and \(T_b(z)=c_b(\Pi_{h_b}+zE_b)\); \(T_b(1)=T^{w_b}\). Define
\[
Z_{\rm s}(z)=\operatorname{Tr}\prod_{b=0}^{m-1}T_b(z_b),\qquad
Z_{\rm d}(z)=\operatorname{Tr}\Big(\prod_{b=0}^{m-1}T_b(z_b)\Big)^2 ,
\]
with the same \(z_b\), \(w_b\), \(c_b\), \(h_b\) on both copies of slab \(b\) in the double (the clarification `6b50f33`).

*Normalizations.* \(Z_{\rm s}=(\prod_bc_b)\operatorname{Tr}\prod_b(\Pi_{h_b}+z_bE_b)\) and \(Z_{\rm d}=(\prod_bc_b)^2\operatorname{Tr}(\cdots)^2\), so the \(c_b\) drop out of \(2\log Z_{\rm s}-\log Z_{\rm d}\) for every \(z\); only the normalized residual \(E_b\) matters. If one prefers the unnormalized product \(\tilde h_\mu=\prod_pe^{\mu\tau(U_p)/2}\), then \(\|\tilde h_\mu\|^2=Z_\Lambda(\mu)=\int\prod_pe^{\mu\tau(U_p)}\,dx\), the spatial Wilson partition function; replacing \((c,h)\) by \((c/Z_\Lambda(\mu),\tilde h_\mu)\) leaves \(T_b(z)\) unchanged, so \(Z_\Lambda(\mu)\) never has to be computed. On one square \(Z_\Lambda(\mu)=2I_1(\mu)/\mu\); on two adjacent squares it is the square of this, since the two plaquette holonomies of a planar graph are independent Haar variables. The optimal constants are explicit: for the kernel residual, with \(M,m'\) the supremum and infimum of \(T^w(x,y)/(h(x)h(y))\), \(c=(M+m')/2\) gives \(\sup|T^w/(c\,h\otimes h)-1|=(M-m')/(M+m')=\tanh(\tfrac12\operatorname{osc}\log(T^w/h\otimes h))\); for the operator residual at \(h=\psi_0\), \(c=\lambda_0^w+\lambda_1^w\) gives \(r^w/(1+r^w)\).

*Missing slab.* If \(z_b=0\), then \(\prod T_{b'}(z_{b'})\) is cyclically equivalent to \(c_b|h_b\rangle\langle h_b|A\) with \(A=T_{b+1}\cdots T_{b-1}\). Hence \(Z_{\rm s}=c_b\langle h_b,Ah_b\rangle\) and \(Z_{\rm d}=c_b^2\langle h_b,Ah_b\rangle^2\), so \(Z_{\rm d}=Z_{\rm s}^2\) identically in the other parameters, complex ones included. In kernel form, \(c_bh_b(x)h_b(y)\) separates the two neighboring cuts, and on the double the two cuts produce two copies of the same short integral. At \(z=0\), \(Z_{\rm s}(0)=\prod_bc_b\langle h_b,h_{b+1}\rangle>0\) because the \(h_b\) are positive, so the logarithms are defined near the origin. Exactly as in R71 every monomial of \(2\log Z_{\rm s}-\log Z_{\rm d}\) contains every \(z_b\), and at \(z_b=z\) all coefficients of degree below \(m\) vanish. Gauge invariance of \(h_b\) makes \(\Pi_{h_b}\) commute with \(P\), so the one projection per slab of R71 is unaffected. Nothing here uses \(h_b=1\).

*Repeated widths.* Since \(T^w/\lambda_0^w\to\Pi_{\psi_0}\) in trace norm, for fixed \(h\) one has \(\min_c\|T^w/c-\Pi_h\|\to\min_a\|a\Pi_{\psi_0}-\Pi_h\|=\sin\phi\), \(\cos\phi=\langle h,\psi_0\rangle\) (the two-dimensional eigenvalue problem gives the minimum at \(a=1\)). For continuous positive kernels on a compact group, \(T^w(x,y)/\lambda_0^w\to\psi_0(x)\psi_0(y)\) uniformly (for \(w\ge2\), Cauchy–Schwarz bounds the excited part by \(r^{w-2}\lambda_0^{-2}(T^2(x,x)\,T^2(y,y))^{1/2}\)), and \(\psi_0\) is bounded below by a positive constant, so the optimal kernel residual tends to \(\tanh\operatorname{osc}\log(\psi_0/h)\). Between, \(E(w)\) equals its floor plus \(O(r^w)\). Repeating a step therefore removes only excited components; it cannot remove a mismatch between \(h\) and \(\psi_0\). This is the exact form of the R71 obstacle: with \(h=1\) and \(\lambda>0\) the floor is \(\tanh\operatorname{osc}\log\psi_0>0\) at every width.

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

(ii) *Connected correlations of \(\nu\).* Expanding \(\mathbb E_\nu\prod_{i\in A}f_i\) over the cluster components of \(A\) produces the joint cumulants of the cluster products under \(\nu\). If \(\nu\) satisfies a tree-graph bound \(|u_\nu(F_1,\ldots,F_k)|\le\prod_j\|F_j\|_\infty\sum_{\text{trees}}\prod_{\text{edges}}\varepsilon e^{-d/\xi}\), uniform in boundary conditions, then clusters linked by cumulants form larger polymers and (3)–(4) go through with a smaller disk, provided \(\varepsilon\) is small against the degree \(D\). For \(\nu=h_\mu^2\,\mathrm{Haar}\) on a closed three-dimensional spatial complex (Bianchi identities make the plaquette variables dependent), this is strong mixing of the three-dimensional SU(2) Wilson measure at coupling \(\mu\). It is available from convergent strong-coupling expansions at small \(\mu\) (from memory, unverified), i.e. in the same regime as (i). The one-square data below place the useful \(\mu\) at \(1.2\)–\(1.8\,\beta\) at isotropy, where such a bound would be a uniform mass gap for weakly coupled three-dimensional lattice Yang–Mills, which is open (from memory, unverified).

On one square, and on two squares sharing a link, the plaquette holonomies are independent Haar variables, so \(\nu_{h_\mu}\) is a product over plaquettes and neither route is needed there. The toy boxes below therefore isolate the shape of the reference and are the most favorable case for it.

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

*What failed at isotropy.* The sup norm, i.e. uniformity over all boundary holonomies including those near \(-1\), is what breaks the Wilson family: \(\log\psi_0\) is not affine in \(\cos\theta\), and the deviation grows with \(\beta\) in the tails, where \(\psi_0\) and \(h_\mu\) are both exponentially small. In \(L^2\) the family is good and improves like \(1/\beta\), because near the identity both are Gaussian. R71's analytic tail needs pointwise bounds, or at least \(L^{D+1}(\nu)\) bounds (by Hölder over a proper coloring of the mark graph), and with \(D=256\) these see the tails. Whether an integrated-activity expansion with small chromatic number could use the \(L^2\) smallness is open; see Not done.

### 5. Fixed small box versus growing side

The one-square gap at isotropy stays near \(3.4\) as \(\beta\) grows: it is set by the box (one lattice spacing), not by the dynamics. That is why the exact one-square vacuum, a local object here, reaches \(\delta_{\rm R71}\) at width at most 8. On side \(2t\) the same reference quality requires, by Lemma A, \(E_1(2t)\ge15.7/w\), and by Lemma B an R71-type estimate at width \(\ell\le t/m\) requires \(E_1(2t)\,t\ge m\log 2\). For a product reference over \(N_p\) plaquettes the global overlap with the vacuum is a product of local overlaps when the vacuum factorizes and is in general smaller, so global residuals of product references tend to one with the volume; only a local mark decomposition can stay small on side \(2t\), and that is exactly where routes (i)–(ii) of §3 enter.

### Commands and outputs

From `ledger/evidence/YM-R72/` (the binary goes to a private build folder; Rust 1.97, no crates):

```
rustc -O --edition 2021 -o <build>/one_square one_square.rs
<build>/one_square threshold   > threshold.txt        # about 4 s
<build>/one_square 128 256     > one-square-G128.txt  # about 2 min
<build>/one_square 256 16      > one-square-G256.txt  # grid refinement, floors only
```

`one_square.rs` includes `Rust/lattice-gauge/src/character.rs` (Bessel series) by path. Each block of the outputs prints both methods' \(\lambda_0\) and \(\lambda_1/\lambda_0\) with their difference, the overlaps \(\langle h,\psi_0\rangle\) from both methods, the floors, the width scan (operator and kernel residuals for \(h=1,h_\lambda,h_{\mu_1}\), the best member, the vacuum, and \(r^w/(1+r^w)\)), and the first width with kernel residual \(\le\delta_{\rm R71}\). The program also asserts that the operator residual of the computed vacuum equals \(r^w/(1+r^w)\) (Lemma A) to \(10^{-9}\); no assertion fired.

Decisive lines (from `threshold.txt`):

```
isotropic best-family kernel floor crosses 1.5140e-7 at beta = 0.705723 (floor 1.5140e-7 at mu = 0.706960; G = 128)
isotropic best-family kernel floor crosses 0.010000 at beta = 2.668530 (floor 0.010000 at mu = 3.014905; G = 128)
isotropic best-family kernel floor crosses 0.500000 at beta = 7.345388 (floor 0.500000 at mu = 10.998705; G = 128)
```

## Not done / not checked

- No interval arithmetic. Sup norms are grid maxima (lower bounds); upper bounds for the improvements in item 5 rely on grid refinement only.
- Two adjacent squares: not yet computed in this commit (next step; see Resume here).
- No proof that one-square floors bound anything on the side-\(2t\) torus; §5 gives the mechanism only.
- Route (ii) of §3: the tree-graph bound for the three-dimensional Wilson measure is cited from memory and not checked; the claim that it is open at weak coupling is from memory, unverified.
- Integrated-activity cluster expansions (Hölder over a coloring with small chromatic number), which could use \(L^p(\nu)\) smallness instead of sup norms, were not developed.
- Richer local references (general class functions of each plaquette, plaquette pairs) were not scanned beyond the one-square vacuum benchmark.

## Questions for the strategist

1. Is an analytic tail with integrated activities \(\mathbb E_\nu\prod|f_i|\) and a small-chromatic mark graph acceptable as the target norm? On one square the Wilson family is good in \(L^2\) at weak coupling (\(\approx0.045/\beta\)) and bad in sup norm.
2. Lemma B shows that any R71-type slab estimate certifies \(E_1\ge\log2/\ell\) in every spatial box. Should future slab proposals be required to state the slab width relative to the expected correlation length up front?

## Resume here

Done: exact algebra (§1), Lemmas A and B (§2), the replacement analysis (§3), the one-square scan at equal and weak magnetic coupling (§4). Next: two adjacent squares in the theta-graph spin-network basis (paths of three, one and three links). Measure the overlap of product references \(f(A)f(B)\) — best Wilson pair and product of one-square vacua — with the two-square vacuum at \(\lambda=\beta\). The Gaussian limit predicts a per-bond overlap near \(0.994\), i.e. an operator floor near \(0.11\) that does not vanish as \(\beta\to\infty\). That would make the obstruction for local product references hold in \(L^2\) as well as in sup norm, and would give the volume dependence asked for.
