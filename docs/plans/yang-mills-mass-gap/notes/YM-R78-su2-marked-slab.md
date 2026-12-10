# YM-R78. Marked width-one SU(2) slabs on the one-cell spatial two-torus

Request R-29 of the PI. Base `56b3823`, which contains YM-R71 at `6351f45` and YM-R73. Program: `Rust/exact-transfer/examples/ym_r78_su2_slab.rs`. Outputs: `ledger/evidence/YM-R78/`. Author: claude-r78 (Claude Opus 5.5). This is a blind first pass. The parallel compact calculation YM-R78a was not read; only its one-line summary on the shared tracker thread was visible when this packet was registered.

## Result

1. **Geometry and reduction.** The spatial lattice has one vertex, two loop links \(x_1,x_2\) and one plaquette with holonomy \([x_1,x_2]=x_1x_2x_1^{-1}x_2^{-1}\). Time is periodic with one temporal link per step. The weight is \(e^{\beta\tau}\) on temporal and \(e^{\lambda\tau}\) on spatial plaquettes, \(\tau=\operatorname{tr}/2\), \(\beta=\lambda=1\). The short circle has two slabs of width one; the double repeats the identical list. With the YM-R71 marks and one parameter \(z\) per slab, shared by both copies, the slab kernel on gauge-invariant functions is \(T(z)=M_z(K_z\otimes K_z)P\) (equation (2) below). \(T(0)\) is the rank-one projection onto constants and \(T(1)\) is the unmodified Wilson transfer. A width-one magnetic mark reads only the left cut. Hence setting only the **electric** parameter of one slab to zero already makes its kernel rank one, and \(F=2\log Z_{\rm short}-\log Z_{\rm double}\) vanishes whenever any slab's electric parameter vanishes.
2. **Constant.** The Haar commutator average is \(\mu=\iint e^{\lambda\tau([x_1,x_2])}\,dx_1dx_2=(e^\lambda-I_0(\lambda))/\lambda\), by character orthogonality. At \(\lambda=1\), \(\mu=e-I_0(1)=1.452215950707037\), and \([z]Z_{\rm short}=2(\mu-1)\).
3. **First winding coefficient.** With \(\rho_p=I_{p+1}(\beta)/I_1(\beta)\),
\[ c_2=[z^2]F=4\sum_{p\ge1}\rho_p^2=\frac{2I_0(2\beta)-2I_0(\beta)^2-4I_1(\beta)^2}{I_1(\beta)^2}=0.2370212868244822(1). \]
It does not depend on \(\lambda\). The spatial plaquette does not enter the first winding coefficient of width-one slabs.
4. **First magnetic coefficient.** \(c_3=[z^3]F=\frac{16}{\lambda}\sum_{p\ge1}\rho_p^2\sum_{n\ge2}(\min(p+1,n)-1)\,I_n(\lambda)=0.1532243330260979\) at \(\beta=\lambda=1\).
5. **Endpoint enclosure at \(z=1\).** \(Z_{\rm short}(1)=Z_2/a_0^4\in[2.5254618936,\,2.5254618938]\) and \(Z_{\rm double}(1)=Z_4/a_0^8\in[4.5892681423,\,4.5892681449]\). The marked short/double ratio is \(R(1)=Z_{\rm short}^2/Z_{\rm double}\in[1.3897548748,\,1.3897548758]\), so \(\kappa=\log R(1)\in[0.32912738255,\,0.32912738319]\). Every character, Taylor and Bessel truncation is bounded explicitly.
6. **Zeros and the tail inequality.** \(Z_{\rm short}\) (degree 6) has no zero in \(|z|<1.749995\) and two in \(|z|<1.749999\). \(Z_{\rm double}\) (degree 12) has no zero in \(|z|<1.521424\) and one, real and near \(-1.52295\), in \(|z|<1.524471\). The Taylor series of \(F\) about 0 therefore has radius in \([1.52142,1.52448]\). It converges at \(z=1\), but both polynomials have zeros in \(|z|<2\). A zero-free radius gives \(|[z^k]F|\le(12\cdot1.749995^{-k}+12\cdot1.521424^{-k})/k\) (Lemma Z below). Through degree 20 the partial sum with this tail encloses \(\kappa\) in \([0.32706,0.33120]\), consistent with item 5.
7. **Limits.** This is one cell at \(\beta=\lambda=1\). The value \(\kappa=0.329\) is far above \(1/45\). It comes mainly from the two degenerate center (electric-flux) sectors, with \(\nu_2/\nu_1=0.2927\) (floating). Nothing here is uniform in volume or period. No finite-group zero is identified with an SU(2) zero.

## Labels

- Item 1 (the reduction and both cuts), the closed forms in items 2–4 and Lemma Z in item 6: **conjectured**. These are paper derivations by one author, not kernel-checked.
- The numbers in items 2–6: **reproduced**. They are rigorous enclosures from exact rational and outward-rounded interval arithmetic, under the platform-logarithm assumption stated under "Not done". Each of \(\mu\), \(\langle\chi_d^2,V\rangle\), \(c_2\), \(c_3\) and \(\kappa\) is obtained by two independent routes. The endpoint traces also pass a statistical Monte Carlo check over the original link variables.
- Item 7: \(\kappa\) is **reproduced**. The spectrum and the sector attribution are **reproduced** in floating point only, not enclosed.

## Evidence

### Geometry, coupling and normalization

The spatial lattice is the \(1\times1\) periodic square: one vertex \(v\), links \(e_1,e_2\) from \(v\) to itself, and one plaquette \(U_p=x_1x_2x_1^{-1}x_2^{-1}\). At time \(s\) the spatial links are \(x_s=(x_{s,1},x_{s,2})\) and the temporal link is \(g_s\). The temporal plaquette in the \((0,e)\) plane is \(x_{s,e}g_sx_{s+1,e}^{-1}g_s^{-1}\), and \(\tau(x\,g\,y^{-1}g^{-1})=\tau(x^{-1}g\,y\,g^{-1})\). The Wilson integral on a period \(t\) is
\[
 Z_t=\int\prod_s dx_s\,dg_s\ \prod_s e^{\lambda\tau(U_p(x_s))}\prod_{s,e}e^{\beta\tau(x_{s,e}^{-1}g_sx_{s+1,e}g_s^{-1})},\qquad \tau(U)=\tfrac12\operatorname{tr}U,
\]
with normalized Haar measures and \(\beta=\lambda=1\). This is the standard Wilson normalization \(\beta_{\rm std}=4/g_0^2\) multiplying \(\frac12\operatorname{tr}U\), with the same value on temporal and spatial plaquettes. The constant \(a_0=\int e^{\beta\tau}=2I_1(\beta)/\beta\) normalizes the temporal density \(k=e^{\beta\tau}/a_0\). The character expansion of the weight is \(e^{\beta\tau}=\sum_{d\ge1}c_d\chi_d\) with \(c_d=I_{d-1}(\beta)-I_{d+1}(\beta)=(2d/\beta)I_d(\beta)\) (the recurrence is cited from memory; the value of \(a_0\) is tested below). Hence \(k=\sum_d d\rho_{d-1}\chi_d\) with \(\rho_{d-1}=I_d/I_1\), as in YM-R71. The plaquette constant is never shifted, in agreement with YM-R71.

### Marks and the slab kernel

This follows YM-R71, "A product integral with a gauge projection at each cut", items 1–3, with width \(w_b=1\). Slab \(b\) has left cut \(x_b\), right cut \(x_{b+1}\) and one vertex gauge \(g_b\). There are no bridge variables, because a width-one path has no interior slice. The marks are
\[
 f_{b,e}=k(x_{b,e}^{-1}g_bx_{b+1,e}g_b^{-1})-1\ (e=1,2),\qquad f_{b,p}=e^{\lambda\tau(U_p(x_b))}-1 .
\]
The left slice is included and the right cut is excluded, so the magnetic mark reads only \(x_b\). Then \(Z_t/a_0^{2t}=\mathbb E\prod_i(1+f_i)\). Each mark of slab \(b\) receives the parameter \(z_b\), shared by both copies on the double. \(Z_{\rm short}\) has 6 marks and \(Z_{\rm double}\) has 12, so they are polynomials of degree at most 6 and 12.

Since \(1+zf_{b,e}=(1-z)+z\,k(\cdot)\), integrating \(g_b\) gives the slab kernel
\[
 T(x,y;z)=\bigl(1+zf_p(x)\bigr)\int dg\,\prod_{e}k_z(x_e^{-1}g\,y_e\,g^{-1}),\qquad k_z=(1-z)+zk. \tag{1}
\]
As an operator on \(L^2(\mathrm{SU}(2)^2)\),
\[
 T(z)=M_z\,(K_z\otimes K_z)\,P,\qquad M_z=1+z(V-1),\quad V=e^{\lambda\tau([x_1,x_2])}. \tag{2}
\]
Here \(K_z\) is convolution by the central function \(k_z=\chi_1+z\sum_{d\ge2}d\rho_{d-1}\chi_d\), and \(P\) averages over simultaneous conjugation. On the degree-\(p\) harmonics of \(\mathrm{SU}(2)=S^3\) (the matrix coefficients of spin \(p/2\)), \(K_z\) acts by \(\kappa_0=1\) and \(\kappa_p=z\rho_p\) for \(p\ge1\). \(M_z\) and \(K_z\otimes K_z\) commute with \(P\), and \(K_z\otimes K_z\) is trace class. Therefore
\[
 Z_{\rm short}(z)=\operatorname{Tr}T(z)^2,\qquad Z_{\rm double}(z)=\operatorname{Tr}T(z)^4 ,
\]
and both traces may be taken on the gauge-invariant subspace \(H^G=PL^2\).

### The two cuts

At \(z=0\), \(T=\Pi\) is the constant kernel, the rank-one projection onto constants. Thus \(Z_{\rm short}(0)=Z_{\rm double}(0)=1\). If either slab has \(z_b=0\), then \(Z_{\rm double}=Z_{\rm short}^2\) (YM-R71, "Exact cancellation below one mark per time slab").

The electric rank-one cut is finer. Give slab \(b\) an electric parameter \(\zeta_b\) and a magnetic parameter \(\eta_b\). Then \(T_b=M_{\eta_b}(K_{\zeta_b}\otimes K_{\zeta_b})P\). At \(\zeta_b=0\), \(T_b=|1+\eta_bf_p\rangle\langle1|\), which has rank one for every \(\eta_b\). The product around the circle then has rank one, and \(\operatorname{Tr}(A^2)=(\operatorname{Tr}A)^2\). So \(F\) is divisible by every \(\zeta_b\), while setting only \(\eta_b=0\) does not cut. Checks in `transfer.txt`, with the slab-0 cut at three parameter choices: \(Z_{\rm double}-Z_{\rm short}^2\) lies in \([-5.8,5.8]\cdot10^{-11}\) (interval width). At \(\eta_0=0,\zeta_0=1\) the difference is \(-0.67747\neq0\).

At \(z=1\), \(T(1)=V(K\otimes K)P\) is the Wilson transfer of the integral above. Thus \(Z_{\rm short}(1)=Z_2/a_0^4\) and \(Z_{\rm double}(1)=Z_4/a_0^8\).

### A gauge-invariant eigenbasis

Write \(x_1=(\cos\theta_1,\sin\theta_1\,u)\) and \(x_2=(\cos\theta_2,\sin\theta_2\,v)\) as unit quaternions, with \(\cos\varphi=u\cdot v\). Under Haar measure, \(\theta_1,\theta_2,\varphi\) are independent with densities \(\frac2\pi\sin^2\theta\) and \(\frac12\sin\varphi\). Put
\[
 \Psi_{p,q,l}=G_{p,l}(\cos\theta_1)\sin^l\theta_1\;G_{q,l}(\cos\theta_2)\sin^l\theta_2\;P_l(\cos\varphi),\qquad G_{p,l}=C^{(l+1)}_{p-l},\quad 0\le l\le\min(p,q).
\]
Here \(C^{(\alpha)}_n\) is the Gegenbauer polynomial and \(P_l\) the Legendre polynomial. The factor \(\sin^l\theta\,C^{(l+1)}_{p-l}(\cos\theta)\,Y_{lm}(u)\) is a degree-\(p\) hyperspherical harmonic on \(S^3\) (standard, from memory, unverified). Contracting \(m\) gives \(P_l(u\cdot v)\), so \(\Psi_{p,q,l}\in(H_p\otimes H_q)^G\).

These functions form an orthogonal basis of \(H^G\), by the following argument. The program verifies in exact arithmetic that they are pairwise orthogonal (Gegenbauer in \(\theta\), Legendre in \(\varphi\)) and that \(\Psi_{p,0,0}=\chi_{p+1}(x_1)\) has norm one. Moreover \(\dim(H_p\otimes H_q)^G=\min(p,q)+1\), since \(H_p\cong\bigoplus_{l=0}^{p}V_l\) under conjugation. So for each \((p,q)\) there are exactly enough of them. Consequently \((K_z\otimes K_z)P\,\Psi_{p,q,l}=\kappa_p\kappa_q\Psi_{p,q,l}\).

For unit quaternions, \(\tau([x_1,x_2])=1-2\,|\operatorname{Im}x_1\times\operatorname{Im}x_2|^2\), hence
\[
 V=e^{\lambda}e^{-2\lambda w},\qquad w=\sin^2\theta_1\sin^2\theta_2\sin^2\varphi\in[0,1].
\]
Expand \(e^{-2\lambda w}\) to order \(K\). Each term factorizes:
\[
 \langle\Psi_i,w^k\Psi_j\rangle=R(p_i,l_i;p_j,l_j;k)\,R(q_i,l_i;q_j,l_j;k)\,A(l_i,l_j;k),
\]
\[
 R=\mathbb E[G_{p,l}G_{p',l'}(\cos\theta)\sin^{l+l'+2k}\theta],\qquad A=\mathbb E[P_lP_{l'}(u)(1-u^2)^k],\ u\sim U[-1,1].
\]
Both factors are exact rationals, from \(\mathbb E[\cos^{2a}\theta\sin^{2r}\theta]=\frac{(2a-1)!!(2r+1)!!}{2^{a+r}(a+r+1)!}\) and \(\mathbb E[u^{2a}(1-u^2)^k]=\frac{k!\,2^k}{\prod_{i=0}^{k}(2a+1+2i)}\). The parities of \(p\), \(q\) and \(l\) are conserved; the first two are the center (electric-flux) sectors.

### Closed forms for the constant and the first two coefficients

Character orthogonality gives \(\int\chi_n(x\,y\,x^{-1}y^{-1})\,dy=\chi_n(x)^2/n\) (from \(\int\chi_n(AyBy^{-1})dy=\chi_n(A)\chi_n(B)/n\)), and \(\int\chi_d^2\chi_n^2=\min(d,n)\) by Clebsch–Gordan. Hence
\[
 \langle\chi_d(x_1)^2,V\rangle=\frac2\lambda\sum_{n\ge1}\min(d,n)I_n(\lambda),\qquad
 \mu=\langle1,V\rangle=\frac2\lambda\sum_{n\ge1}I_n(\lambda)=\frac{e^\lambda-I_0(\lambda)}{\lambda}.
\]
The last equality uses \(e^\lambda=I_0(\lambda)+2\sum_{n\ge1}I_n(\lambda)\).

Write \((K_z\otimes K_z)P=\Pi+zC+z^2E\) on \(H^G\), where
\[
 C=\sum_{p\ge1}\rho_p\bigl(|\chi_{p+1}^{(1)}\rangle\langle\chi_{p+1}^{(1)}|+|\chi_{p+1}^{(2)}\rangle\langle\chi_{p+1}^{(2)}|\bigr),\qquad \chi^{(i)}_d(x)=\chi_d(x_i).
\]
\(C\) collects the states with exactly one positive degree; these have \(l=0\). \(E\) collects the states with both degrees positive. Let \(f\) denote multiplication by \(V-1\). Then \(T(z)=\Pi+zD_1+z^2D_2+z^3D_3\) with \(D_1=C+f\Pi\), \(D_2=E+fC\) and \(D_3=fE\). Put \(Q=1-\Pi\). Then
\[
 \langle1|D_1Q=0,\qquad QD_1Q=C,\qquad QD_2Q=E+QfC,\qquad \langle1,D_1 1\rangle=\mu-1 .
\]

Use separate parameters \(z_0,z_1\) for the two slabs, and let \(s=\langle1,T(z_0)1\rangle\). Expanding to first order in \(z_1\) gives \(\operatorname{Tr}(T_0T_1)=s+z_1\operatorname{Tr}(T_0D_1)\) and \(\operatorname{Tr}(T_0T_1T_0T_1)=s^2+2z_1\langle1|T_0D_1T_0|1\rangle\), up to \(O(z_1^2)\). Hence
\[
 \partial_{z_1}F\big|_{z_1=0}=\frac2s\operatorname{Tr}\bigl[S_0D_1\bigr],\qquad S_0=QT_0Q-\frac1sQT_0|1\rangle\langle1|T_0Q .
\]
Insert \(S_0=z_0C+z_0^2(E+QfC)+O(z_0^3)\) and \(2/s=2-2z_0(\mu-1)+O(z_0^2)\), and use \(\operatorname{Tr}(EC)=0\) and \(C^2|1\rangle=0\). This gives \([z_0z_1]F=2\operatorname{Tr}C^2\) and \([z_0^2z_1]F=2[\operatorname{Tr}(fC^2)-(\mu-1)\operatorname{Tr}C^2]\). \(F\) is symmetric in \(z_0,z_1\) and vanishes on \(z_0z_1=0\). Specializing \(z_0=z_1=z\) and using \(x_1\leftrightarrow x_2\) symmetry,
\[
 c_2=4\sum_{p\ge1}\rho_p^2,\qquad c_3=8\sum_{p\ge1}\rho_p^2\bigl(\langle\chi_{p+1}^2,V\rangle-\mu\bigr)=\frac{16}{\lambda}\sum_{p\ge1}\rho_p^2\sum_{n\ge2}(\min(p+1,n)-1)I_n(\lambda).
\]
Neumann's addition theorem gives \(\sum_{k\in\mathbb Z}I_k(x)^2=I_0(2x)\) (from memory, unverified as a citation; the two evaluations of \(c_2\) agree to sixteen digits), and hence the closed form for \(c_2\) in item 3. At \(\lambda=0\) every odd coefficient vanishes, since \(Z(z)\) is then even; accordingly \(c_3\to0\) as \(\lambda\to0\).

The enclosures are computed with rational Bessel series, using the tail bound \(t_K/(1-r)\) for \(I_n\) and keeping 28 terms in \(p\). The tails in \(p\) use \(I_n(x)\le(x/2)^ne^{x^2/4}/n!\). Output `closed.txt`:

| quantity | enclosure |
|---|---|
| \(a_0=2I_1(1)\) | \(1.130318207984970\) |
| \(\mu=e-I_0(1)\) | \(1.452215950707037\) |
| \(\rho_1,\rho_2,\rho_3\) | \(0.2401937238700897,\ 0.03922510451964104,\ 0.004843096752243527\) |
| \(c_2\), direct sum | \([0.2370212868244822,\,0.2370212868244823]\) |
| \(c_2\), Neumann form | same interval |
| \(c_3\) | \([0.1532243330260979,\,0.1532243330260979]\) |

### Endpoint enclosure and the truncation tails

Truncate to harmonic degrees \(p,q\le N\) and the Taylor order \(K\). Then compute with outward-rounded intervals, in the normalized basis, \(Z^{N,K}=\operatorname{Tr}(D^{1/2}VD^{1/2})^n\) for \(n=2,4\), where \(D=\operatorname{diag}(\rho_p\rho_q)\). The errors are bounded as follows.

- *Harmonic degree.* \(\|D-D_N\|_1\le2\bigl(\sum_{p>N}\rho_p\bigr)\bigl(\sum_q(q+1)\rho_q\bigr)\). Use \(\rho_p\le e^{1/4}/(2^{p+1}(p+1)!\,I_1(1))\) and \(\sum_q(q+1)\rho_q\le e^{3/4}/(2I_1(1))\). This is at most \(4.511\cdot10^{-12}\) at \(N=10\).
- *Taylor order.* \(\|V-V_K\|_\infty\le e^\lambda(2\lambda)^K/K!\le1.100\cdot10^{-23}\) at \(K=30\) (alternating series, \(0\le w\le1\)).
- *Perturbation.* By telescoping and \(|\operatorname{Tr}(XYZ)|\le\|X\|\|Z\|\|Y\|_1\),
  \[|\operatorname{Tr}(VD)^n-\operatorname{Tr}(V_KD_N)^n|\le n\|V\|^n\|D-D_N\|_1+n(\|V\|+\varepsilon)^{n-1}\varepsilon\|D_N\|_1,\]
  with \(\|V\|\le e\), \(\|D\|\le1\) and \(\varepsilon=\|V-V_K\|_\infty\).

Output `transfer.txt` at \(N=10\), \(K=30\) (dimension 506):

| quantity | truncated value | bound | enclosure |
|---|---|---|---|
| \(Z_{\rm short}(1)\) | \([2.525461893698886,\,2.525461893699987]\) | \(6.667\cdot10^{-11}\) | \([2.525461893632218,\,2.525461893766654]\) |
| \(Z_{\rm double}(1)\) | \([4.589268143383570,\,4.589268143840846]\) | \(9.852\cdot10^{-10}\) | \([4.589268142398362,\,4.589268144826054]\) |
| \(R(1)\) | | | \([1.389754874833135,\,1.389754875716266]\) |
| \(\kappa\) | | | \([0.3291273825503697,\,0.3291273831858286]\) |

### Independent normalization tests

- *Moments against characters.* The Taylor-moment matrix gives \(\langle1,V1\rangle\in[1.452215950707018,1.452215950707058]\). Character orthogonality gives \(e-I_0(1)=1.452215950707037\). Likewise \(\langle\chi_d(x_1)^2,V\rangle\) agrees for \(d=2,\dots,5\), for example \(1.774113693429104\) at \(d=2\). The two routes share no code beyond the rational Bessel enclosures.
- *Coefficients.* Expanding \(\operatorname{Tr}T(z)^2\) and \(\operatorname{Tr}T(z)^4\) as interval polynomials and taking the formal logarithm gives \([z^2]F\in[0.2370212868239,0.2370212868251]\) and \([z^3]F\in[0.1532243330253,0.1532243330269]\), and \([z^1]F\) contains 0. This route uses the full transfer matrix and the moments of \(e^{-2w}\). The closed forms use only characters and Clebsch–Gordan multiplicities.
- *Monte Carlo over the original link variables.* This check is statistical. It samples \(2\cdot10^8\) independent Haar configurations of all \(x_{s,e}\) and \(g_s\), uses quaternion products only and no transfer machinery (`mc.txt`):

| quantity | Monte Carlo | exact or enclosed | deviation |
|---|---|---|---|
| \(\int e^{\tau}\) | \(1.1303645\pm0.0000396\) | \(1.1303182\) | \(1.2\sigma\) |
| \(\iint e^{\tau([x_1,x_2])}\) | \(1.4522659\pm0.0000472\) | \(1.4522160\) | \(1.1\sigma\) |
| \(Z_2/a_0^4\) | \(2.5254967\pm0.0003663\) | \(2.5254619\) | \(0.1\sigma\) |
| \(Z_2/a_0^4\), \(\lambda=0\) | \(1.1255420\pm0.0001080\) | \(\sum(\min(p,q)+1)(\rho_p\rho_q)^2=1.1255355\) | \(0.1\sigma\) |
| \(Z_4/a_0^8\) | \(4.5876854\pm0.0013150\) | \(4.5892681\) | \(1.2\sigma\) |
| \(Z_4/a_0^8\), \(\lambda=0\) | \(1.0067065\pm0.0001609\) | \(1.0066839\) | \(0.1\sigma\) |
| \(\kappa\) | \(0.329500\pm0.000408\) | \(0.3291274\) | \(0.9\sigma\) |

- *Floating spectrum* (exploratory, `spectrum.txt`, \(N=6\)). The eigenvalues of \(D^{1/2}VD^{1/2}\) are \(\nu_1=1.4582937\) and \(\nu_2=\nu_3=0.4269017\); the latter pair lies in the sectors \((p,q)\) odd/even and even/odd. The next are \(\nu_4=0.11734\) and \(\nu_5=0.09744\). From the spectrum, \(\kappa=0.329127382849\).

### Zeros of the SU(2) polynomials and the tail inequality

The coefficient enclosures of \(Z_{\rm short}\) and \(Z_{\rm double}\) include a Cauchy bound for the truncation error. That bound is the perturbation bound on \(|z|=R\), with \(\|M_z\|\le1+R(e-1)\), \(\|D(z)\|\le1\) for \(R\le4<1/\rho_1\), and \(\|D(z)-D_N(z)\|_1\le\max(R,R^2)\,\tau_N\); the best \(R\) among 12 values in \([1/8,4]\) is used. Zeros are located by a floating Weierstrass iteration and certified in two ways. The first is the Schur–Cohn recursion in interval arithmetic. The second is Rouché's theorem against \(q=a\prod(z-\tilde\zeta_i)\), with \(q\) expanded in complex interval arithmetic: if \(\sum_k|p_k-q_k|r^k<|a|\prod_i|r-|\tilde\zeta_i||\), then \(p\) and \(q\) have the same number of zeros in \(|z|<r\). Output `transfer.txt`:

| polynomial | zeros in \(|z|<1\), \(<1.5\), \(<2\), \(<3\) | nearest zeros (floating) | certified annulus |
|---|---|---|---|
| \(Z_{\rm short}\), degree 6 | 0, 0, 2, 4 | \(-1.739759\pm0.189018i\) | none in \(|z|<1.749995267\); 2 in \(|z|<1.749998767\) |
| \(Z_{\rm double}\), degree 12 | 0, 0, not certified, not certified | \(-1.5229473\) (real), \(-1.8017166\) | none in \(|z|<1.521424359\); 1 in \(|z|<1.524470254\) |

The nearest zero of \(Z_{\rm double}\) is not a zero of \(Z_{\rm short}\). So \(F\) has a logarithmic singularity there, and its radius of convergence about 0 lies in \([1.521424,1.524471]\).

**Lemma Z.** Let \(Z\) be a polynomial of degree at most \(d\) with \(Z(0)=1\) and no zero in \(|z|<\rho\). Then \(\log Z=\sum_i\log(1-z/\zeta_i)\) on \(|z|<\rho\), and \(|[z^k]\log Z|\le d\rho^{-k}/k\).

Apply the lemma with \(d=6,12\) and \(\rho_s=1.749995\), \(\rho_d=1.521424\):
\[
 |c_k|\le\frac{12\,\rho_s^{-k}+12\,\rho_d^{-k}}{k},\qquad
 \Bigl|\kappa-\sum_{k\le K}c_k\Bigr|\le\sum_{k>K}\frac{12(\rho_s^{-k}+\rho_d^{-k})}{k}.
\]
The partial sums use coefficient enclosures from the interval polynomials. Through \(K=12,16,20\) they give the enclosures \([0.3163,0.3424]\), \([0.32732,0.33100]\) and \([0.32706,0.33120]\) for \(\kappa\), each containing the direct enclosure. Beyond degree about 20 the interval recursion for the logarithmic series overestimates, and it is not used.

Lemma Z has the same form as estimate (4) of YM-R71 with \(|B|=d\) and \(\rho=2\), plus a factor \(1/k\). YM-R71 obtains its zero-free disk from small marks; here the marks are of order one (\(\sup|f_p|=e-1=1.718\), \(\sup|f_e|=e/a_0-1=1.405\)). The zero-free radius is \(1.52\), below the radius 2 used there.

### Commands

From `Rust/exact-transfer`, with the build directory in a private folder:

```
cargo build --release --offline --example ym_r78_su2_slab --target-dir <build>
B=<build>/release/examples/ym_r78_su2_slab
$B closed            > closed.txt      # under 1 s
$B transfer 10 30    > transfer.txt    # about 35 s, one core
$B spectrum 6 30     > spectrum.txt    # a few seconds
$B mc 200000000 78   > mc.txt          # about 3 min, two threads
```

The program asserts the exact orthogonality, the unit norms, the agreement of moments and characters, the symmetry of the matrix, the agreement of the polynomial sum at \(z=1\) with the endpoint traces, and every cut identity listed above.

## Not done / not checked

- No kernel check. The reduction (2), the cut statements, the closed forms and Lemma Z are paper derivations.
- The identification of \(\sin^l\theta\,C^{(l+1)}_{p-l}(\cos\theta)Y_{lm}\) with the degree-\(p\) harmonics is cited from memory. It is tested indirectly: by the exact unit norm of the characters, by the agreement of moments with characters, and by the Monte Carlo endpoint at \(\lambda=1\) and \(\lambda=0\).
- Logarithms use the platform `ln`, widened by eight ulps. The enclosure of \(\kappa\) assumes that this widening suffices (the C library documents a smaller error, from memory, unverified). The enclosure of \(R(1)\) does not use logarithms.
- Only one cell at \(\beta=\lambda=1\) and width one were treated. The general formula \(c_m=4\sum_{p\ge1}\rho_p^m\) for \(m\) width-one slabs follows from the degree-\(m\) identity \(2\operatorname{Tr}\prod_b(QD_bQ)\) of the second YM-R71 review together with \(QD_bQ=C\). Added after the checkpoint: it is checked at \(m=3\) in `ledger/evidence/YM-R78a-claude-review/site-m3.txt`, where \([z^3]H_3\in[0.0556718649,0.0556718816]\) against \(0.05567187325\). The next coefficient \(12\sum_p\rho_p^3(\langle\chi_{p+1}^2,V\rangle-\mu)=0.05379853074\) is also checked there, and \(H_3(1)\in[0.0986366203,0.0986366231]\). Larger \(m\) were not checked.
- Width two (one interior bridge slice) was not computed. At width two the magnetic mark of the interior slice would enter the degree-\(m\) coefficient.
- Nothing is uniform in spatial volume or period. The zero-free radius 1.52 concerns this one control and supports no growing-volume statement.
- The comparison with YM-R78a is in `notes/YM-R78a-claude-review.md`, written after this checkpoint. Where the geometries coincide (one site, two self-loops), the coefficients agree.

## Questions for the strategist

1. For width-one slabs the first winding coefficient carries no magnetic information. Should the next compact control take width two, where the bridge slice brings \(\lambda\) into the degree-\(m\) coefficient?
2. On this one-cell control the series of \(F\) converges at \(z=1\) (radius 1.52), but the radius-two disk of YM-R71 fails. Should a cheap scan in \(\beta=\lambda\) on the same cell test whether the radius stays above one as the coupling grows? The truncation \(N\) must grow roughly like \(\sqrt\beta\) times a logarithm.
