# YM-R76. Electric center sectors of the width-two Z2 slab transfer on the 3×3 torus

Request R-23 of the PI. Base: `notes/YM-R71-temporal-slabs.md` (marks, slabs, short and doubled circle) and `notes/YM-R73-slab-zeros.md` (the parameter \(z\), the \(\mathbb Z_2\) normalization). Program: `Rust/exact-transfer/examples/ym_r76_sector_square.rs` (written for this packet; it shares only the rational-to-double helpers of `src/exact.rs`). Outputs: `ledger/evidence/YM-R76/`. Author: claude-r76 (Claude Opus 5.5).

## Result

1. **The transfer.** In the electric cycle basis the width-two slab kernel of the YM-R71 marks is exactly the PI's candidate: \(H_{c'}(S)=[u(1+zu^2)/(1+u^2)]^{|\partial S|}(zu^2)^{|c'\setminus\partial S|}\) on the column cycle \(c'\), times the face matrix \(M=\begin{pmatrix}1&zv^2\\ zv&zv\end{pmatrix}\) indexed by filling and face subset, summed over the two complementary fillings of \(c\oplus c'\) (equation (1)). It is block diagonal in the four electric center sectors. It agrees with an independent primal bridge enumeration as exact polynomials on the 2×2 torus (all sectors, \(\operatorname{Tr}T^j\), \(j\le8\)), as polynomials modulo one prime on the 2×3 torus, and with YM-R73's 2×2 numbers.
2. **Exact 3×3 polynomials** (\(u=1/2,v=2/3\), width two): all four sector traces and their sum, \(\operatorname{Tr}T^j\) for \(j=1,2,4,8\), with integer coefficients up to 1,004 bits. Short and doubled traces have no common factor in any sector or in the sum, so no zero cancels.
3. **Nearest noncanceled zero to \([0,1]\), certified over all zeros.** At \(m=2\) the physical short trace has its nearest zeros at \(1.0299735\pm0.3077085i\), distance \(0.3091649\) from \([0,1]\) (one zero within \(2^{-240}\) of the stated center; every other zero is farther). Doubled trace: \(1.0190673\pm0.3356225i\), distance \(0.3361636\). Neutral sector: 0.3503269 (short), 0.3284185 (double). Sectors \((1,0)=(0,1)\): 0.4438268, 0.4668259. Sector \((1,1)\): zeros at \(|z|=0.0861179\) and \(0.0655756\) in \(\operatorname{Re}z<0\), next to its zero of order \(3m\), \(6m\) at the origin. At \(m=4\) the physical doubled trace gives 0.3239430 and the neutral one 0.3228537. The physical short zero is a zero of the sum alone; no sector trace vanishes there.
4. **Trend with the spatial torus.** Nearest distance of the physical \(m=2\) short trace to \([0,1]\): 0.576767 (2×2), 0.416357 (2×3), 0.309165 (3×3), 0.258761 (3×4, exact short trace only; its doubled trace is certified nonzero there by a bounded floating evaluation). Neutral sector: 0.605785, 0.455117, 0.350327, 0.294282. Physical \(m=4\) doubled trace: 0.557074, 0.407671, 0.323943 (2×2 to 3×3). The real part of the nearest zero moves from 0.75 to 0.89, 1.03 and 1.07, past the physical point. At the same time the smallest modulus of a physical zero rises above one (0.948, 0.979, 1.075, 1.098 at \(m=2\) short): on 3×3 and 3×4 the physical traces have no zero in the unit disk, and the obstruction concerns a neighborhood of \(z=1\), not the origin disk.
5. **Real-axis cost.** On 3×3, \(\kappa(1)=0.1851463\) at \(m=2\) and \(0.008006616\) at \(m=4\) (3×4: 0.1508043 at \(m=2\)); the sector costs are at most \(4.7\cdot10^{-3}\) and \(5.1\cdot10^{-6}\). All traces have nonnegative coefficients, so none vanishes on \([0,\infty)\).
6. **Not established.** Four spatial sizes certify no limit. The data are consistent with zeros pinching \([0,1]\) near \(z=1\) as the torus grows, which would exclude every volume-uniform domain about \([0,1]\), but they do not show it.

## Labels

- Items 1 (derivation of (1)), 4 (interpretation) and 6: **conjectured**. Equation (1) has a paper proof below, not kernel-checked; its exact agreement with the primal enumeration on 2×2 (over \(\mathbb Q\)) and on 2×3 (modulo one prime) is **reproduced**.
- The 3×4 noncancellation against \(\operatorname{Tr}T^4\) rests on a forward error bound for double-precision arithmetic (paper argument in the Evidence): **conjectured** as a certificate, with the computed margin a factor 136.
- Items 2, 3, 5 and the numbers in item 4: **reproduced** (exact integer polynomials by modular evaluation with an a priori height bound and a check prime; enclosures, Rouché disks and gcd tests in exact integer arithmetic; evidence in `ledger/evidence/YM-R76/`). The floating Aberth roots only propose centers; every stated distance is certified to the digits shown. The words "the real part moves past the physical point" describe four data points.

## Evidence

### Model

The model is the \(\mathbb Z_2\) control of YM-R71 and YM-R73 on the periodic spatial \(L_1\times L_2\) torus with edge set \(E\), face set \(F\) and vertex set \(V\). Link variables are \(x_e=\pm1\) with normalized Haar measure. One temporal step changes a link by \(s=\pm1\) with probability \(q(s)=(1+us)/2\); each time slice carries the weight \(\prod_p(1+v\varphi_p)\), where \(\varphi_p\) is the flux of face \(p\). A slab of width two has left cut \(x\), middle slice \(y\) and right cut \(x'\) (the right cut already transformed by the slab's vertex gauges); its left slice is included and its right cut excluded. Its marks are

- electric, one per edge: \(f_e=p_2(x_ex'_e)-1=u^2x_ex'_e\), where \(p_2(s)=1+u^2s\) is the two-step density relative to Haar;
- magnetic, one per face: \(f_p=(1+v\varphi_p(x))(1+v\varphi_p(y))-1\), read along the conditional bridge.

Every mark carries the same parameter \(z\). The slab kernel is \(T_z(x,x')=\mathbb E[\prod_e(1+zf_e)\prod_p(1+zf_p)\mid x,x']\), and with \(m\) slabs of width two the short and doubled partition polynomials are \(Z_{\rm s}=\operatorname{Tr}(T_zP)^m\) and \(Z_{\rm d}=\operatorname{Tr}(T_zP)^{2m}\), where \(P\) is the vertex gauge projection at each cut. The physical point is \(z=1\). Throughout \(u=1/2\), \(v=2/3\), \(w=2\).

### The slab transfer in the electric cycle basis

The characters \(\chi_c(x)=\prod_{e\in c}x_e\), \(c\subset E\), are orthonormal for Haar measure, and \(P\) keeps exactly the characters whose support \(c\) is a cycle (even degree at every vertex). The matrix of an integral operator with kernel \(K\) is \(K_{c,c'}=\mathbb E_{x,x'}\chi_c(x)K(x,x')\chi_{c'}(x')\); rows belong to the left cut and columns to the right cut.

*Bridge moments.* Given its endpoints, the middle value of an edge has law \(q(xy)q(yx')/(p_2(xx')/2)\), independently over edges. Hence
\[
\mathbb E[y_e\mid x,x']=\frac{u(x_e+x'_e)}{1+u^2x_ex'_e}=\alpha\,(x_e+x'_e),\qquad \alpha=\frac{u}{1+u^2},
\]
as one checks separately for \(x_e=x'_e\) and \(x_e=-x'_e\), and \(\mathbb E[\chi_B(y)\mid x,x']=\prod_{e\in B}\alpha(x_e+x'_e)\).

*Expansion of the face marks.* \(1+zf_p=\sum_{a,b\in\{0,1\}}m(a,b)\,\varphi_p(x)^a\varphi_p(y)^b\) with \(m(0,0)=1\), \(m(1,0)=m(0,1)=zv\), \(m(1,1)=zv^2\). For face sets \(S_0,S_1\), \(\prod_{p\in S_0}\varphi_p(x)=\chi_{\partial S_0}(x)\) with \(\partial\) the boundary modulo two. Since \((1+zu^2x_ex'_e)(x_e+x'_e)=(1+zu^2)(x_e+x'_e)\),
\[
T_z(x,x')=\sum_{S_0,S_1\subset F}\prod_p m(S_{0,p},S_{1,p})\;\chi_{\partial S_0}(x)
\prod_{e\in\partial S_1}\alpha(1+zu^2)(x_e+x'_e)\prod_{e\notin\partial S_1}(1+zu^2x_ex'_e).
\]
Taking matrix elements edge by edge: an edge of \(\partial S_1\) contributes \(\alpha(1+zu^2)\) and requires the row and column supports to differ there; any other edge requires them to agree and contributes \(zu^2\) if it lies in the column support \(c'\) and \(1\) otherwise. The row support is \(c\oplus\partial S_0\). Therefore \(c\oplus c'=\partial(S_0\oplus S_1)\), and with \(\Phi=S_0\oplus S_1\)
\[
T_{c,c'}(z)=\sum_{\Phi:\ \partial\Phi=c\oplus c'}\ \sum_{S_1\subset F}\ \prod_p M_{\Phi_p,S_{1,p}}\;
\Big[\frac{u(1+zu^2)}{1+u^2}\Big]^{|\partial S_1|}(zu^2)^{|c'\setminus\partial S_1|},
\qquad M=\begin{pmatrix}1&zv^2\\ zv&zv\end{pmatrix},  \tag{1}
\]
rows of \(M\) indexed by \(\Phi_p\) and columns by \(S_{1,p}\) (\(\Phi_p=0,S_{1,p}=1\) means \(S_{0,p}=1\), weight \(zv^2\); \(\Phi_p=1\) means exactly one of \(S_{0,p},S_{1,p}\), weight \(zv\)). On a torus the kernel of \(\partial\) on face sets is \(\{\emptyset,F\}\), so a boundary \(c\oplus c'\) has exactly two fillings \(\Phi\) and \(F\setminus\Phi\), and both enter (1). This is the PI's candidate \(H_b(S)\) with \(b=c'\) and \(S=S_1\), and the candidate \(M\) indexed by filling and face subset; the derivation fixes the orientation (the \(S_0\) flux acts on the row, \(H\) is attached to the column support) and shows that nothing else enters.

*Normalization, seam and trace powers.* At \(z=0\), (1) gives \(T_0=|\emptyset\rangle\langle\emptyset|\), the projection onto constants, so \(Z_{\rm s}(0)=Z_{\rm d}(0)=1\). At \(z=1\), (1) equals \(VKVK\) entrywise, where \(V=\prod_p(1+vX_p)\) with \(X_p\colon c\mapsto c\oplus\partial p\) and \(K=\operatorname{diag}(u^{|c|})\) are the one-slice and one-step operators: the slab is two fine steps with the left slice weight first. The gauge projection at each cut restricts the trace to cycles; with equal widths, \(Z_{\rm s}=\operatorname{Tr}_{\rm cyc}T^m\) and \(Z_{\rm d}=\operatorname{Tr}_{\rm cyc}T^{2m}\), the doubled circle repeating the identical list. Transposition does not change these traces.

*Sectors.* By (1), \(T_{c,c'}\ne0\) only if \(c\oplus c'\) is a boundary, so \(T\) is block diagonal in the homology class \([c]\in H_1(T^2;\mathbb Z_2)\cong\mathbb Z_2^2\): the electric center sectors. Sector \((a,b)\) collects the cycles crossing the dual line between the first two columns \(a\) times and the dual line between the first two rows \(b\) times, modulo two. Each sector is \(\{c_{ab}\oplus\partial S: S\subset F\setminus\{p_*\}\}\) for a fixed winding representative \(c_{ab}\), so it has \(2^{|F|-1}\) states: 8, 32 and 256 on the 2×2, 2×3 and 3×3 tori. In these coordinates the fillings of \(c\oplus c'\) are \(S\oplus S'\) and its complement. Only sector \((0,0)\) contains \(\emptyset\); the other sector traces \(\operatorname{Tr}_hT^j\) vanish at \(z=0\); the exact orders are listed in the `analyze` files (\(3j\) in all three nontrivial sectors on 3×3).

*Integrality and height.* With \(u=1/2,v=2/3\): \(9M\) has entries \(9,4z,6z,6z\), and per edge \(20\alpha(1+zu^2)=8+2z\), \(20zu^2=5z\). Hence \(D\,T_z\), \(D=9^{|F|}20^{|E|}\), has entries in \(\mathbb Z_{\ge0}[z]\). Every sector trace \(N_{h,j}=D^j\operatorname{Tr}_hT^j\) has nonnegative integer coefficients whose sum is at most \(D^jZ_j(1)\le D^j\big((1+u^2)^{|E|}(1+v)^{2|F|}\big)^j=25^{(|E|+|F|)j}\), since \(Z_j(1)=\mathbb E\prod(1+f_i)\) and \(0\le1+f_e\le5/4\), \(0\le1+f_p\le25/9\). Nonnegative coefficients also mean that no trace vanishes on \([0,\infty)\).

### Computation

For a prime \(p<2^{61}\) and \(z\in\{0,\dots,N-1\}\), the program builds the four sector matrices from (1) modulo \(p\), forms \(T^2\) and \(T^4\), and records \(\operatorname{Tr}T,\operatorname{Tr}T^2,\operatorname{Tr}T^4,\operatorname{Tr}T^8\). Newton interpolation through \(N=(|E|+|F|)j+1\) points gives each \(N_{h,j}\) modulo \(p\); Garner's algorithm reconstructs the integers from primes whose product exceeds the height bound, and one further prime must agree. The physical sum is \(\sum_hN_{h,j}\).

The face sum in (1) is a tensor product: \(\prod_pM_{\Phi_p,S_{1,p}}\) is the \((\Phi,S_1)\) entry of \(M^{\otimes|F|}\). For each column \(c'\) the program therefore forms the vector \(S_1\mapsto H_{c'}(S_1)\), applies \(M\) face by face (\(|F|2^{|F|-1}\) two-by-two steps), and adds the entries at \(\Phi\) and \(F\setminus\Phi\). The 3×3 run of commit `0caac4e` used the dense filling table instead; the two builds agree entrywise at five points on all three tori, and the regenerated 2×2, 2×3 and 3×3 (\(j\le2\)) polynomial files are byte-identical. Arithmetic is modulo primes \(2^{61}-c\), \(c<2^{12}\).

*Independent primal evaluation (`check` mode).* Link configurations are enumerated explicitly; gauge classes are computed as orbits of the vertex gauge group; for every class representative \(x\) and every \(x'\), the middle slice \(y\) is summed over all \(2^{|E|}\) values with the bridge probabilities \(q(xy)q(yx')/\sum_yq(xy)q(yx')\) computed from the step law, the electric mark from the two-step probability, and the face marks from the fluxes of \(x\) and \(y\). No characters, fillings or \(H\) enter. The sector traces are obtained from the twisted traces \(\operatorname{Tr}(T^jR)\), where \(R\) flips all links crossing one dual line (the center transformation), by \(\operatorname{Tr}_{ab}=\frac14\sum_{s,t}(-1)^{as+bt}\operatorname{Tr}(T^jR_1^sR_2^t)\).

### Reference checks

All in `ledger/evidence/YM-R76/`.

1. *Dual against primal, 2×2 torus, full polynomials* (`check-2x2.txt`). For each of 12 primes and each \(z=0,\dots,96\), the dual and primal values of \(\operatorname{Tr}_hT^j\) agree for all four sectors and \(j=1,2,4,8\) (18,624 comparisons). Since \(\deg\operatorname{Tr}T^8\le96\), the two constructions give the same polynomials modulo each prime. Both are polynomials in \(\mathbb Z[1/30][z]\). Per slab, the primal kernel (Haar factor \(2^{-|E|}\), electric factors \(1\pm z/4\), bridge probabilities in \(\{9/10,1/10,1/2\}\), face factors with denominator 9) has denominators dividing \(80^{|E|}9^{|F|}\), and its rows have absolute coefficient sums at most \((5/4)^{|E|}(25/9)^{|F|}\). With \(L=4(80^{|E|}9^{|F|})^j\) and the dual bound above, \(L(\operatorname{Tr}^{\rm dual}_h-\operatorname{Tr}^{\rm primal}_h)T^8\) is an integer polynomial with coefficients below \(4\cdot33\cdot(100^{8}25^{4})^8<2^{582}\), smaller than the product of the 12 primes (\(>2^{731}\)) by which each coefficient is divisible. The 2×2 dual polynomials are therefore identical to the primal ones over \(\mathbb Q\).
2. *Dual against primal, 2×3 torus* (`check-2x3.txt`, `check-2x3-full.txt`). First at \(z=0,1,2,3\) modulo \(2^{61}-1\) (64 comparisons), then at all \(z=0,\dots,144\) modulo the same prime: all four sectors and \(j=1,2,4,8\) agree (2,320 comparisons), so the 2×3 dual and primal polynomials coincide modulo \(2^{61}-1\) (one prime does not reach the height needed for an identity over \(\mathbb Q\)). The sectors \((1,0)\) and \((0,1)\) differ here (shortest windings 2 and 3), which tests the sector assignment.
3. *Structure, all four tori* (`check-*.txt`, including 3×4). \(T_1=VKVK\) entrywise in every sector, and \(T_0=|\emptyset\rangle\langle\emptyset|\), modulo two or more primes.
4. *Replay of YM-R73's 2×2 torus.* The exact physical 2×2 polynomials reproduce the independent numbers of YM-R73 (whose torus code uses a primal flux-holonomy representation): \(\kappa(1)=0.2800709\) at \(m=2\) and \(0.02125911\) at \(m=4\); nearest zeros of the physical \(Z_{\rm d}\) at \(m=2\): \(0.716467\pm0.567534i\), \(|z|=0.914013\); two zeros in \(|z|<1\), sixteen in \(|z|<2\) (`analyze-2x2-m2.txt`, `analyze-2x2-m4.txt`).
5. *YM-R71 cancellation.* In every case the coefficients of \(2\log Z_{\rm s}-\log Z_{\rm d}\) below degree \(m\) vanish exactly (physical sum), and \(Z_{\rm s}(0)=Z_{\rm d}(0)=1\).

### Certification of zeros

Two exact tests are used; floating roots only propose centers.

- *Enclosure of every zero (`enclose` mode).* Let \(p\) have degree \(n\), leading coefficient \(a_n\), and let \(z_1,\dots,z_n\) be distinct dyadic approximations (Aberth iteration in double precision, then converted exactly). With the Weierstrass corrections \(w_i=p(z_i)/(a_n\prod_{j\ne i}(z_i-z_j))\), Lagrange interpolation gives \(p(z)/a_n=\det(z-\operatorname{diag}(z_i)+w\mathbf 1^{\!\top})\). By Gerschgorin's theorem every zero lies in \(\bigcup_iD(z_i,n|w_i|)\), and a union of \(k\) disks disjoint from the others contains exactly \(k\) zeros. The program first applies exact Weierstrass steps \(z_i\mapsto z_i-w_i\) (rounded to \(2^{-192}\)) until every correction is below \(2^{-152}\), then evaluates \(p(z_i)\) and the products exactly in Gaussian integers and rounds \(n|w_i|\) up. The minimum over \(i\) of \(\operatorname{dist}(z_i,[0,1])-n|w_i|\) is then a certified lower bound for the distance of the whole zero set to \([0,1]\), and an isolated nearest disk certifies an upper bound.
- *One zero by Rouché (`certify` mode).* After exact Newton polishing of a center \(c\), with \(\rho\ge|c|\) rational and \(r=2^{-R}\): if \(|p(c)|+\tfrac{r^2}{2}p''(\rho+r)<r|p'(c)|\), then \(p\) has exactly one zero in \(|z-c|<r\). This uses only that \(p\) has nonnegative coefficients: the Taylor coefficients at \(c\) satisfy \(|q_k|\le p^{(k)}(\rho)/k!\), and \(\sum_{k\ge2}p^{(k)}(\rho)r^k/k!\le\tfrac{r^2}{2}p''(\rho+r)\). Noncancellation: if the other trace \(q\) satisfies \(|q(c)|>r\,q'(\rho+r)\), it has no zero in \(|z-c|\le r\). Independently, \(\gcd(Z_{\rm s},Z_{\rm d})=1\) over \(\mathbb Q\) (after removing powers of \(z\)) follows when the gcd modulo a prime not dividing the leading coefficients has degree zero.

### Resource bounds (recorded before the 3×3 run)

`bounds.txt`. On the 3×3 torus, \(|E|=18\), \(|F|=9\), 1,024 cycles in four sectors of 256. Degrees: \(\operatorname{Tr}T^2\le54\), \(\operatorname{Tr}T^4\le108\), \(\operatorname{Tr}T^8\le216\); integer heights \(\le25^{27j}\): 251, 502 and 1,004 bits. Plan: 217 points times 18 primes (17 for the height of \(\operatorname{Tr}T^8\), one check prime) = 3,906 modular evaluations of about \(2.7\cdot10^8\) products each. Measured on the structure check: about 0.5 s per evaluation and 14 MB resident per thread. Expected: about 10 minutes on four threads, below 100 MB, output about 0.5 MB. The case \(m=2\) needs only \(\operatorname{Tr}T^2\) and \(\operatorname{Tr}T^4\); the same run gives \(m=4\) through \(\operatorname{Tr}T^8\).

### Smaller tori (`enclose-2x2-m*.txt`, `enclose-2x3-m*.txt`)

Certified distance to \([0,1]\) of the nearest zero (every disk of the enclosure has radius below \(10^{-55}\), and the nearest disk is isolated in all 40 cases; the conjugate zero has the same distance). The second column of each pair is the doubled trace. Nontrivial sectors are stripped of their zero at the origin (orders in the `analyze` files).

| torus, \(m\) | \((0,0)\) s / d | \((1,0)\) s / d | \((0,1)\) s / d | \((1,1)\) s / d | physical s / d |
|---|---|---|---|---|---|
| 2×2, 2 | 0.605785 / 0.567139 | 0.643219 / 0.570602 | same as \((1,0)\) | 0.189842 / 0.134806 | 0.576767 / 0.567534 |
| 2×2, 4 | 0.567139 / 0.557421 | 0.570602 / 0.528384 | same as \((1,0)\) | 0.134806 / 0.125568 | 0.567534 / 0.557074 |
| 2×3, 2 | 0.455117 / 0.424767 | 0.553957 / 0.515967 | 0.504086 / 0.465964 | 0.211149 / 0.212055 | 0.416357 / 0.438167 |
| 2×3, 4 | 0.424767 / 0.417055 | 0.515967 / 0.453627 | 0.465964 / 0.458121 | 0.212055 / 0.195991 | 0.438167 / 0.407671 |

For equal widths the doubled trace at \(m\) is the short trace at \(2m\), which the table confirms. In the neutral sector and in the physical sum the nearest zeros lie at \(0.72\)–\(0.94\) in real part; in the sector \((1,1)\) they lie in \(\operatorname{Re}z<0\) near the origin; in \((1,0)\), \((0,1)\) the real parts drift toward zero as \(m\) grows.

### The 3×3 torus

`poly-3x3.txt` (SHA-256 `8264413d07fb154b6dcff890bdb746d0a430abb6abc4ef7daf3e8aa8cdea986f`) holds the integers \(N_{h,j}=D^j\operatorname{Tr}_hT^j\), \(D=9^9 20^{18}\), for the four sectors and their sum, \(j=1,2,4,8\). The run took 998 s on four threads (3,394 s of processor time) and 30 MB; every coefficient passed the 18th (check) prime and the a priori height bound (`run-3x3.txt`). The polynomial checks of `analyze-3x3-m*.txt`: \(Z(0)=1\); the coefficients of \(2\log Z_{\rm s}-\log Z_{\rm d}\) vanish below degree \(m\) (first nonzero ones \(2.330\cdot10^{-3}\) at degree 2 for \(m=2\), \(3.016\cdot10^{-7}\) at degree 4 for \(m=4\)); the sectors \((1,0)\) and \((0,1)\) coincide, as the 90° rotation requires; the nontrivial sector traces \(\operatorname{Tr}_hT^j\) vanish at \(z=0\) to order exactly \(3j\). For every sector and the sum, the gcd of the short and doubled traces (powers of \(z\) removed) has degree 0 modulo the prime \(p=2305843009213690627\), which divides neither leading coefficient. Hence \(\gcd(Z_{\rm s},Z_{\rm d})=1\) over \(\mathbb Q\): no zero cancels anywhere.

*Nearest zero to \([0,1]\), certified as the minimum over all zeros* (`enclose-3x3-m2.txt`, `enclose-3x3-m4.txt`). Every disk of the enclosures has radius below \(5\cdot10^{-56}\); each nearest disk is isolated; the conjugate zero has the same distance. Entries: zero (one of a conjugate pair), then its distance to \([0,1]\).

| sector | \(m=2\), short \(\operatorname{Tr}T^2\) | \(m=2\), double \(\operatorname{Tr}T^4\) (\(=m=4\) short) | \(m=4\), double \(\operatorname{Tr}T^8\) |
|---|---|---|---|
| \((0,0)\) | \(1.036746\pm0.348394i\); 0.350327 | \(1.026356\pm0.327359i\); 0.328418 | \(1.023701\pm0.321983i\); 0.322854 |
| \((1,0)=(0,1)\) | \(0.720198\pm0.443827i\); 0.443827 | \(0.479390\pm0.466826i\); 0.466826 | \(0.264080\pm0.413243i\); 0.413243 |
| \((1,1)\) | \(-0.039215\pm0.076671i\); 0.086118 | \(-0.047628\pm0.045074i\); 0.065576 | \(-0.039366\pm0.032767i\); 0.051219 |
| physical | \(1.029973\pm0.307709i\); **0.309165** | \(1.019067\pm0.335622i\); 0.336164 | \(1.020954\pm0.323265i\); 0.323943 |

More digits: physical short at \(m=2\), center \(1.0299734967536012959309448236879411826304+0.3077085356285485729340225705726751184203\,i\), one zero within \(2^{-240}\) (Rouché, `certify-3x3-m2.txt`), distance \(0.309164929133794\) to the endpoint 1. The same file certifies the other three entries of the \(m=2\) columns for the neutral sector and the sum, and shows in each case that the other trace of the pair (and every other sector trace) has no zero within \(2^{-240}\). In particular the physical short zero is a zero of the sum alone: no individual sector trace vanishes there.

Other certified data from the enclosures: the physical and neutral traces have no zero in \(|z|<1\) on the 3×3 torus (smallest moduli 1.07496 and 1.07291 at \(m=2\), 1.07091 for the physical \(\operatorname{Tr}T^8\)); zeros in \(|z|<2\): 20 and 42 (physical, \(m=2\)), 86 (physical \(\operatorname{Tr}T^8\)). The sector \((1,1)\) has its nearest zeros in \(\operatorname{Re}z<0\) close to the origin, next to its zero of order \(3m\) (short) or \(6m\) (double) at \(z=0\).

*Real-axis cost* \(\kappa(1)=2\log Z_{\rm s}(1)-\log Z_{\rm d}(1)\), from the exact values:

| torus | physical \(m=2\) | physical \(m=4\) | sectors \((0,0)\), \((1,0)\), \((1,1)\) at \(m=2\) | at \(m=4\) |
|---|---|---|---|---|
| 2×2 | 0.2800709 | 0.02125911 | \(1.30\cdot10^{-5}\), \(1.99\cdot10^{-4}\), \(3.07\cdot10^{-5}\) | \(8.1\cdot10^{-11}\), \(1.9\cdot10^{-8}\), \(7.9\cdot10^{-11}\) |
| 2×3 | 0.3461509 | 0.06682246 | \(1.55\cdot10^{-4}\), \(1.12\cdot10^{-3}\), \(1.53\cdot10^{-4}\) | \(1.1\cdot10^{-8}\), \(3.1\cdot10^{-7}\), \(1.6\cdot10^{-9}\) |
| 3×3 | 0.1851463 | 0.008006616 | \(4.08\cdot10^{-4}\), \(4.64\cdot10^{-3}\), \(8.62\cdot10^{-4}\) | \(7.3\cdot10^{-8}\), \(5.0\cdot10^{-6}\), \(4.2\cdot10^{-8}\) |

The physical cost is two to three orders of magnitude above every sector cost: it comes from the weights of the nontrivial sectors relative to the neutral one (on 3×3 at \(m=2\), \(\operatorname{Tr}_hT^2(1)=5.10735,\ 0.226227,\ 0.226227,\ 0.053018\)), as YM-R73 observed on 2×2.

### A fourth size: the 3×4 torus, short traces at \(m=2\)

With the Kronecker build, the 3×4 torus (\(|E|=24\), \(|F|=12\), four sectors of 2,048 states) is within reach for \(\operatorname{Tr}T\) and \(\operatorname{Tr}T^2\), which need no matrix product: 73 points times 7 primes, 955 s on three threads, 396 MB (`run-3x4.txt`; bound recorded in commit `d3ece21` before the run). `poly-3x4.txt` (SHA-256 `35955eb89e156526d4f522d29ed35d30ba40867d5e1485a9065638d8bbdf06a6`) holds \(N_{h,j}\), \(j=1,2\). The doubled trace \(\operatorname{Tr}T^4\) as a polynomial would need about \(2\cdot10^3\) evaluations with \(2048^3\) products each and was not computed. Its exact value at \(z=1\) was (`value-3x4.txt`, 12 primes).

| 3×4, \(m=2\), short \(\operatorname{Tr}T^2\) | nearest zero | distance to \([0,1]\) |
|---|---|---|
| \((0,0)\) | \(1.086486\pm0.281286i\) | 0.294282 |
| \((1,0)\) (winding of length 3) | \(0.857383\pm0.380811i\) | 0.380811 |
| \((0,1)\) (winding of length 4) | \(0.789613\pm0.368651i\) | 0.368651 |
| \((1,1)\) | \(-0.074324\pm0.113718i\) | 0.135853 |
| physical | \(1.069268\pm0.249318i\) | **0.258761** |

All distances are certified minima over all zeros (`enclose-3x4-m2.txt`); the physical and neutral zeros carry Rouché disks of radius \(2^{-240}\), and no sector trace vanishes at the physical zero (`certify-3x4-m2.txt`). The physical short trace has no zero in \(|z|<1\) (smallest modulus 1.09795). \(\kappa(1)=0.1508043\) at \(m=2\) and \(0.8183177\) at \(m=1\). At \(m=1\) (short \(\operatorname{Tr}T\), double \(\operatorname{Tr}T^2\), both exact, \(\gcd=1\) in every sector) the physical nearest distances are 0.351531 and 0.258761 (`enclose-3x4-m1.txt`, `analyze-3x4-m1.txt`).

*Noncancellation at \(m=2\) without the exact doubled polynomial* (`ctrace-3x4-phys.txt`). The sector matrices were evaluated at the double-precision center \(c_f\) of the physical zero (within \(10^{-16}\) of the exact center) in complex double precision by the same Kronecker program. Every operation is an addition or a multiplication whose absolute-value image is the same program at \(|c_f|\) with positive weights; by induction on the operation depth \(K\), the computed value differs from the exact one by at most \(((1+\varepsilon)^K-1)\) times the value at \(|c_f|\), with \(\varepsilon=2.83\cdot2^{-53}\) per complex operation. Here \(K\le60+n+1+n^2+5\) with \(n=2048\), the value at \(|c_f|\) is at most \(|c_f|^{144}\operatorname{Tr}T^4(1)\) by nonnegativity of the coefficients, and the variation over the disk \(|z-c_f|\le9.8\cdot10^{-16}\) is at most \(\delta\cdot144\,(|c_f|+\delta)^{143}\operatorname{Tr}T^4(1)\). Result: \(|\operatorname{Tr}T^4(c_f)|=4.1031\) against an error bound \(3.0\cdot10^{-2}\) and a variation \(4.1\cdot10^{-6}\), so the physical doubled trace does not vanish at the certified short zero. The same program reproduces the exact 3×3 values at the 3×3 physical zero to about \(10^{-15}\) (physical \(\operatorname{Tr}T^2=8\cdot10^{-14}\) there, \(\operatorname{Tr}T^4=-0.447628-0.826636i\), equal to the exact polynomial value).

### Comparison with the PI's pilot (made after commit `0f35567`)

My 2×2 and 2×3 numbers were computed and committed before I opened the PI's intake notes and pilot outputs. The pilot (a floating secant search on a Walsh form of the dual transfer) lists, for \(m=2\): 2×2 physical short zero \(0.7525921433+0.5767672212i\) and neutral \(0.7272604349+0.6057851037i\); 2×3 physical \(0.8862345788+0.4163566769i\) and neutral \(0.8993141229+0.4551174452i\); sector values at \(z=1\) of \(\operatorname{Tr}T^2\): \([4.9803878,0.36255459,0.36255459,0.05408872]\) (2×2) and \([5.126834,0.94937826,0.08313006,0.04025869]\) (2×3). All agree with the exact polynomials here to the digits printed. The PI's exact 2×2 certificate (neutral sector, Schur–Cohn counts about \(3/4\)) was not repeated; the enclosures above contain it as a special case.

### Commands

From `Rust/exact-transfer`, with the build directory in a private folder:

```
cargo build --release --offline --example ym_r76_sector_square --target-dir <build>
B=<build>/release/examples/ym_r76_sector_square
$B bounds 3 3 8                      # degrees, heights, primes, work
$B check 2 2 8 12 > check-2x2.txt    # dual vs primal, 97 points, 12 primes; about 7 min
$B check 2 3 8 1 4 > check-2x3.txt   # 4 points; about 5 min
$B check 3 3 8 2 0                   # T(1) = VKVK and T(0) on the 3x3 torus
$B poly 2 2 8 1 > poly-2x2.txt       # exact polynomials; under 1 s
$B poly 2 3 8 2 > poly-2x3.txt       # about 3 s
$B poly 3 3 8 4 > poly-3x3.txt       # about 17 min on four threads
$B analyze poly-3x3.txt 2            # kappa(1), R71 cancellation, gcd tests, floating roots
$B enclose poly-3x3.txt 2            # certified enclosure of every zero
$B certify poly-3x3.txt 2 4 short <re> <im> 240   # Rouche certificate of one zero
$B check 2 3 8 1 > check-2x3-full.txt # all 145 points, one prime; about 30 min
$B poly 3 4 2 3 > poly-3x4.txt       # Tr T, Tr T^2 on 3x4; about 16 min on three threads
$B value 3 4 3                       # exact Tr T^j(1), j = 1, 2, 4, on 3x4; a few minutes
$B enclose poly-3x4.txt 2            # short traces only (no Tr T^4 polynomial)
$B ctrace 3 4 1.0692680957083654 0.24931775694109597 7.31 45.87   # about 90 s
```

## Not done / not checked

- No growing-volume statement: the largest torus is 3×4, and there only the short traces at \(m=1,2\) and the doubled trace at \(m=1\) are exact polynomials. A 4×4 torus has sectors of \(2^{15}\) states; one sector matrix alone has \(2^{30}\) entries (8 GB modulo a prime), beyond the memory budget. A transfer that adds one column of faces at a time would be needed.
- The 2×3 comparison with the primal enumeration is complete modulo one prime only. The 3×3 and 3×4 polynomials rest on the derivation, the 2×2 and 2×3 checks, and the structural checks \(T_1=VKVK\), \(T_0=|\emptyset\rangle\langle\emptyset|\) and the YM-R71 cancellation; no primal 3×3 computation exists.
- Only \(u=1/2\), \(v=2/3\), width two and \(m=2,4\). Larger \(m\), other weights and unequal widths were not computed. For unequal widths the orientation of (1) matters; with equal widths it does not.
- The mechanism behind the approach to \(z\approx1\) (which eigenvalues of which sectors become equimodular there) was not computed. The certificate that the physical short zero is not a zero of any sector trace is exact; its interpretation as interference between the neutral and winding sectors is not.
- Timing: between 17:06 and 02:47 UTC the session stood still (a command waited for approval), so the 18:00, 20:00 and 21:40 checkpoints were not committed separately; the last commit before the pause, `d3ece21`, is replayable, and the 3×4 and full 2×3 runs had finished by 17:20.
- The PI's 2×2 neutral certificate on the Codex branch was not opened or repeated; only the intake summary and pilot outputs were read, after commit `0f35567`.

## Questions for the strategist

1. Between 2×2, 2×3, 3×3 and 3×4 the nearest physical zero approaches \([0,1]\) (0.577, 0.416, 0.309, 0.259) and moves to \(\operatorname{Re}z\approx1.07\), so the closest point of the segment is the physical endpoint. Is a column-by-column transfer on \(3\times L\) tori (sectors of \(2^{3L-1}\) states) the right next test of a pinch at \(z=1\), now that \(L=4\) is in hand for the short trace? A strip of fixed width is still a finite-volume statement but separates the two lengths.
2. Since the physical zero is a zero of the sum but of no single sector, should the estimate (5) of YM-R71 be applied sector by sector, with the sector weights at \(z=1\) handled separately? On 3×3 the sector costs are 40 to \(10^5\) times smaller than the physical cost. The neutral sector, however, has its own zeros at comparable distance (0.350 short and 0.328 double at \(m=2\), against 0.309 and 0.336 for the sum), so a sector split alone would not remove the approach.

## Resume here

Done: the dual sector transfer with its derivation and reference checks; exact 2×2, 2×3, 3×3 (\(j\le8\)) and 3×4 (\(j\le2\)) sector polynomials; certified nearest zeros, gcd tests and \(\kappa(1)\). Next concrete step: a transfer along one spatial direction (faces added column by column) to reach \(3\times L\) and \(4\times4\) tori without storing the sector matrices, then the same enclosure of the physical and neutral zeros near \(z=1\).
