# YM-R76. Electric center sectors of the width-two Z2 slab transfer on the 3×3 torus

Request R-23 of the PI. Base: `notes/YM-R71-temporal-slabs.md` (marks, slabs, short and doubled circle) and `notes/YM-R73-slab-zeros.md` (the parameter \(z\), the \(\mathbb Z_2\) normalization). Program: `Rust/exact-transfer/examples/ym_r76_sector_square.rs` (written for this packet; it shares only the rational-to-double helpers of `src/exact.rs`). Outputs: `ledger/evidence/YM-R76/`. Author: claude-r76 (Claude Opus 5.5).

## Result

STATUS: checkpoint draft. Reference checks and resource bounds only; the 3×3 results follow.

## Labels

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

*Sectors.* By (1), \(T_{c,c'}\ne0\) only if \(c\oplus c'\) is a boundary, so \(T\) is block diagonal in the homology class \([c]\in H_1(T^2;\mathbb Z_2)\cong\mathbb Z_2^2\): the electric center sectors. Sector \((a,b)\) collects the cycles crossing the dual line between the first two columns \(a\) times and the dual line between the first two rows \(b\) times, modulo two. Each sector is \(\{c_{ab}\oplus\partial S: S\subset F\setminus\{p_*\}\}\) for a fixed winding representative \(c_{ab}\), so it has \(2^{|F|-1}\) states: 8, 32 and 256 on the 2×2, 2×3 and 3×3 tori. In these coordinates the fillings of \(c\oplus c'\) are \(S\oplus S'\) and its complement. Only sector \((0,0)\) contains \(\emptyset\); the other sector traces vanish at \(z=0\) to order \(m\) times the shortest winding length.

*Integrality and height.* With \(u=1/2,v=2/3\): \(9M\) has entries \(9,4z,6z,6z\), and per edge \(20\alpha(1+zu^2)=8+2z\), \(20zu^2=5z\). Hence \(D\,T_z\), \(D=9^{|F|}20^{|E|}\), has entries in \(\mathbb Z_{\ge0}[z]\). Every sector trace \(N_{h,j}=D^j\operatorname{Tr}_hT^j\) has nonnegative integer coefficients whose sum is at most \(D^jZ_j(1)\le D^j\big((1+u^2)^{|E|}(1+v)^{2|F|}\big)^j=25^{(|E|+|F|)j}\), since \(Z_j(1)=\mathbb E\prod(1+f_i)\) and \(0\le1+f_e\le5/4\), \(0\le1+f_p\le25/9\). Nonnegative coefficients also mean that no trace vanishes on \([0,\infty)\).

### Computation

For a prime \(p<2^{61}\) and \(z\in\{0,\dots,N-1\}\), the program builds the four sector matrices from (1) modulo \(p\) (a product of a \(2^{|F|-1}\times2^{|F|}\) filling table with a \(2^{|F|}\times2^{|F|-1}\) table of \(H\)), forms \(T^2\) and \(T^4\), and records \(\operatorname{Tr}T,\operatorname{Tr}T^2,\operatorname{Tr}T^4,\operatorname{Tr}T^8\). Newton interpolation through \(N=(|E|+|F|)j+1\) points gives each \(N_{h,j}\) modulo \(p\); Garner's algorithm reconstructs the integers from primes whose product exceeds the height bound, and one further prime must agree. The physical sum is \(\sum_hN_{h,j}\).

*Independent primal evaluation (`check` mode).* Link configurations are enumerated explicitly; gauge classes are computed as orbits of the vertex gauge group; for every class representative \(x\) and every \(x'\), the middle slice \(y\) is summed over all \(2^{|E|}\) values with the bridge probabilities \(q(xy)q(yx')/\sum_yq(xy)q(yx')\) computed from the step law, the electric mark from the two-step probability, and the face marks from the fluxes of \(x\) and \(y\). No characters, fillings or \(H\) enter. The sector traces are obtained from the twisted traces \(\operatorname{Tr}(T^jR)\), where \(R\) flips all links crossing one dual line (the center transformation), by \(\operatorname{Tr}_{ab}=\frac14\sum_{s,t}(-1)^{as+bt}\operatorname{Tr}(T^jR_1^sR_2^t)\).

### Reference checks

All in `ledger/evidence/YM-R76/`.

1. *Dual against primal, 2×2 torus, full polynomials* (`check-2x2.txt`). For each of 12 primes and each \(z=0,\dots,96\), the dual and primal values of \(\operatorname{Tr}_hT^j\) agree for all four sectors and \(j=1,2,4,8\) (18,624 comparisons). Since \(\deg\operatorname{Tr}T^8\le96\), the two constructions give the same polynomials modulo each prime. Both are polynomials in \(\mathbb Z[1/30][z]\). Per slab, the primal kernel (Haar factor \(2^{-|E|}\), electric factors \(1\pm z/4\), bridge probabilities in \(\{9/10,1/10,1/2\}\), face factors with denominator 9) has denominators dividing \(80^{|E|}9^{|F|}\), and its rows have absolute coefficient sums at most \((5/4)^{|E|}(25/9)^{|F|}\). With \(L=4(80^{|E|}9^{|F|})^j\) and the dual bound above, \(L(\operatorname{Tr}^{\rm dual}_h-\operatorname{Tr}^{\rm primal}_h)T^8\) is an integer polynomial with coefficients below \(4\cdot33\cdot(100^{8}25^{4})^8<2^{582}\), smaller than the product of the 12 primes (\(>2^{731}\)) by which each coefficient is divisible. The 2×2 dual polynomials are therefore identical to the primal ones over \(\mathbb Q\).
2. *Dual against primal, 2×3 torus, point values* (`check-2x3.txt`). At \(z=0,1,2,3\) modulo \(2^{61}-1\), all four sectors and \(j=1,2,4,8\) agree (64 comparisons). The sectors \((1,0)\) and \((0,1)\) differ here (shortest windings 2 and 3), which tests the sector assignment.
3. *Structure, all three tori* (`check-*.txt`). \(T_1=VKVK\) entrywise in every sector, and \(T_0=|\emptyset\rangle\langle\emptyset|\), modulo two or more primes.
4. *Replay of YM-R73's 2×2 torus.* The exact physical 2×2 polynomials reproduce the independent numbers of YM-R73 (whose torus code uses a primal flux-holonomy representation): \(\kappa(1)=0.2800709\) at \(m=2\) and \(0.02125911\) at \(m=4\); nearest zeros of the physical \(Z_{\rm d}\) at \(m=2\): \(0.716467\pm0.567534i\), \(|z|=0.914013\); two zeros in \(|z|<1\), sixteen in \(|z|<2\) (`analyze-2x2-m2.txt`, `analyze-2x2-m4.txt`).
5. *YM-R71 cancellation.* In every case the coefficients of \(2\log Z_{\rm s}-\log Z_{\rm d}\) below degree \(m\) vanish exactly (physical sum), and \(Z_{\rm s}(0)=Z_{\rm d}(0)=1\).

### Certification of zeros

Two exact tests are used; floating roots only propose centers.

- *Enclosure of every zero (`enclose` mode).* Let \(p\) have degree \(n\), leading coefficient \(a_n\), and let \(z_1,\dots,z_n\) be distinct dyadic approximations (Aberth iteration in double precision, then converted exactly). With the Weierstrass corrections \(w_i=p(z_i)/(a_n\prod_{j\ne i}(z_i-z_j))\), Lagrange interpolation gives \(p(z)/a_n=\det(z-\operatorname{diag}(z_i)+w\mathbf 1^{\!\top})\). By Gerschgorin's theorem every zero lies in \(\bigcup_iD(z_i,n|w_i|)\), and a union of \(k\) disks disjoint from the others contains exactly \(k\) zeros. The program evaluates \(p(z_i)\) and the products exactly in Gaussian integers and rounds \(n|w_i|\) up. The minimum over \(i\) of \(\operatorname{dist}(z_i,[0,1])-n|w_i|\) is then a certified lower bound for the distance of the whole zero set to \([0,1]\), and an isolated nearest disk certifies an upper bound.
- *One zero by Rouché (`certify` mode).* After exact Newton polishing of a center \(c\), with \(\rho\ge|c|\) rational and \(r=2^{-R}\): if \(|p(c)|+\tfrac{r^2}{2}p''(\rho+r)<r|p'(c)|\), then \(p\) has exactly one zero in \(|z-c|<r\). This uses only that \(p\) has nonnegative coefficients: the Taylor coefficients at \(c\) satisfy \(|q_k|\le p^{(k)}(\rho)/k!\), and \(\sum_{k\ge2}p^{(k)}(\rho)r^k/k!\le\tfrac{r^2}{2}p''(\rho+r)\). Noncancellation: if the other trace \(q\) satisfies \(|q(c)|>r\,q'(\rho+r)\), it has no zero in \(|z-c|\le r\). Independently, \(\gcd(Z_{\rm s},Z_{\rm d})=1\) over \(\mathbb Q\) (after removing powers of \(z\)) follows when the gcd modulo a prime not dividing the leading coefficients has degree zero.

### Resource bounds (recorded before the 3×3 run)

`bounds.txt`. On the 3×3 torus, \(|E|=18\), \(|F|=9\), 1,024 cycles in four sectors of 256. Degrees: \(\operatorname{Tr}T^2\le54\), \(\operatorname{Tr}T^4\le108\), \(\operatorname{Tr}T^8\le216\); integer heights \(\le25^{27j}\): 251, 502 and 1,004 bits. Plan: 217 points times 18 primes (17 for the height of \(\operatorname{Tr}T^8\), one check prime) = 3,906 modular evaluations of about \(2.7\cdot10^8\) products each. Measured on the structure check: about 0.5 s per evaluation and 14 MB resident per thread. Expected: about 10 minutes on four threads, below 100 MB, output about 0.5 MB. The case \(m=2\) needs only \(\operatorname{Tr}T^2\) and \(\operatorname{Tr}T^4\); the same run gives \(m=4\) through \(\operatorname{Tr}T^8\).

## Not done / not checked

## Questions for the strategist
