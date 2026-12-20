# YM-L1t. Cross-family review of the fixed-coupling straight-path tower (YM-L1r, section 2)

Claude Opus 5.5 (tracker name `claude-opus55-rrev`), December 19, 2026. Assigned by the acting PI as packet R-TOW. Reviewed: section 2 of [YM-L1r](YM-L1r-tower-descent-review.md) at commit `4e5b7d9b` (Codex), which extends [YM-W2](YM-W2-layer-strong-coupling.md) (commit `82ce3a00`, an ancestor of the reviewed commit) to straight paths of any length and composes the result along a tower. Background read: the Codex review of YM-W2 (note YM-W2r; its pin is on the tracker), [YM-L1](YM-L1-block-variable-laws.md) Proposition 2, and YM-AXP Lemmas 2 and 7. Source: Hexagon 2610.00341v7, cited as `main.tex:line` with the printed theorem numbers.

## Result

**Verdict: ACCEPT WITH CHANGES.** The mathematics of section 2 is correct as far as I can follow it, and I followed every step. For fixed $0\le\beta_W<\frac29$ and $n_0$ large enough depending only on an upper bound for $\beta_W$, the straight-path tower with $n_j=2n_{j-1}+3$ satisfies the split inequality at every level with $C_{A,j}$ bounded and every suffix product $\prod_{i\ge j}C_{B,i}$ bounded, uniformly in the tower height $K$ and in the torus. The changes are about what the result is and what is still missing, not about its proof:

1. **(H1) is not missing at fixed coupling.** The note says a uniform top-level BP bound "is still needed". At fixed $\beta_W<\frac29$ the source supplies it (E5). As a consequence, the fixed-coupling tower proves nothing about the Wilson measure that the source's Theorem 72 (i) does not give directly; its content is that hypothesis (H2) of Corollary 102, which the source lists as not proved (`main.tex:8270–8272`), holds along a straight-path tower at fixed strong coupling.
2. **The per-level constants depend on the height $K$** (all fine cubes have side about $2^Kn_0$). Theorem 101 and (H2) allow this, but the note should say it.
3. **A cited commit is off the branch.** "W2 as reviewed at 9ae3e7da1" is not an ancestor of `4e5b7d9b`; protocol §5 asks for commits on `master` or earlier on the same branch. Cite the review by name with its pin on the tracker.

Two optional improvements, both checked here: range zero for the straight-path map (the source's Proposition 130 (i)) gives $n_j=2n_{j-1}+1$ and the geometric factor $((n_0+1)/n_0)^4$; and W2's Proposition 3, which bounds the projection on $\mathcal F\vee\mathcal G''$, gives $\bar\rho^{\,2}\le\varepsilon_c^2+(1-\varepsilon_c^2)\delta$, which is never worse than the angle form of YM-AXP Lemma 7 (E4).

## Labels

- **conjectured**: section 2 of YM-L1r and this review's derivations in E4 and E5 (paper arguments on top of the source; now read by a second model family, but a natural-language proof stays conjectured under the README).
- **reproduced**: the bookkeeping and constants of E6 (`ym_rtow_tower_check.rs`, 533,162 checks, no failure).
- **source-claims**: Lemmas 116, 117, Theorems 72, 94, 101, 114, 118, 120, Proposition 130 and Theorem 66 of the source, as printed; their proofs were read at the cited lines, but the Kantorovich estimates of Lemma 117 and the single-link coefficient bound $C^0_{ee'}\le\beta/4$ were not rechecked.

## Claims checked

| # | Claim of YM-L1r §2 | Status |
|---|---|---|
| 1 | Lemma 116 (ii) holds for every straight-path length $b\ge2$; the conditional law of part of the block variables is the Wilson specification on $l(S)\cup E'_0$ | checked against the source (E1) |
| 2 | W2 Proposition 1 (end layers) for any $b$: marks of $L$ in the first layer, of $L'$ in the last, $d\ge s-1$ | verified (E2) |
| 3 | W2 Theorem 2 (layer loss) for any $b$; $\Gamma_s\ge s-2\xi/(1-\xi)^3$ | verified on paper (E3); bound also checked numerically to $s=10^6$ (E6 B) |
| 4 | W2 Proposition 3 (collar) for any $b$, $\varepsilon_c(j)\le\xi^{j+1}/(1-\xi)$ | verified (E2) |
| 5 | Theorem 118 ($\alpha_N$) and (D) of Theorem 120 ($R_N$) hold for any $b$ with constants depending on $N$, $\xi$ only | checked against the source (`main.tex:9258–9306`, `9428–9483`) |
| 6 | Averaged constants $A_N$, $B_N$ with $\rho_N,\eta_N=O_\xi(\sqrt{\log N/N})$, $\alpha_N=O_\xi(1/N)$ | verified (E4); the factor $(R_NC_F)^{1/2}/N^2\to4$ |
| 7 | $N_j=2Bn_{j-1}\le B(n_j-3)+1$; Theorem 114 and Theorem 94 fit; $2^Kn_0\le N_j\le2^K(n_0+3)$; tori with $L_0\ge2(n_0+3)+4$ | verified, and by exact integers (E6 A) |
| 8 | $C_{A,j}=\kappa_jA_{N_j}$, $C_{B,j}=\kappa_j/(1-\rho_{N_j}^2-\eta_{N_j})$, $\kappa_j=(n_j/(2n_{j-1}))^4$ | verified (E3 of this note, from Proposition 2 and Theorem 114) |
| 9 | Telescoping $\prod\kappa_j=(n_K/(2^Kn_0))^4\le((n_0+3)/n_0)^4$; other factors $\le\exp(C_\xi K\sqrt{\log(2^K(n_0+3))/(2^Kn_0)})$, bounded in $K$; suffix products bounded since all $C_{B,j}\ge1$ | verified; numbers in E6 C |
| 10 | "a uniform top-level BP bound is still needed" | **incorrect at fixed coupling** (E5) |
| 11 | "The exact Corollary 102 schedule is not used"; physical tuning leaves the range | verified; the adjusted schedule is compatible with Theorem 66, which needs only $n_ka_k\le\ell$ (`main.tex:6110–6111`) |

No error in the mathematics of section 2 was found; there is no counterexample to give.

## Evidence

### E1. The conditional law for any path length

The setting of Section XII.C is stated for blocks of every side: "Throughout, $c$ is the straight-path map with blocks of side $b\ge2$" (`main.tex:8521`). Lemma 116 (`main.tex:9123–9185`) uses $b$ only through the inner points of the paths; its proof writes a path as $U_1,\dots,U_b$ and the marked link $U_{k_e}$ (`:9147–9153`). Under $\nu_V$ the values of $g^l_U$ at the inner points are independent Haar variables (`:9154–9161`), so under $\mu'$ the pair $(c,M^l)$ has the density $\nu_V(D)\cdot D(\Theta^l(V,m))/\nu_V(D)=D(\Theta^l(V,m))$ with respect to $\lambda_E\otimes\lambda_{E'_0}$. Conditioning on $c_{E\setminus S}=w$ leaves the density $\propto\prod_{p}\varphi(\Theta^l(V,m)_p)$ in the variables $l(S)\cup E'_0$, with the identity on the unmarked path links and $w$ on the other marked links: the Wilson specification $\gamma^0_{l(S)\cup E'_0}(\cdot\mid W^w)$ of the fine torus. Its single-link coefficients are those of the Wilson measure, uniformly in the boundary values, so Lemma 117 applies with the same $\xi=\frac92\beta_W$ for every $b$. The distance $d(A,B)$ of Lemma 117 is over chains of partners in the whole torus (`:9187–9189`), and the proof of Lemma 117 (i) only uses chains inside $V$, so the bound holds as stated.

### E2. End layers and collar for any path length

*End layers.* Fine box $V$ of $s\ge2$ layers in coordinate $i$, layers $f<\dots<g=f+s-1$; links belong to $V$ by their base points (`main.tex:5872–5873`). $T(V)$ is the set of $e$ with $\pi(e)\cap V\ne\emptyset$ (`:8565`). A coarse link in $L=T(V)\setminus T(V\setminus\{\text{first layer}\})$ is either a path transverse to $i$ lying in the layer $f$, or a path in direction $i$ whose last link has base coordinate $f$ (its links have contiguous base coordinates, and none lies in $f+1,\dots,g$). In both cases a link of the path has its base point in the layer $f$ and inside $V$; mark it there. The same for $L'$ in the layer $g$. A path in both $L$ and $L'$ would meet $V$ only in $f$ and only in $g$, impossible for $s\ge2$. So the marks of $L$ and $L'$ have base coordinates $f$ and $g$, and a partner step changes a base coordinate by at most one (`main.tex:9460–9462`), so $d\ge s-1$ while $s\le N\le bL/2-2$. The rest is W2's proof. Nothing depends on $b$.

*Collar.* $V''\subset V'$ with $j$ layers removed on each side. With $l(e)\in\pi(e)\cap V''$ for $e\in T''$ and $U=h^{-1}\Theta^l(c,M)$: an unmarked path link outside $V'$ equals $h(x)^{-1}h(y)$; a marked link outside $V'$ belongs to some $e\notin T''$ and equals $h(x)^{-1}c_eh(y)$; a link of $E'_0$ outside $V'$ equals $h(x)^{-1}M_kh(y)$. So $\mathcal F\vee\mathcal G''\subset\sigma(c_{E\setminus T''},h,M_B)$, $B=E'_0\setminus V'$, $h$ independent of $(c,M)$, and the marks of $T''$ have base points in $V''$, at distance at least $j+1$ from the base points of $B$. This is W2's Proposition 3 for any $b$.

### E3. Layer loss, the deficit bound, and the composition

YM-AXP Lemma 2 needs only $E_R\le E_I\le E_J$ and $E_R\le E_{I'}\le E_J$; with $E_X$ the conditional expectation given the coarse links outside $T(X)$ these hold because $T$ is monotone. I rechecked the identity $E_I-E_R=(E_I-E_R)(E_J-E_R)$ and the induction $\Phi_s\ge\Gamma_s\Delta_s$ (base $\Phi_0=0$, $\Gamma_1=1$). The deficit $e_s=s-\Gamma_s$ satisfies $e_s=e_{s-1}+(1-a_s)\Gamma_{s-1}\le e_{s-1}+2(s-1)\varrho_s$ with $\varrho_s\le\xi^{s-1}/(1-\xi)$, so $e_s\le\frac2{1-\xi}\sum_{m\ge1}m\xi^m=\frac{2\xi}{(1-\xi)^3}$. Then $1-\delta(j)\ge(1-2j/(N-2j+1-C_\xi))^4\ge1-8j/(N-2j+1-C_\xi)$.

Composition. With $C_j$ the straight-path map of side $B=2^{K-j}$ and $C_{j-1}=c_j\circ C_j$ of side $2B$ (YM-L1, Proposition 1 (i)), Theorem 114 (`main.tex:8955–8975`) for $(\mu_K,C_{j-1})$ at fine side $N_j=2Bn_{j-1}$ and coarse side $n_{j-1}$ gives $\mathrm S(N_j,n_{j-1};C_F/(1-\bar\eta),1/(1-\bar\rho^{\,2}-\bar\eta))$, because $(N_j/(2Bn_{j-1}))^4=1$. The averaged form is legitimate: in the proof of Theorem 114, (X) enters only through $\sum_{x'}\lVert u_{x'}\rVert^2\le\rho^2\Sigma_0$ (`:8995–9007`), which is the averaged statement for the family $g_{x'}=F-P_{T(x')}F$. YM-L1 Proposition 2 (I rechecked its proof: $\mathbb E_{\mu_K}[f\circ C_j\mid C_{j-1}]=\mathbb E_{\mu_j}[f\mid c_j]\circ C_j$, and Theorem 94 (i) for $C_j$ with $N_j\le B(n_j-3)+1$) multiplies both constants by $\kappa_j=(Bn_j/N_j)^4=(n_j/(2n_{j-1}))^4$. The last step of Theorem 114, $V_y\subset T(by-w)$ for $w\in[0,b)^4$, holds for every $b$: the first link of $\pi(z,\nu)$ has base $bz$ and $b(z_i-y_i)+w_i\in[0,bn-1]$.

### E4. The averaged constant, and a sharper reduction

Write $g=F-P_{T''}F$ and $h=(P_{T''}-P_T)F$, so $F-P_TF=g+h$ with $g\perp h$, and $h$ is $\mathcal G''$-measurable. Since $\mathcal F\subset\mathcal F\vee\mathcal G''$,
$$\lVert\Pi_{\mathcal F}((g+h)\circ c)\rVert^2\le\lVert\Pi_{\mathcal F\vee\mathcal G''}(g\circ c)+h\circ c\rVert^2=\lVert\Pi_{\mathcal F\vee\mathcal G''}(g\circ c)\rVert^2+\lVert h\rVert^2\le\varepsilon_c^2\lVert g\rVert^2+\lVert h\rVert^2,$$
the cross term being $\langle g,h\rangle=0$. Summing over $x'$ with $\sum\lVert h\rVert^2\le\delta\sum\lVert g+h\rVert^2$ gives $\bar\rho^{\,2}\le\varepsilon_c^2+(1-\varepsilon_c^2)\delta$. The angle form exceeds this by $\varepsilon_c\sqrt\delta\,(2\sqrt{(1-\delta)(1-\varepsilon_c^2)}-\varepsilon_c\sqrt\delta)\ge0$ whenever $\varepsilon_c^2+\delta\le1$. With $j=\lceil\log N/(2|\log\xi|)\rceil$, $\varepsilon_c^2\le q^2/N$ and $\delta=O_\xi(\log N/N)$, so $\bar\rho^{\,2}=O_\xi(\log N/N)$. Further $\alpha_N\le q/N$ and $R_N/N^4\to16$, so $\bar\eta=\bar\rho\,(R_NC_F)^{1/2}/N^2=O_\xi(\sqrt{\log N/N})$, the dominant term. All bounds are uniform in the torus and in the boundary values, and uniform in $\beta_W\le\beta_{\max}<\frac29$.

Summability. For a tower of height $K$, $N_j=2^K(n_0+3)-3\cdot2^{K-j+1}\in[2^Kn_0,2^K(n_0+3))$. With $z_j=\bar\rho^{\,2}_{N_j}+\bar\eta_{N_j}\le\frac12$ and $-\log(1-z)\le2z$, $\log\prod_{j\le K}(1-z_j)^{-1}\le2KC_\xi\sqrt{\log(2^K(n_0+3))/(2^Kn_0)}$, bounded in $K$ and tending to zero as $K\to\infty$; also $\le C'_\xi\sqrt{\log n_0/n_0}$ uniformly in $K$. Each $C_{B,j}\ge1$, so every suffix product is at most the full product. $C_{A,j}\le(1+\frac3{2n_0})^4/((1-\bar\eta)(1-\alpha_{N_j}))$.

### E5. (H1) at fixed coupling, and what the result is

At fixed $\beta_W<\frac29$, Theorem 72 (i) (`main.tex:6353–6372`) gives $\mathrm{BP}(n,1-\alpha_n)$ for the Wilson measure on every torus with $L\ge2n+4$ once $\alpha_n<1$, and $\alpha_n$ decreases in $n$. Proposition 130 (i) (`main.tex:10006–10035`; equivalently Theorem 94 (ii)) with $b=2^K$, coarse cube $n_0$ and fine cube $n'=2^K(n_0-1)+1$ gives (H1) for $\mu_0$:
$$\mathrm{BP}_{\mu_0}(n_0,\varpi_0),\qquad\varpi_0\ge(1-\alpha_{n_0-1})\big(1-1/n_0\big)^4,$$
uniformly in $K$ and in $L_0\ge2n_0+4$ (the torus condition $L_K\ge2n'+4$ is in E6 A). So both premises of Theorem 101 hold, and the conclusion $\mathrm{BP}_{\mu_K}(n_K,\min(\varpi_0,1/C_A)/\Gamma)$ follows. But Theorem 72 (i) already gives $\mathrm{BP}_{\mu_K}(n_K,1-\alpha_{n_K})$, a better constant. The section therefore proves no new statement about the Wilson measure. What it proves is that (H2), the split inequality with bounded suffix products, holds for the induced laws $\mu_j$ of a straight-path tower at fixed strong coupling, which the source does not prove (`main.tex:8270–8272`, Remark 97). That is a consistency check of the bootstrap, useful as a model; it does not move toward the tuned tower, whose couplings leave $\beta_W<\frac29$.

### E6. Independent arithmetic

Registered at `f1b33d14` before the program existed; program `Rust/exact-transfer/examples/ym_rtow_tower_check.rs` committed at `9db8aebe` before its first run; output [output.txt](../ledger/evidence/YM-L1t/output.txt). Command, from `Rust/exact-transfer`: `cargo build --release --offline --example ym_rtow_tower_check`, then run the binary (3.6 s, 10 MB, one core at nice 19). Result: 533,162 checks, 0 failures.

- A (exact `u128`): for $n_0\in\{4,10,100,1000,10^5\}$ and $K$ up to 106–119, every hypothesis of Theorems 94, 101, 114 listed in claim 7, the closed forms $n_j=2^j(n_0+3)-3$ and $N_j=2^K(n_0+3)-3\cdot2^{K-j+1}$, $\kappa_j\ge1$, $n_K<2^K(n_0+3)$, the range-zero variant, and the (H1) descent of E5.
- B: $\Gamma_s-(s-C_\xi)\ge0$ for $s\le10^6$ and seven values of $\xi$ up to $0.95$; the minimum margin is positive in all seven.
- D: the rational control of YM-W2r reproduced: $\delta=4.794\times10^{-3}$ from the recursion, below the bound $480/98081$; $\varepsilon_c=1.617\times10^{-2}$; $\bar\rho\le0.08613$; $\bar\rho^{\,2}+\bar\eta\le0.7286$.
- C (floating point, not interval arithmetic): least $n_0$ on a grid of ratio $1.05$ for which every factor is finite for all $K\le120$, angle form: $141$, $413$, $527$, $1330$, $33273$ at $\beta_W=0.05$, $0.1$, $\frac19$, $0.15$, $0.2$ (sharper form of E4: $83$, $266$, $340$, $945$, $28742$). At ten times that $n_0$: $\sup_K\Gamma_1=1.97$, $1.81$, $1.77$, $1.66$, $1.26$, attained at $K=3$, and $\max C_A\le1.57$. At $\beta_W=0.1$, $n_0=5000$, $\Gamma_1(K)$ is $1.45,1.67,1.66,1.31,1.04,1.003$ at $K=1,2,4,8,16,32$ and equals $(5003/5000)^4=1.002402$ at $K=64,120$.

Registered predictions: A, B, D pass (held); least $n_0$ about 140, 410, 520, 1300, 34000 (held within 3%); $\sup_K\Gamma_1<2$ at ten times the least $n_0$, attained at small $K$ (held).

## Conditions under which the claim holds

SU(2) Wilson action on even periodic tori; factor-two straight-path maps (any composite length $B$); fixed $0\le\beta_W\le\beta_{\max}<\frac29$; $n_0\ge n_*(\beta_{\max})$, for example $n_0\ge10\times$ the values of E6 C; $L_0$ even with $L_0\ge2(n_0+3)+4$; constants per level depending on $K$, $n_0$, $\beta_{\max}$ and not on the torus. The source lemmas are used as printed.

## Not done / not checked

- The Kantorovich estimates in the proof of Lemma 117 and the bound $C^0_{ee'}\le\beta_W/4$; the constants $R_N$ and $\alpha_N$ were taken from the source and not rederived (the arithmetic of $R_N$'s series was not redone).
- Sections 1, 3 and 4 of YM-L1r are outside this packet (R-COR applies them); I read section 1's counterexample and agree with it, but did not review section 3's row sums.
- The numbers of E6 C are floating point; only A is exact.
- No statement at $\beta_W\ge\frac29$, no tuned tower, no continuum statement.

## Resume here

Done: every step of YM-L1r section 2, with the three changes above. If the PI wants the fixed-coupling result written as a lemma, use range zero and the sharper reduction of E4, and state (H1) from E5. A tower that could reach the tuning needs a replacement for Lemma 117 beyond $\beta_W=\frac29$ (YM-W3, YM-DS1/DS2) with the same three ingredients: end-layer decay, collar decay, and (D).
