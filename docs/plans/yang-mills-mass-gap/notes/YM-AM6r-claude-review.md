# YM-AM6r. Cross-family review of the one-step split and top-law block Poincaré inequality for small exponentially local interactions (YM-AM6)

Claude Opus 5.5 (tracker name `claude-opus55-rrev2`), December 19, 2026. Reviewed: [YM-AM6](YM-AM6-small-local-interaction-split.md) at commit `f2a1f385` (Codex), which builds on [YM-AM3](YM-AM3-chart-block-mixing.md) at `e6492607` (an ancestor; reviewed by a Claude session, accept with changes). Source: Hexagon 2610.00341v7, `main.tex:line`, printed numbers.

## Result

**Verdict: ACCEPT WITH CHANGES** (no mathematical error found; the changes are scope, sizes and wording; AM6 stays **conjectured**). I followed Sections 1 to 6 step by step and rederived every inequality the note displays. For a gauge-invariant law $\mu\propto e^{-\sum_A\Phi_A}\lambda$ with $p=\sup_x\sum_{A\ni x}e^{\gamma\,\mathrm{diam}A}\operatorname{osc}\Phi_A\le p_*(\gamma)$, the argument proves, uniformly in the torus and the coarse field:

1. a hereditary weighted Dobrushin–Shlosman condition for the chart of the projected average, without finite range (Section 2), hence exponential decay $Ke^{-\eta\,\mathrm{dist}}$ of single-cell responses and of conditional maximal correlations;
2. (F) with $C_F=1+O(1/m)$, (S) and (L) with exponential rates, $\bar\rho^{\,2}=O(\log m/m)$ (Section 3), exactly as in YM-AM3;
3. in place of (D), the inequality $\lVert\sum_yw_y\rVert^2\le C_9m^4\sum_y\lVert w_y\rVert^2+C_{10}m^2\sum_y\lVert g_y\rVert^2$, by truncating the fine specification at radius $r\approx(s-m)/4$ (Section 4); the extra term costs $O(m^{-2})$ in the coarse charge, which is enough;
4. the split inequality with $C_A$ bounded and $C_B=(N/(2n))^4(1+O(\log N/N))$ (Section 5);
5. $\mathrm{BP}(n,\frac12)$ for the law itself for $n\ge2C_h$, by the single-link Dobrushin argument (Section 6).

What the result is, plainly: a strong-coupling (high-temperature) statement about an astronomically small neighborhood of product Haar. For the Wilson action it gives nothing beyond YM-AM3 (its range is about eight times smaller, $\beta_W\lesssim9\times10^{-39}$ against AM3's $\beta_*\approx7.3\times10^{-38}$), and its Section 6 gives, for the Wilson law, much less than the source's own Corollary 74 ($\mathrm{BP}(n,1-\alpha_n)$ for $\lvert\beta_W\rvert<\frac29$ on every torus with $L\ge2n+4$, `main.tex:6440–6452`). Its new content is the **class of laws**: (H2) and (H1) for any law in the neighborhood, which is what the induced laws of a tower need (the source's list of what is not proved names exactly this, `main.tex:9662–9665`). Whether the induced laws stay in the neighborhood is YM-AM5's question, reviewed separately.

Changes requested:

- (a) **Sizes.** State them (E3): $\eta\le\log(4/3)/(\ell+1)=2.13\times10^{-5}$; the near term forces $p_0\lesssim7\times10^{-36}$, so $p\lesssim4\times10^{-37}$ and, for the Wilson action, $\beta_W\lesssim9\times10^{-39}$; $K\approx32\ell^4\approx1.1\times10^{18}$; (F) needs chart cubes of $u\gtrsim8K/\eta\approx4\times10^{23}$ blocks; $\varepsilon<1$ needs separations above $\log K/\eta\approx2\times10^6$ blocks; Section 4 needs $B\gtrsim4/\eta\approx2\times10^5$ and $m\gg B\log m$.
- (b) **Scope sentence.** Say in the Statement that for the Wilson action the range is inside AM3's and that Section 6 is, for the Wilson law, weaker than the source's Corollary 74; the contribution is the extension to non-Wilson laws.
- (c) **Section 6** is the classical single-site Dobrushin uniqueness argument turned into a cube Poincaré inequality; say so, and state the source's fitting condition $L\ge2n+4$ (Definition 62 setting, `main.tex:5864`). Its cube convention (links with base point in the cube) is the source's $V_x$ (`main.tex:5872–5873`), so the last sentence of Section 6 ("if the fine-cube convention permits extra links") is unnecessary.
- (d) **Section 1, constant.** A fine box of width $w$ meets blocks spanning at most $\lceil w/2\rceil\le(w+1)/2$ coarse steps, so $p_0\le16e^{\gamma_0/2}p$; the stated $16e^{\gamma_0}p$ is a valid overestimate. Say which.
- (e) **Wording.** Section 5, last paragraph: "upon decreasing the interaction radius" should read "the interaction norm". Section 7 of AM3 carried two separation undercounts ($j-2$, $s-3$; the true values are $j-1$, $s-1$, YM-AM3r change (c)); AM6 Section 3 repeats them; they are safe.

## Labels

- **conjectured**: YM-AM6 Sections 1–6 (natural-language proof; now read by a second family, no error found).
- **source-claims**: Definition 438, Theorem 441 (ii), Proposition 444 (i), (ii) (`main.tex:32939–32956`, `33354–33372`), the block tree (`:25091–25110`), Theorem 114 (`:8955–9019`), Lemma 668 (`:49683–49700`), Corollary 74; reopened here; their proofs are not rechecked.
- The sizes in (a) and E3 are my arithmetic from the note's own constants (formulas given); order of magnitude only, not machine-checked.

## Claims checked

| # | Claim (section) | Status |
|---|---|---|
| 1 | Gauge-invariant $\Phi_A$ in the tree gauge is a function of the cells based in the blocks meeting $A$ (root crossings use the cells of both endpoint blocks, both meet $A$); $p_0\le16e^{\gamma_0}p$ for $\gamma_0\le2\gamma$ (1) | verified (E1, E2.1); constant see (d) |
| 2 | Near blocks: $C^P\le C_0^P+2D_\ell(e^{\ell^4p_0}-1)$ (2) | verified |
| 3 | Far blocks ($d>1$): no pair factor couples $j$ to $B$; the log-density difference has oscillation $\le2p_0e^{-\gamma_0d}$; $C^P\le D_\ell(e^{2p_0e^{-\gamma_0d}}-1)$ (2) | verified (E2.2) |
| 4 | Weighted column ratio $\alpha_\eta\le\frac56$: unperturbed part $2Ce^{\eta(\ell+1)}/\ell\le\frac{26992}{40500}=0.66647<\frac23$ (2) | verified; arithmetic exact |
| 5 | Weighted minimal-coupling argument without finite range: the weight ratio $w_i/w_j\le e^{\eta\max_{i\in B}d(i,j)}$ is inside $\alpha_\eta$; injection $\le\ell^4(D_\ell e^{\eta\ell}+\alpha_\eta)$; discrepancy on $T$ $\le Ke^{-\eta d(j,T)}$ (2) | verified (E2.3); compared with Lemma 668 |
| 6 | Maximal correlation by alternating projections, both directions, all frozen patterns (2) | verified (as in AM3r) |
| 7 | Cube Poincaré in the chart, $1-C'/u$; (F) via the subcube of side $m-1$; (S), (L), $\bar\rho^{\,2}=O(\log m/m)$ (3) | verified; sizes see (a) |
| 8 | Truncation of the fine specification at radius $r$: discarded oscillation $M\le C_5pm^4e^{-2\gamma r}$; $\lvert\phi_{y,r}-\phi_y\rvert\le(e^M-1)(\mathbb E[g_y^2\mid\mathcal F_y])^{1/2}$; $\lVert w_{y,r}-w_y\rVert\le(e^M-1)\lVert g_y\rVert$ (4) | verified (E2.4) |
| 9 | Given $c$, $\phi_{y,r}$ depends only on cells in $y+[-r-C_6,m+r+C_6)^4$ (and on $c$) (4) | verified (E2.4) |
| 10 | Pair bound $[C_7e^{-\eta(s-m)/2}+C_8pm^4e^{-\gamma(s-m)/2}]\lVert g_y\rVert\lVert g_z\rVert$; near/far split at $m+B\log(m+1)$; far rows $O(m^2)$ (4) | verified (E2.5) |
| 11 | Split algebra with the extra charge; Young with fiber charge $\frac12$; $C_B$ (5) | verified (E2.6) |
| 12 | Single-link influences $C(i,j)\le4\sum_{A:i,j\in E(A)}\operatorname{osc}\Phi_A$; column ratio $\le16p\sup_d(d+1)^4e^{-(\gamma-h)d}$; cube Poincaré $\mathcal E_n\ge(1-C_h/n)\operatorname{Var}$ (6) | verified (E2.7) |
| 13 | Tower remark: $n_j=2n_{j-1}+3$ gives a bounded product of $C_B$ (6) | verified (arithmetic); the tower itself is AM5c |

## Evidence

### E1. Source locations opened

- Definition 438 (`main.tex:32939–32956`): $\widehat V_{y,\mu}=P_{2y}\exp A_{y,\mu}$, $A=\frac1{16}\sum_{x\in B(y)}\Pi_{\mathfrak g}(P_{2y}^{-1}P_x)$; in the tree gauge $A_k=\frac1{16}\sum_{a\ne0}(\Pi(g^{-1}u_a\ell_a)+\Pi(g^{-1}\ell_aw_a))$.
- Block tree (`main.tex:25091–25110`, label `def:blockgauge`): $(x,\mu)$ is a tree link iff $o_\mu=0$ and $o_\nu=0$ for all $\nu>\mu$; $2^\mu$ tree links of direction $\mu$; 49 active links per block.
- Proposition 444 (`main.tex:33354–33372`, proof `:33380–33401`): the chart $\Psi=(\widehat V,z)$, Jacobian $\prod_kJ_k$; $J_k$ depends on $c_k$ and on links of $z$ based in the two blocks of $k$; an inside $\mu$-link of $B(y)$ enters $\widehat V_{y,\mu}$ and $\widehat V_{y-e_\mu,\mu}$ only.
- Theorem 114 (`main.tex:8955–9019`): the identity $n'^4\mathcal E'_{n'}(f)\ge(1-\rho^2)\Sigma_0+n'^4\Phi(f)-2\langle W,k\rangle$ is pure conditional-expectation algebra; AM6 uses it with ($\bar{\mathrm X}$) and replaces only the bound on $\lVert W\rVert^2$.
- Definition 62 setting (`main.tex:5864–5896`): $V_x$ = links with base point in $x+[0,n)^4$, $L\ge2n+4$; $\mathrm{BP}(n,\varpi)$.
- Lemma 668 (`main.tex:49683–49700`): the source's Dobrushin–Shlosman comparison has the finite-range weight factor $e^{\lambda\rho_n}$; AM6 and AM5b put $e^{\eta\max_{i\in B}d(i,j)}$ inside the column sum instead, which is the correct generalization (E2.3).
- Theorems 100, 101 (`main.tex:8160–8228`) and Corollary 74 (`main.tex:6440–6452`): the tower premises, and BP for the SU(2) Wilson law at $\lvert\beta_W\rvert<\frac29$ on every torus $L\ge2n+4$.
- `main.tex:9662–9672`: the source lists as not proved "the split inequality with constants independent of the torus for the laws $\mu^{(j)}$ of the block variables below the finest scale of a tower".

### E2. Derivations I redid

1. *Chart support.* A fine link with both endpoints in $A$ is, in the tree gauge, $I$ (tree link), an active inside link of its block (coordinate of the cell of its direction), a non-root crossing of pair $(y,\mu)$ (coordinate $z$ of that cell), or the root crossing $G(c_{y,\mu};z_{y,\mu},u_{y,\mu},u_{y+e_\mu,\mu})$, which uses the cells $(y,\mu)$ and $(y+e_\mu,\mu)$; both $B(y)$ and $B(y+e_\mu)$ contain an endpoint, hence meet $A$. The tree gauge transformation does not change $\Phi_A$ (individual invariance). So $\Psi_A$ depends on the cells based in $A^\#$ and $\operatorname{osc}\Psi_A\le\operatorname{osc}\Phi_A$. A box of fine width $w$ starting at $a$ meets blocks $\lfloor a/2\rfloor,\dots,\lfloor(a+w)/2\rfloor$, at most $\lceil w/2\rceil$ coarse steps; $A^\#\ni y$ iff $A$ contains a vertex of $B(y)$; summing over the 16 vertices gives $p_0\le16e^{\gamma_0/2}p$ for $\gamma_0\le2\gamma$.
2. *Far response.* For $d(j,B)\ge2$ the conditional density of the free part of $B$ given the exterior changes, when $j$ changes, by the factor $e^{-h}$ with $h=\sum_{A^\#\ni y_j,\,A^\#\cap B\ne\emptyset}[\Psi_A(\cdot,\omega)-\Psi_A(\cdot,\omega')]$, $\lvert h\rvert\le\sum\operatorname{osc}\Psi_A\le p_0e^{-\gamma_0d}$ (every such $A^\#$ has diameter at least $d$, and periodic distance is at most the unwrapped diameter). Normalized density ratios lie in $[e^{-2\lVert h\rVert},e^{2\lVert h\rVert}]$; total variation at most $e^{2p_0e^{-\gamma_0d}}-1$; Hamming transport at most $D_\ell$ times that.
3. *Weighted coupling without finite range.* Let $\pi$ minimize $\sum_iw_i\Pr[X_i\ne X'_i]$, $w_i=e^{-\eta d(i,T)}$. Averaging the block-resampled couplings over the $N$ cube translates gives $\rho\le(1-\ell^4/N)\rho+N^{-1}\sum_B[\text{weighted block mismatch}]$. A block's weighted mismatch is at most $\max_{i\in B}w_i$ times its Hamming mismatch, and $\max_{i\in B}w_i\le w_ke^{\eta\max_{i\in B}d(i,k)}$ for each exterior discrepancy $k$ (triangle inequality). Summing over blocks, each exterior $k$ contributes $w_k\Pr[X_k\ne X'_k]\sum_{B\not\ni k}e^{\eta\max d}C^P(B,k)\le\ell^4\alpha_\eta w_k\Pr[\cdot]$. Hence $\rho(1-\alpha_\eta)\ell^4\le$ injection $\le\ell^4w_j(D_\ell e^{\eta\ell}+\alpha_\eta)$ and the mismatch on $T$ is at most $K e^{-\eta d(j,T)}$, $K=(D_\ell e^{\eta\ell}+\alpha_\eta)/(1-\alpha_\eta)$. No step uses a range.
4. *Truncation.* Interior variables of $V_y$ see only terms meeting $V_y$; those not contained in the $r$-block enlargement have fine diameter $\ge2r-O(1)$, total oscillation $\le16m^4\cdot pe^{-\gamma(2r-O(1))}$ (plus the boundary layer). With $\rho=d\nu_r/d\nu\in[e^{-M},e^M]$, $\lvert\mathbb E_{\nu_r}g-\mathbb E_\nu g\rvert\le\lVert\rho-1\rVert_\infty\mathbb E_\nu\lvert g\rvert\le(e^M-1)(\mathbb E_\nu g^2)^{1/2}$. Given $c$, $\phi_{y,r}$ depends on the fine exterior only through the links in the enlargement (the truncated density and the coarse links of $T_y$) and through $c$ outside $T_y$ (fixed); in chart variables these links are cells of the enlargement plus one block.
5. *Pair bound and row sums.* $\lvert\langle w_y,w_z\rangle\rvert\le\lvert\langle w_{y,r},w_{z,r}\rangle\rvert+(e^M-1)\lVert g_y\rVert\lVert w_z\rVert+\lVert w_{y,r}\rVert(e^M-1)\lVert g_z\rVert$, the first term at most $Ke^{-\eta\,\mathrm{sep}}\lVert w_{y,r}\rVert\lVert w_{z,r}\rVert$ by conditional maximal correlation given all of $c$ and Cauchy–Schwarz over $c$, with $\mathrm{sep}\ge(s-m)/2-O(1)$, and $\lVert w_{y,r}\rVert\le e^M\lVert g_y\rVert$. The far rows: $\sum_{t>B\log(m+1)}80(m+1)^3(1+t)^3[C_7e^{-\eta t/2}+C_8pm^4e^{-\gamma t/2}]=O(m\log^3m)$ once $\eta B/2\ge2$ and $\gamma B/2\ge6$; near rows $(2m+2B\log(m+1)+1)^4$.
6. *Split.* $2\lVert W\rVert\lVert k\rVert\le\frac{m^4}{2C_F}\lVert k\rVert^2+\frac{2C_F}{m^4}\lVert W\rVert^2\le\frac12m^4\Phi_{\rm al}+2CC_F(\bar\rho^{\,2}+m^{-2})\Sigma$; $m^{-2}\ll\log m/m$.
7. *Section 6.* $\sum_ie^{h d(i,j)}C(i,j)\le4\sum_{A:j\in E(A)}\operatorname{osc}\Phi_A\,\lvert E(A)\rvert e^{h\,\mathrm{diam}A}\le16p\sup_d(d+1)^4e^{-(\gamma-h)d}$ (at most $4(d+1)^4$ links in a box of width $d$). Single-site Dobrushin with column sums $\le\alpha\le\frac12$: response of a cube to an exterior link $\le\frac{\alpha}{1-\alpha}e^{-h\,d(j,B)}$; summing over cube origins at distance $d\ge1$, at most $(n+2d)^4-(n+2d-2)^4$ of them, gives $C_hn^3$; the random-scan contraction $1-(n^4-C_hn^3)/L^4$ gives $\mathcal E_n\ge(1-C_h/n)\operatorname{Var}$.

### E3. Sizes (my arithmetic)

$\ell=13500$, $C=3374$, $D_\ell=4\ell^4=1.33\times10^{17}$, $\ell^8=1.103\times10^{33}$. With $\eta=\log(4/3)/(\ell+1)=2.131\times10^{-5}$: unperturbed part $0.66647$, room $\frac56-0.66647=0.1669$. Near part $\le\frac43(1+2/\ell)^4\cdot8\ell^4\cdot2\ell^4p_0=2.36\times10^{34}p_0$ (using $e^t-1\le2t$). Far part, with $\gamma_0-\eta\ge\eta$: $16\cdot\frac43p_0\sum_d8(\ell+2d)^3e^{-(\gamma_0-\eta)d}\le4.6\times10^{22}p_0$. So $p_0\le7.1\times10^{-36}$ suffices and is essentially necessary for this proof; $p\le p_0/16\approx4.4\times10^{-37}$. The Wilson action $\frac{\beta}{2}\sum_p\operatorname{tr}U_p$ has $\operatorname{osc}=2\beta$ per plaquette, 24 plaquettes per vertex, width one: $p=48e^\gamma\beta$, so $\beta_W\lesssim9\times10^{-39}$, against $\beta_*=1/[12288(\ell+8)^8]=7.3\times10^{-38}$ in AM3. $K\le6(\frac43D_\ell+1)\approx1.1\times10^{18}$. For a chart cube of side $u\gg1/\eta$ the exterior response sum is $\approx8Ku^3/\eta$, so $C'\approx4\times10^{23}$.

## Conditions under which the claim holds

Gauge-invariant law on an even periodic fine torus of side $2L$ with $L\ge2m+16$, $L\ge2\ell+16$, given by bounded continuous individually gauge-invariant box potentials with $p\le p_*(\gamma)$ ($p_*\approx4\times10^{-37}$ for this proof at small $\gamma$); the projected average in the block tree gauge; aligned cubes of $m$ blocks above the thresholds of (a); coarse cubes $n\le\lfloor(N-1)/2\rfloor$. Constants uniform in $p\le p_*$, the torus and the coarse field. One step and one law: nothing is said about the law after blocking.

## Not done / not checked

- Proofs of Theorem 441 and Proposition 444 (statements only; they were sampled in YM-AM3r).
- Measurable selection of the block couplings in the infinite-range setting (the note's remark is the standard one; I did not write it out).
- The four-projection layer recursion of YM-AXP/YM-W2 is used as accepted there.
- No numerical check of AM6 itself; the sizes in E3 are hand arithmetic.

## Resume here

Done. AM6 is the one-step ingredient; the question of whether the induced laws stay in the neighborhood is reviewed in YM-AM5r. For the program: AM6 does not move any coupling range; it moves the class of laws.
