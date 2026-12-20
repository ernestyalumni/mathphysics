# YM-AM3r. Cross-family review of the chart block mixing and one-step split for the projected average (YM-AM3)

Claude Opus 5.5 (tracker name `claude-opus55-rrev`), December 19, 2026. Item 4 of the acting PI's list. Reviewed: [YM-AM3](YM-AM3-chart-block-mixing.md) at commit `e6492607` (Codex), which depends on [YM-AM2](YM-AM2-haar-base-case.md) at `a06fdea1` (an ancestor). Source: Hexagon 2610.00341v7, `main.tex:line` with printed numbers. AM4, AM5 and AM6, which build on AM3, are not reviewed here.

## Result

**Verdict: ACCEPT WITH CHANGES** (wording only; no mathematical error found). I followed Sections 1–8 step by step, against the source's Definition 438, Theorem 441 and Proposition 444, and checked the two source inputs every constant rests on by sampling. The argument proves, as a conjectured paper result, what the note states: for $0\le\beta_W\le\beta_*=1/[12288(\ell+8)^8]$, $\ell=13500$, the projected average satisfies (F), (D), (S), (L) and the split inequality with $C_A$ bounded and $C_B=(N/(2n))^4(1+O(\log N/N))$, uniformly in the torus and the coarse field, for astronomically large cubes.

The decisive points, each checked:

1. **Chart at $\beta_W=0$** (Section 1). By Proposition 444 (i), (ii) (`main.tex:33354–33372`) the law in chart coordinates is product Haar times $\prod_kJ_k^{-1}$, and $J_{(y,\mu)}$ depends on $c_{y,\mu}$, the seven non-path crossings of the pair, the inside $\mu$-links of $B(y)$ and those of $B(y+e_\mu)$ (the $u,w$ of Theorem 441). With the cell $X_{y,\mu}=(u_{y,\mu},z_{y,\mu},c_{y,\mu})$ this is a nearest-neighbor pair factor along each $\mu$-line, and the cells of different directions do not interact. The count $28+17=45$ non-path links per block matches the source. $J^{-1}\in[512/3375,512]$ is Theorem 441 (ii).
2. **Bridge coupling** (Section 2). The left-to-right transition kernel is $\propto J^{-1}(x,y)H(y)$, minorized by $\theta=a/b=1/3375$ times a law independent of $x$; Doeblin coupling gives mismatch $(1-\theta)^r$ at depth $r$ and total $C=(1-\theta)/\theta=3374$. Partially frozen cells keep the bounds; fully frozen cells cut lines.
3. **Hereditary cube condition** (Section 3): $2C/\ell+8(\ell+8)^4(e^{\beta M}-1)\le6748/13500+\frac14=0.749852<\frac34$, with $96(\ell+4)^4$ plaquettes in range, oscillation $\le192(\ell+8)^4$, Hamming diameter $4\ell^4$, at most $(\ell+8)^4$ responding cubes.
4. **Exponential comparison and maximal correlation** (Section 4): the Dobrushin–Shlosman comparison with weights $e^{-\lambda\,\mathrm{dist}}$, $r=\ell+8$, $\alpha e^{\lambda r}=\frac34\sqrt{4/3}<1$, $K_*=4(\ell+8)^4$; the alternating-projection argument in the Hamming metric (every bounded function is Hamming-Lipschitz with constant $2\lVert h\rVert_\infty$, so density is immediate).
5. **(F)** (Section 5): the fine exterior of an aligned cube, together with $c$, is measurable with respect to $c$, the tree gauge variables and the chart cells outside the subcube $y+(1,1,1,1)+[0,m-1)^4$: a root crossing based just outside on the low side depends on the inside links of the first block layer, which is exactly why that layer is removed, and resampling the subcube moves only links based in $V_y$ (E2).
6. **(D), (S), (L)** (Sections 6, 7) and **the split** (Section 8): supports, separations, shell counts, the four-projection recursion with $\Gamma_s\ge s-C_1$, the Young charge $2|\langle W,k\rangle|\le\frac12m^4\Phi_{\rm al}+2R_mC_F\bar\rho^{\,2}\Sigma/m^4$, $C_A=2C_F$, and the all-origin comparison $\mathcal E'_N\ge(2m/N)^4\mathcal E_{\rm al}$, $m=\lfloor(N-1)/2\rfloor$.

Changes requested (wording):

- (a) Section 6 says "$\phi_y$ is a function of chart cells based in the expanded cube $y+[-3,m+3)^4$". It is a function of those cells **and of every coarse coordinate $c$** (through $g_y$, which depends on $c$ outside $T_y$). The argument conditions on all of $c$, so the proof is unaffected; the sentence should say so.
- (b) State the sizes: (F) needs $u>K_0C_4=16(\ell+8)^4\cdot6560\approx3.5\times10^{21}$ blocks, and $\varepsilon(d)<1$ needs $d\gtrsim4\times10^6$ blocks ($\lambda=\log(4/3)/(2r)\approx1.06\times10^{-5}$). These are allowed, but a reader of the abstract should see them.
- (c) Section 7: the two end-layer sets are separated by $s-1$ block steps (transverse links in the layer and incoming links based one layer below on one side; links based in the last layer on the other); "$s-3$" is a safe undercount. Say which.
- (d) Section 1: in direction 3 every inside link is a tree link, so $u_{y,3}=\emptyset$ and those cells are independent at $\beta_W=0$ (as YM-AM2 says). Harmless; worth one sentence since Section 2 speaks of chains in every direction.

## Labels

- **conjectured**: YM-AM3 Sections 1–8 (natural-language proof; now read by a second family, no error found).
- **source-claims**: Theorem 441 (i), (ii) and Proposition 444 (i), (ii) (`main.tex:33059–33090`, `33354–33372`); the tree gauge (Definition, `:25091–25108`). Proofs not rechecked; the statements used were sampled (E3).
- **reproduced**: the exact arithmetic of Section 3 and the bound $(u+8)^4-u^4\le6560u^3$ (E3 D).

## Claims checked

| # | Claim (section) | Status |
|---|---|---|
| 1 | Chart cells, pair factors along lines, $J^{-1}\in[a,b]$ (1) | checked against the source (E1); bounds sampled (E3 A) |
| 2 | Plaquette factors depend on cells at base distance $\le2$; two cells sharing a factor at distance $\le4$ (1) | checked against Prop 444 (ii) and its proof (`:33398–33401`) |
| 3 | Doeblin bridge coupling, $C=3374$, frozen cells (2) | verified |
| 4 | $\beta=0$ count $2C\ell^3$; comparison $C_\beta\le C_0+8\ell^4(e^{\beta M}-1)$; $\beta_*$; $<3/4$ (3) | verified; arithmetic exact (E3 D) |
| 5 | Weighted DS comparison, $\varepsilon(d)$, $K_0$; maximal correlation both directions (4) | verified |
| 6 | Random-scan contraction $1-(u^4-K_0C_4u^3)/L^4$ and the cube Poincaré inequality; exterior measurability; $C_F=1+O(1/m)$ (5) | verified (E2) |
| 7 | Supports $y+[-3,m+3)^4$ given $c$, separation $s-m-5$, $R_m=O(m^4)$ (6) | verified with change (a) |
| 8 | Collar screening $\varepsilon(j-2)$; layer recursion and loss $8j/(m-2j+1-C_1)$; $\bar\rho^{\,2}=O(\log m/m)$ (7) | verified; separation see (c) |
| 9 | Aligned Theorem 114 algebra, Young charge, $C_A=2C_F$, $C_B$; all-origin comparison (8) | verified |
| 10 | Theorem 441 (i): $\lVert A(g)-A(g')\rVert\le\frac78\delta(g,g')$; unique fiber point | sampled (E3 B, C) |

## Evidence

### E1. The chart, from the source

Definition 438 (`main.tex:32939–32946`) and the display after it (`:32948–32956`): for the pair $k=(y,\mu)$ in the tree gauge, $A_k=\frac1{16}\sum_{a\ne0}(\Pi_{\mathfrak g}(g^{-1}u_a\ell_a)+\Pi_{\mathfrak g}(g^{-1}\ell_aw_a))$, $\widehat V_k=g\exp A_k$, with $g$ the path (root) crossing, $\ell_a$ the seven other crossings, $u_a$ the inside $\mu$-links of $B(y)$ and $w_a$ those of $B(y+e_\mu)$ (tree links among them are $I$). Proposition 444 (i): $\Psi(U)=(\widehat V(U),z)$ is a diffeomorphism with Jacobian $\prod_kJ_k$; (ii): the law given $\widehat V=c$ is the image of $Z(c)^{-1}e^{-\beta_WS(\Gamma(c,z))}\prod_kJ_k^{-1}dz$; "the factor of a plaquette depends on $c$ and on links of $z$ based in blocks at $\ell^\infty$ distance at most two from the block of its base point, and $J_k$ on $c_k$ and on links of $z$ based in the two blocks of $k$". The proof (`:33380–33392`) confirms that an inside $\mu$-link of $B(y)$ enters only $\widehat V_{y,\mu}$ and $\widehat V_{y-e_\mu,\mu}$. Hence the cell structure and the pair factors of YM-AM3 Section 1. The tree-gauge variables are independent Haar and drop out of gauge-invariant quantities (`:33394`).

### E2. The exterior of an aligned cube

$V_y$ is the union of the blocks $y+[0,m)^4$. A fine link with base point outside $V_y$ is: a tree link ($h$ only); an active inside link of an outside block (a $u$-coordinate of an outside cell); a non-root crossing of an outside cell ($z$-coordinate); or the root crossing $G(c_{y',\nu};z_{y',\nu},u_{y',\nu},u_{y'+e_\nu,\nu})$ of an outside cell, where $y'+e_\nu$ may lie in the first block layer of the cube on the low side. So $\mathcal F_y\vee\sigma(c)\subset\sigma(c,h,\text{cells based outside }y+(1,1,1,1)+[0,m-1)^4)$. Conversely, moving the cells of the subcube moves only their own links, the root crossings of their own cells and of the cells one step below in each direction, all based in $V_y$. Nested conditioning then gives Section 5's inequality. The same bookkeeping gives the screened sets of Section 7: the inner touched cells occupy $[j-1,m-j)$ per coordinate, the exterior-relevant cells lie outside $[0,m)$ or in the layer $0$, so the separation is $j-1\ge j-2$.

### E3. Sampled check of the source inputs, and exact arithmetic

Registration `0ac07d2b` and program `Rust/exact-transfer/examples/ym_am3r_projavg_check.rs` at `a4b43b7a`, both before the run; output [output.txt](../ledger/evidence/YM-AM3r/output.txt) (12 s, one core). SU(2) as unit quaternions, $\Pi_{\mathfrak g}=\operatorname{Im}$, $J$ by central differences in the left-trivialized frame.

- A: over $10^6$ Haar-random configurations $J\in[0.12196,3.33802]$; a hill climb (2000 runs of 400 steps) reaches $0.0023804$ and $6.5156$; at the configurations with all fourteen relative paths $I$ and $-I$, $J=0.001953125001$ and $6.5917968737$, the bounds $1/512$ and $3375/512$ of Theorem 441 (ii). No value outside.
- B: $\lVert A(g)-A(g')\rVert/\delta(g,g')$ at most $0.574$ over $10^6$ random pairs, $0.592$ over nearby pairs, and $0.874999999$ at the all-$I$ configuration: the constant $\frac78$ is attained and not exceeded.
- C: 1000 targets $c$, 20 starts each: the iteration $g\mapsto c\exp(-A(g))$ converges to one point (spread $3\times10^{-16}$) with $\widehat V(g^*)=c$ to $4\times10^{-16}$.
- D (exact integers): $\theta=1/3375$, $C=3374$, $\ell=13500$, $4C<\ell$ (so $2C/\ell+\frac14<\frac34$), $12288=64\cdot192$, $(u+8)^4-u^4\le6560u^3$ for $1\le u\le10^6$ (and for all $u\ge1$ by $32+384+2048+4096=6560$).

Registered predictions held. Sampling is evidence for the source statements, not a proof of them.

## Conditions under which the claim holds

SU(2) Wilson measure on even periodic tori of side $2L$ with $L\ge2m+16$ (and $L\ge2\ell+16$); the projected average in the block tree gauge; $0\le\beta_W\le\beta_*$; aligned fine cubes of $m$ blocks, $m$ above the thresholds of change (b); coarse cubes $n\le m$; Theorem 441 and Proposition 444 of the source as printed. One step only: nothing about the induced law after blocking, a running coupling, or the continuum, as the note says.

## Not done / not checked

- The proofs of Theorem 441 and Proposition 444 (only their statements, sampled).
- YM-AM2 beyond its Theorem 1 as used here (its Theorem 2, which Codex's review found false at shared crossing endpoints, is not used by AM3, as AM3 states; I confirmed that no step above uses it).
- Measurable selection of optimal couplings with the discrete metric (the cost is lower semicontinuous; approximate minimizers suffice, as the note says).
- AM4, AM5, AM6.

## Resume here

Done. AM4–AM6 depend on AM3 and are the next reviews; the point to watch there is whether the hereditary cube condition survives for the induced (non-Wilson) interactions, since Section 3 uses only the bounded oscillation of a local action and the $\beta=0$ chain.
