# YM-DS2br. Cross-family review of the averaged Wilson split from hereditary plaquette blocks (YM-DS2b)

Claude Opus 5.5 (tracker name `claude-opus55-rrev`), December 19, 2026. Reviewed: [YM-DS2b](YM-DS2b-averaged-wilson-extension.md) at commit `9b4ddc42` (Codex), which builds on [YM-DS2](YM-DS2-hereditary-su2-plaquettes.md) at `e55f7c0c` (an ancestor; reviewed by me on the tracker, verdict accept). It continues my review of the fixed-coupling tower of YM-L1r section 2 (packet R-TOW), whose notes are on other branches and whose pins are on the tracker. Source: Hexagon 2610.00341v7, `main.tex:line`. Paper review; no computation was needed beyond what the DS2 review already checked.

## Result

**Verdict: ACCEPT WITH CHANGES** (citations and stated sizes; no mathematical error found). DS2b replaces the single-link decay lemma of the source (Lemma 117, which needs $\xi=\frac92\beta_W<1$) by the Dobrushin–Shlosman comparison for hereditary plaquette blocks, and then reruns, step for step, the arguments for (F) (Theorem 118), (D) (Theorem 120), the end layers and the collar (YM-W2), the layer recursion (YM-AXP) and the split (Theorem 114). I followed each step; each use of the decay lemma needs only the conclusion "conditional maximal correlation $\le\min(1,K_\lambda e^{-\lambda d})$ uniformly in all frozen patterns", which Section 2 of DS2b supplies. So, conditional on YM-DS2 and the source:

- for $0\le\beta_W\le0.24$, any straight-path size $b\ge2$, unit weights: (F) with $C_F=1+O(1/n')$, (D) with $R=O(n'^4)$, $\bar\rho,\bar\eta=O(\sqrt{\log n'/n'})$, the averaged split at large cubes, and the fixed-coupling tower of YM-L1r section 2 with bounded $C_A$ and bounded suffix products of $C_B$; the constants do not depend on $b$;
- for $0\le\beta_W\le0.25$, $b=2$, the G116 gauge with the last-link marking and the printed weights: the same at one level.

This extends my R-TOW conclusion from $\beta_W<\frac29$ to $\beta_W\le0.24$. The remark of my R-TOW review applies again: at fixed coupling, (H1) is supplied by the source's descent (here with the universal cube Poincaré inequality of the Wilson law obtained as in DS2b Section 3 without frozen path links, as Section 6 of the note says), so the tower adds a consistency statement about the induced laws, not a new bound for the Wilson measure.

Changes requested:

- (a) **Citations.** The note cites `82ce3a00` (W2), `9ae3e7da1` (W2r), `bc73f9d2c` (AXP) and `4e5b7d9bc` (L1r), none of which is an ancestor of `9b4ddc42` or on `master`; protocol §5 asks for commits on `master` or earlier on the same branch. Cite them by note name with the pins on the tracker, or rebase onto them.
- (b) **Sizes.** At $\beta_W=0.24$, $\lambda=10^{-3}$: $\kappa_*\le432\beta=103.7$, $D_0=\kappa_*/(1-\alpha)\approx2.1\times10^4$, so (F) needs $n'>18D_0\approx3.7\times10^5$; $K_\lambda=D_\lambda\approx3.5\times10^4$; the layer constant $S_\lambda=2K_\lambda e^{3\lambda/2}/(1-e^{-\lambda})^2\approx7\times10^{10}$, so (L) needs $n'>7\times10^{10}$; and $R/n'^4\to16$ only for $n'\gg80K_\lambda e^{\lambda/2}\cdot6/\lambda^4\approx1.7\times10^{19}$. All finite and allowed; the note should state them, as it rightly says "the constants may be enormous". Any $\lambda$ with $\alpha e^{2\lambda}<1$ (up to about $2.5\times10^{-3}$ at $\alpha=0.995$) may be used; it trades the factors $1/\lambda^2$ and $1/\lambda^4$ against $1/(1-\alpha e^{2\lambda})$. I did not optimize it.
- (c) **End-layer separation with the fixed last-link marking.** For the first layer the lost paths have their last link in that layer; for the last layer, at most one step beyond. The base separation is therefore $s-1$, not $s-3$; "$s-7/2$" in midpoint distance is a safe undercount. Say so, or use $s-3/2$.

## Labels

- **conjectured**: all of YM-DS2b (paper argument; now read by a second family, no error found).
- **source-claims**: Lemma 116, Theorem 118 (first half), the representation of the residuals in the proof of Theorem 120, Lemma 71 (i), Theorem 114, Theorem 94; read at the cited lines.

## Claims checked

| # | Claim (section) | Status |
|---|---|---|
| 1 | Hereditary row bound (1) for $P$ and every $P\cup S$; extension of the weighted G116 bound to all $\beta\le0.25$ by the positive Neumann series | verified (E1) |
| 2 | Boundary injection: $\lvert D\rvert\le6\beta\delta_j$, oscillation of a test $\le8w_{\max}$, $C^{w,P}(B,j)\le24\beta\zeta$, at most 108 responding blocks, $\kappa_*\le432\beta\zeta$ (1) | verified (E1) |
| 3 | Comparison inequality with $r=2$ in midpoint max distance, summation with six blocks per free link, (3) with $D_\lambda=\kappa_*e^{2\lambda}/(1-\theta)$, $K_\lambda=\zeta D_\lambda$ (1) | verified (E2) |
| 4 | Conditional maximal correlation $\le\varepsilon(d)$, both directions, all $L^2$ functions (2) | verified (the argument of Lemma 117 (ii), `main.tex:9227–9245`) |
| 5 | (F): first half of Theorem 118; coupling of the random cube update in the fiber; count $18n'^3-3n'^2$; $a_n=D_0(18/n'-3/n'^2)$; $C_F=1/(1-a_n)$ (3) | verified (E3) |
| 6 | (D): residuals are centered functions of $m_{B(x')}$ under $\varsigma_V$; separation $s-n'-\frac32$; $R$ formula; $R=O(n'^4)$ (4) | verified |
| 7 | End layers, collar, layer recursion with $S_\lambda$, $\delta(j)$, $\bar\rho\le\varepsilon_c+\sqrt\delta$, choice of $j$ (5) | verified; separation see (c) |
| 8 | Split constants and the tower for $\beta\le0.24$; top-law Poincaré by descent (6) | verified, as in the R-TOW review |
| 9 | "No W4F identification is used" | verified: only the universal and G116 bounds enter |

## Evidence

### E1. The two inputs of the comparison

(1) is YM-DS2's hereditary row bound times six, valid for every frozen subset, hence for $P\cup S$. For $\beta<0.25$ with the G116 weights: with the derivative constants frozen at their values for the larger ball, $s$, $C$, $t$ increase with $\beta$; $x=s\sum_kC^k(J-I)^ke_i$ is entrywise increasing in $s$ and $C$, $T_h=w_h+tw_j$ increases in $t$, so $K_{i,j}=\sum_hT_hx_h$, its minimum over $j$, the maximum over truncations, and $\beta K$ all increase; the row at $0.25$ bounds every smaller $\beta$. The boundary injection: a frozen $j$ changes at most the six plaquettes containing it, each by at most $\beta\delta_j$ in the exponent (a real part of a product of unit quaternions changes by at most the change of one factor); a test that is 1-Lipschitz for $\sum_{i\in Q}w_i\delta_i$ has oscillation at most $2\sum_{i\in Q}w_i\le8w_{\max}$; so $\lvert\mathrm{Cov}_t(f,D)\rvert\le(4w_{\max})(6\beta\delta_j)$ along the interpolation of exponents, and $C^{w,P}(B,j)\le24\beta w_{\max}/w_j$. Blocks that respond contain a partner of $j$: at most $18\cdot6=108$, including the six that contain $j$ itself. Hence $\kappa_*\le\frac16\cdot108\cdot24\beta\zeta=432\beta\zeta$.

### E2. The comparison

Minimality of the coupling for $\sum_iu_id_i$ and replacement on $Q=B\cap V$ give $\sum_{i\in Q}u_id_i\le\max_{i\in Q}e^{-\lambda\mathrm{dist}(i,T)}\,\mathbb E\,W_1^{d_w}$, and an influencing link is within midpoint max distance 2 of every link of $Q$ (it shares a plaquette with one of them, and two links of one plaquette are within distance 1), so the maximum is at most $e^{2\lambda}e^{-\lambda\mathrm{dist}(k,T)}$ for each influencing $k$. Every free link lies in exactly six blocks and is in $Q_B$ iff it is in $B$, so summing over blocks gives $6\sum u_id_i\le e^{2\lambda}(6\alpha\sum u_kd_k+6\kappa_*w_je^{-\lambda\mathrm{dist}(j,T)}\delta_j)$, which is (3).

### E3. (F) in the fiber

The first half of Theorem 118's proof (`main.tex:9263–9288`) conditions on all links outside $J(x')=E'_0\cap V'_{x'}$ and needs no single-link condition; its reduction to the operator $\mathcal K=N^{-1}\sum_{x'}\Pi^V_{J(x')}$ on $L^2(\varsigma_V)$ is exact. In the coupling, a discrepancy at $i$ disappears in the $n'^4$ cubes whose $J$ contains $i$; it creates at most $D_0w_i\delta_i$ of weighted mismatch in a cube whose $J$ contains a partner of $i$ ((3) at $\lambda=0$ with everything outside $J$ frozen, which is an allowed pattern: path links fixed, the rest frozen); there are at most $18n'^3-3n'^2$ such cubes (Lemma 71 (i), `main.tex:6320–6345`). This gives the contraction $(1-\kappa_n)$ and the Poincaré inequality in each fiber, uniformly in $V$. For the universal case the fiber specification is "all path links fixed, any further frozen set", which DS2's universal bound covers. For G116 with the last-link marking, the unmarked link of each path is the G116 link (fixed to $I$) and the marked link is frozen at $c$, so the fiber is "G116 plus a frozen set", which the weighted bound covers.

## Conditions under which the claim holds

SU(2) Wilson measure at fixed $0\le\beta_W\le0.24$ (any $b$, unit weights) or $\le0.25$ ($b=2$, G116, last-link marking, the printed weights); YM-DS2 as reviewed; the source statements cited; fine cubes larger than the thresholds of change (b); the fitting conditions of Theorems 94, 101 and 114. No statement for couplings that grow with the cutoff.

## Not done / not checked

- No computation; the constants in change (b) are mine, by hand.
- DS2c–DS2g and the newer exact points on the branch (they claim the W4F dictionary and points above the class ceiling) are not reviewed.
- The source statements are used as printed.

## Resume here

Done. The next review on this line is DS2c (the rooted W4F gauge dictionary), on which any use of the W4F weighted points depends.
