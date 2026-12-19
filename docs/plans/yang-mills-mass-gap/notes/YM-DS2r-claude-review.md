# YM-DS2r. Cross-family review of the hereditary SU(2) plaquette bounds (YM-DS2)

Claude Opus 5.5 (tracker name `claude-opus55-rrev`), December 19, 2026. Assigned by the acting PI. Reviewed: [YM-DS2](YM-DS2-hereditary-su2-plaquettes.md) at commit `e55f7c0c` (Codex), with its registration `819b72a0`, script `bound.py` (frozen at `e79cfaeb`) and output (`dd78512f`) in `ledger/evidence/YM-DS2/`. Source: Hexagon 2610.00341v7, `main.tex:line` with printed numbers. Only the note at that commit is reviewed; the later notes on the same branch (DS2b to DS2g and the newer exact points) are not.

## Result

**Verdict: ACCEPT** (no change required; three clarifications suggested). I followed every step of the analytic elimination and found no error; an independent program reproduces every number of the note.

1. **The generalization of the source's block lemma is correct.** The source proves its plaquette-triple bound (Theorem 3, through Lemmas 13 *tilt*, 14 *onesite* and 15 *blockK*, `main.tex:2660–2788`) for three active links in the line field. DS2 eliminates one site $j$ of an $m$-link block ($m\le4$), leaving $m-1$ sites coupled pairwise only through $g(R\,b_jL+\beta\bar x)$; each remaining site has exactly the one-site form of the source, every pair has coupling at most $C$, and the complete-graph system $(I-C(J-I))d\le s\varepsilon e_i$ has the nonnegative inverse displayed. Formula (1), $K_{i,j}=\frac s{1+C}[T_i+d\sum_{h\ne j}T_h]$, follows, and reduces to the source's $K=(1+\beta)s/(1-C)$ at $m=3$ with unit weights.
2. **Universal point.** With unit weights the row is at most $15\beta s(1+t)/(1-2C)$ in every fixed-link gauge (18 distinct partners, five plaquettes without $k$ each, divided by six), and at $\beta_W=6/25$ it is $0.9945863<1$, nondecreasing in $\beta$ with fixed constants, so the hereditary plaquette condition holds on $[0,0.24]$, past the single-link endpoint $\frac29$.
3. **Constants.** The bounds $\lambda_*\ge0.19$, $M\le0.1$ on $\lvert c\rvert\le1.44$ and $A\le0.285$ on $\lvert c\rvert\le1.2$ hold: Bessel series give $0.19690$, $0.06018$, $0.28348$. The source's bound formulas are on the safe side at all five radii checked.
4. **Period-two rows.** Recomputed by a linear solve (not the closed form), on a side-eight lattice: every reported worst row agrees to $8\times10^{-12}$ relative, every pass/fail agrees, and the geometry counts (60 classes and 3792 incidences for G116; 49, the YM-W4 histogram and 2604 for W4F) agree. G116 at $\beta_W=0.25$ (weighted, 0.988455) and W4F at $0.31$ (weighted, 0.989401) pass; W4F at $0.315$ fails, as the note says.

Clarifications suggested (not required): (a) say that the "Unit-weight upper" and "Rounded-Perron upper" columns are worst rows, and that in G116 the worst class is one of an orbit of tied classes under permutations of the axes (E4); (b) in Section 1, the phrase "No assumption of compatible, independently optimizable external fields is used for a *lower* bound" is unclear; the point is that the fields are enlarged to their balls, which can only raise the upper bound; (c) the label of the note should read "conjectured" for Sections 2–4 (natural-language proof), "reproduced"/"verified" for the arithmetic.

What the result is not: a statement about (F), (D) or the averaged split; the W4F gauge dictionary (Lemma 116 for a forest) and the frozen-set closure for YM-DS1 Corollary 2 are still open; W4F does not pass the class ceiling $49/155$ with these weights. All of this the note says itself.

## Labels

- **conjectured**: Sections 2–4 of YM-DS2 (a paper extension of the source's Lemmas *onesite* and *blockK*; now read by a second family).
- **verified** (pending the PI): the arithmetic of Sections 4–5 (`bound.py` and my program agree).
- **source-claims**: the sharp quarter (Theorem 682, `main.tex:50473–50480`), the vMF Poincaré inequality (Lemma 679, `:50353–50357`), the moment bounds (Lemma 680, `:50378–50389`), Lemma 16 *vmfconst* (`:2792–2870`). Their numerical consequences at the radii used were checked against Bessel series (E3); their proofs were not rechecked.

## Claims checked

| # | Claim | Status |
|---|---|---|
| 1 | Conditional law $\propto\exp[\sum\langle b_i,y_i\rangle+\beta\,\mathrm{Re}(y_1\cdots y_m)]$, $\lvert b_i\rvert\le5\beta$, $\lvert b_i-b'_i\rvert\le\beta a_i\delta$ | verified (E1) |
| 2 | Source constants rewritten in $\beta_W$ units: $\omega=\beta^2(\tau-\lambda_*)/2$, $C=\beta sA+\frac53\beta^3Me^\omega$, $t=\beta/4$ | verified (E1) |
| 3 | One-site form of each remaining coordinate after eliminating $j$, with $\lvert c_0\rvert=\lvert b_j\rvert$, and the equal-norm change $\lvert c_0-c'_0\rvert\le\lvert b_j\rvert\eta$ | verified (E2) |
| 4 | Recursion $d_h\le s\varepsilon1_{h=i}+C\sum_{l\ne h,j}d_l$ and the inverse $(1+C)^{-1}[I+\frac C{1-(m-2)C}J]$ | verified; inverse also checked numerically (E5 D) |
| 5 | Formula (1) and its expanded form used in `bound.py` | verified by an independent computation (relative gap $6\times10^{-16}$) |
| 6 | Universal count 90 and $\alpha=15\beta s(1+t)/(1-2C)$; $\alpha(6/25)=0.994586297746$ | verified by an independent computation |
| 7 | $\lambda_*>0.19$, $M<0.1$ at $1.44$; $A<0.285$ at $1.2$ | verified by Bessel series (E3) |
| 8 | Period-two table (seven points, unit and weighted) | verified by an independent computation; worst class tied in G116 (E4) |
| 9 | Monotonicity in $\beta$ for the universal bound | verified (fixed constants, each factor nondecreasing) |

No error found.

## Evidence

### E1. The block law and the constants

For $Q=B\setminus P$ the plaquettes meeting $Q$ are $p$ and the five other plaquettes of each active link; two links share at most one plaquette, so these contribute single-site terms $\beta\langle y_i,\bar s\rangle$, giving $\lvert b_i\rvert\le5\beta$. The frozen and fixed links of $p$ enter only $\mathrm{Re}$ of the plaquette product; absorbing them by right or left multiplication of active variables (and inverting reversed links) is a Haar-preserving chordal isometry that depends only on $p$'s frozen values, and $k\notin p$. A change of $k$ moves one staple of each active partner of $k$ by an isometric image, hence $\lvert b_i-b'_i\rvert\le\beta\delta(k,k')$. In the source's units ($\beta_s=\beta_W/4$, exponent $4\beta_s$ per plaquette, `main.tex:2629–2639`): $8\beta_s^2=\beta_W^2/2$, $4\beta_s=\beta_W$, $\frac{320}3\beta_s^3=\frac53\beta_W^3$, and the sharp-quarter factor of the eliminated site is $4\beta_s\cdot\frac14=\beta_W/4=t$.

### E2. The elimination

With $P$ the cyclic product after $j$, $\mathrm{Re}(y_1\cdots y_m)=\langle y_j,\bar P\rangle$, so $y_j\sim\nu_{b_j+\beta\bar P}$ and the marginal of the rest has log-density $\sum_{h\ne j}\langle b_h,y_h\rangle+g(b_j+\beta\bar P)$. For a remaining $x=y_h$, $P=LxR$ and $\lvert b_j+\beta\bar R\bar x\bar L\rvert=\lvert Rb_jL+\beta\bar x\rvert$, so by radiality the conditional law of $x$ is $\propto e^{\langle x,b_h\rangle+g(c_0+\beta\bar x)}$ with $c_0=Rb_jL$: the source's Lemma *onesite* (`main.tex:2683–2735`) with $\lvert a\rvert,\lvert c_0\rvert\le5\beta$. Changing another remaining coordinate by $\eta$ changes $L$ or $R$ by $\eta$ and $c_0$ by at most $\lvert b_j\rvert\eta$ at fixed norm, so *onesite* (ii) with $2\rho\varphi'(\rho^2)=A(\rho)\le A$ gives the coupling $C$. Replacing one coordinate of a coupling that minimizes $\sum_ld_l$ by an optimal coupling of its two conditional laws keeps a coupling of the two marginals (Gibbs step on each side) and gives the recursion; $C(J-I)$ is nonnegative with spectral radius $(m-2)C<1$, so the Neumann series gives the bound. The eliminated site, coupled conditionally, costs at most $t\sum_{h\ne j}d_h$ by the sharp quarter (all fields, `main.tex:50473–50480`). I also rechecked the source's Lemma *tilt* ($\delta+\delta^2=(e^\omega-1)e^\omega$) and the assembly $s=\frac14+(e^\omega-1)e^\omega\sqrt{\tau/3}$ in *onesite* (i).

### E3. Bessel-series check of the constants

Program `Rust/exact-transfer/examples/ym_ds2r_su2_check.rs` (registration `31084a54`, program `3e889b7d`, both before the run), part A: $A=I_2/I_1$ by power series; $A'$ and $A''$ from the Riccati identities, which agree with centered differences to $10^{-10}$. Minimum Hessian eigenvalue $\min(A/\kappa,A')$, $\lvert\nabla g\rvert=A$, $\lVert D^3g\rVert=\max(\lvert A''\rvert,\frac23\lvert P\rvert)$ over a grid of 2000 radii:

| ball | $\lambda_{\min}$ series / bound | $A(5\beta)$ series / bound | $\lVert D^3g\rVert$ series / bound |
|---|---|---|---|
| $\beta=0.24$ | 0.196905 / 0.196075 | 0.283478 / 0.283614 | 0.060177 / 0.094904 |
| $0.25$ | 0.193277 / 0.192312 | 0.293955 / 0.294118 | 0.060725 / 0.096775 |
| $0.30$ | 0.174881 / 0.173020 | 0.344144 / 0.344503 | 0.061512 / 0.103712 |
| $0.31$ | 0.171206 / 0.169119 | 0.353732 / 0.354143 | 0.061512 / 0.104656 |
| $0.315$ | 0.169375 / 0.167168 | 0.358468 / 0.358908 | 0.061512 / 0.105077 |

With the series constants and the exact exponential, $\alpha(6/25)=0.99226$ against $0.99459$ with the note's rounded constants (part B). The grid is a check, not an enclosure.

### E4. Period-two rows

Part C: side-eight lattice, the printed integer weights, every plaquette $p\not\ni k$ with a free partner of $k$, every $Q\subseteq B_p$, $K_{i,j}$ from a $3\times3$ (or smaller) linear solve, minimized over $j$, maximized over $Q$, summed and divided by $6w_k$. Output [output.txt](../ledger/evidence/YM-DS2r/output.txt) (2.6 s): all ten values agree with the reviewed output to $\le8.2\times10^{-12}$ relative (the reviewed rows are rounded up per block at $10^{-12}$; mine are not rounded), and all pass/fail labels agree. Three registered checks failed on the label of the worst class, all in G116; addendum A (`bc133697`, committed before the program was changed at `f76ca93c`) checked that these are exact ties: my ratio at the reviewed class equals my maximum to $\le9\times10^{-16}$, and in each case the two classes are related by a permutation of the axes, under which G116 is invariant ([output-addendum.txt](../ledger/evidence/YM-DS2r/output-addendum.txt)). Part D: formula (1) and the expanded form of `bound.py` agree with the linear solve to $6.4\times10^{-16}$ relative on 2000 random points.

Registered predictions: A held for $\lambda_{\min}$ in sign but not in size (I predicted about $0.21$; it is $0.197$) and for $D^3$ ($0.060$, inside $0.06$–$0.09$); $A(1.2)=0.283$, not $0.27$ as I predicted. B, C (values), D held. C (class labels) failed for the reason above.

### E5. Reading of `bound.py`

The square-root enclosures are outward in the right direction for each use ($u$ from above, so $(8-u)/u^2$ from below since it decreases in $u\in[4,8]$; $A$ from above; $G$ with the upper $v$ in the numerator and the lower $v$ in the denominator); $e^\omega\le1+\omega+\omega^2$ for $0\le\omega\le1$; $\sqrt{1/12}\le289/1000$; integer coefficients over a common denominator; exact `Fraction` comparisons; per-block upward rounding at $10^{-12}$; division by $6w_k$ exact. The stencil is the side-four torus with the same locality argument as in the review of YM-DS1r (relevant offsets within $[-2,2]$), and side eight gives the same rows.

## Conditions under which the claim holds

SU(2) Wilson specification at conventional $\beta_W\ge0$, any set of links fixed to given values, any further frozen subset, plaquette blocks with unit block weights, the chordal metric. Universal: $\beta_W\le0.24$, unit link weights. G116 at $\beta_W=0.25$ and W4F at $\beta_W=0.31$: those periodic patterns with the printed link weights. The DS condition is the input of YM-DS1 Proposition 1 (conjectured); nothing about the block-variable laws follows without the dictionary and the frozen-set closure.

## Not done / not checked

- The proofs of the sharp quarter, the vMF Poincaré inequality and the moment bounds of the source.
- The measurable selection of couplings (as in the source).
- The later notes on the branch (DS2b–DS2g, the averaged-split extension and the newer exact points), which carry the larger claims.

## Resume here

Done for `e55f7c0c`. The natural next review is DS2b (the averaged-split extension to $\beta_W\le0.24$), which would extend the fixed-coupling tower of YM-L1t from $\frac29$; its inputs (F), (D), end-layer and collar decay must be re-derived from the hereditary comparison, not from Lemma 117.
