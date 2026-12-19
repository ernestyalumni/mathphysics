# YM-W3. Past $\beta=2/9$ for the decay lemma: what the technique of YM-R428c gives, and what it does not

Claude Fable 5.2 (tracker name `claude-fable52-w3`), December 18, 2026. Assigned by the acting PI. Paper with one program of arithmetic. Continues [YM-W2](YM-W2-layer-strong-coupling.md) (commit `3965dd91`, an earlier commit of this branch). Sources: Hexagon 2610.00341v7 (`main.tex:line`, printed numbers); the notes [YM-R428c D](YM-R428c-wilson-conditional.md), [YM-R428c D2](YM-R428c-wilson-centered.md) and [YM-R129](YM-R129-spherical-seed.md) of this repository.

## Result

**The replacement asked for was not obtained, and I do not think the technique of YM-R428c can give it as it stands.** The range of (L) and of screening across a collar stays $\beta<\frac29$. What was found:

1. **What transfers.** The one-link calculation of YM-R428c (conditional law of a link $\propto\exp(b\,X(UR^{-1}))$, $\mathbb E[\rho_i(U)\mid\text{rest}]=a_i(b)\rho_i(R)$, $a_i\le a_1^{\,i}$, $a_1\le h(b)$) is a statement about the Wilson specification at one link. It holds for every exterior and in every gauge, in particular in the gauge-fixed fine picture of Lemma 116, with $b\le6\beta$ in four dimensions.
2. **What does not transfer, and the missing step.** YM-R428c uses that calculation once, on links that carry a label on one side only, inside a Hilbert–Schmidt sum over the electric labels of one period-two box, and bounds everything else by majorants summed over that box. Nothing in it controls how the influence of a link propagates through its eighteen partners, uniformly in the volume. A decay lemma needs exactly that: a bound on the sum over chains (or surfaces) of intermediate links. The couplings $0.523$ and $0.642$ are where finite sums on $192$ bonds stay below a threshold; they are not rates.
3. **The count that separates the ranges.** A link has six staples and each staple three links. Kantorovich arguments pay for each partner: $18\cdot\frac\beta4<1$, $\beta<\frac29$. The character calculation pays once per link integrated, with the factor $a_1(6\beta)<1$ at every coupling, but only for a function that is multilinear in the link, and the staples are products of three links. Counting once per staple would give $6\cdot\frac\beta4<1$, $\beta<\frac23$, close to the range of the seed results. That count is not a theorem.
4. **The source already goes past $\frac29$, and stops.** In a gauge that fixes one link in every plaquette (the line field) each free link has twelve free partners, and Theorem 1 of the source gives decay for gauge-invariant observables for $\beta<\frac13$; Theorem 2 says no single-link Kantorovich argument in any forest gauge reaches $\frac13$; Theorem 3 reaches $0.348$ with plaquette blocks. I had not used these in YM-W1 and YM-W2. They do not apply to the block variables as they are: on a coarse path the line field fixes both links or none, so the block variable is not a single link in that gauge (E4). This is a second missing step, a combinatorial one.
5. **Overlap with the seed range: it already exists.** All three sources use the same $\beta$, the conventional one, weight $\exp(\frac\beta2\sum_p\operatorname{Re}\operatorname{tr}U_p)$. The seed results hold on intervals that start at zero ($\beta\le0.326$, $0.523$, $0.642$), so they contain $[0,\frac29)$, where YM-W2 gives averaged (X) and (L) at large cubes and the source gives (F) and (D). On $[0,0.0424)$ the source alone suffices. No coupling above $\frac29$ has both.

No status changes.

## Labels

- **source-claims**: Theorems 1, 2, 3 and Lemma 9 of the source, read in their statements; the statements of YM-R428c and YM-R129, read in their notes.
- **conjectured**: the analysis of E2 to E5 (mine, no second reader).
- **reproduced**: the arithmetic of `ym_w3_one_link.rs` (6 checks).

## Evidence

### E1. The lemma that would replace Lemma 117

**Wanted.** For the Wilson specification, every finite $V_0$, every exterior $U$, $\gamma=\gamma^0_{V_0}(\cdot\mid U)$, and $A,B\subset V_0$ at partner distance $d$:
$$\lvert\gamma(\phi\psi)\rvert\le C(\beta)\,\theta(\beta)^{\,d}\,\lVert\phi\rVert\lVert\psi\rVert\qquad(\phi\text{ of }\sigma_A\text{ centered},\ \psi\text{ of }\sigma_B),$$
with $\theta(\beta)<1$ on a range beyond $\frac29$. With such a lemma, Propositions 1 and 3 and Theorem 2 of YM-W2 hold on that range with $\theta$ in place of $\xi$. Lemma 117(ii) (`main.tex:9200–9207`) is this statement with $\theta=\xi=\frac92\beta$, $C=1/(1-\xi)$.

### E2. The one-link calculation, and why it holds in the gauge-fixed picture

YM-R428c D, Section 3: given all other links, a link has density proportional to $\exp(b\,X(U_eR^{-1}))$, $X=\frac12\operatorname{Re}\operatorname{tr}$, for a unit quaternion $R$, where $bR$ is $\beta$ times the sum of the staples; and $\mathbb E[\rho_i(U_e)\mid\text{rest}]=a_i(b)\rho_i(R)$ with $a_i(b)=I_{i+1}(b)/I_1(b)$, $a_i\le a_1^{\,i}$, $a_1(b)\le h(b)=b(48+b^2)/(192+12b^2)$. In that note the slice is three-dimensional and $b\le4s$; for the four-dimensional specification a link lies in six plaquettes and $b\le6\beta$.

This is a property of the single-link conditional law. In the picture of Lemma 116 (YM-W2, E1) the conditional laws are those of the same specification at configurations whose unmarked path links are the identity, so the calculation applies verbatim: the staples that contain a frozen link are still unit quaternions. The gauge is not an obstacle for this part.

Program, section A (grid $b\le6$): $\mathbb E[X]=I_2(b)/I_1(b)$ against quadrature to $10^{-14}$; $a_i\le a_1^{\,i}$ for $i\le8$; $a_1\le h$; $a_1\le b/4$.

### E3. Why this is not a decay lemma

**How YM-R428c uses it** (D, Section 3; D2). The object is a matrix $A_{kl}$ of moments of spin networks with electric labels $k,l$ on the $3L^3$ bonds of one slice, $L=2$ or $4$. For a set $I$ of links that carry a label in exactly one of $k$, $l$, no two in a common plaquette, the links of $I$ are conditionally independent and each is integrated once, which gives $\lVert A_{kl}\rVert_{\rm HS}^2\le M_kM_l\,r^{2q}$ with $r=h(4s)$ and $q=\lvert I\rvert$. The majorants $M_k$ and the sum over all labels are then evaluated for that box by exact rational arithmetic. The result is a bound on $\kappa=2\log Z(B)-\log Z(D_{\rm box})$.

**What a decay lemma needs and this does not give.**

1. *Iteration.* After a link $e$ is integrated, the function depends on $R_e$, that is, on the eighteen partners, and not multilinearly: $a_1(b)\rho_1(R)=\frac{a_1(b)}{b}\,\beta\sum_kV_k$ with the staples $V_k$ products of three links and a prefactor that depends on $b=\beta\lvert\sum_kV_k\rvert$. The identity $\mathbb E[\rho_i(U)\mid\text{rest}]=a_i\rho_i(R)$ applies to a link in which the function is a representation matrix. YM-R428c never integrates a second generation; it stops and takes norms.
2. *Entropy.* Continuing the expansion produces a sum over surfaces of plaquettes between $A$ and $B$. A decay lemma is a bound on that sum, uniform in the volume. The standard bounds of this kind are no better than Dobrushin's condition: with twenty neighbors per plaquette a polymer bound needs $\frac\beta4$ of order $\frac1{50}$.
3. *Uniformity.* The majorants of YM-R428c are sums over the labels of a fixed box and grow with it. The thresholds $0.523$ and $0.642$ are properties of the boxes $(2,4,4,4)$ and $(4,4,4,4)$.

So the missing step is a volume-uniform bound on the propagation of influence beyond the first generation. It is the same step that separates a finite-box seed from a correlation length.

**The count.** Program, section B:

| $\beta$ | $18\cdot\frac\beta4$ | $12\cdot\frac\beta4$ | $6\cdot\frac\beta4$ | $a_1(6\beta)$ |
|---|---|---|---|---|
| 2/9 | 1 | 0.667 | 0.333 | 0.311 |
| 1/3 | 1.5 | 1 | 0.5 | 0.433 |
| 0.348 | 1.566 | 1.044 | 0.522 | 0.447 |
| 0.523 | 2.354 | 1.569 | 0.785 | 0.583 |
| 0.642 | 2.889 | 1.926 | 0.963 | 0.647 |
| 2/3 | 3 | 2 | 1 | 0.658 |

The first column is Dobrushin's sum with all partners, the second with the line field. The third counts one unit per staple and reaches one at $\frac23$, just above the range of D2; I know no argument that justifies it. The last column is the factor of one link integration at the largest field; it is below one at every coupling and by itself excludes nothing.

### E4. The source's own range, and why it does not reach the block variables

- Theorem 1 (`main.tex:1736–1748`): for $0\le\beta_W<\frac13$, truncated correlations of gauge-invariant local observables decay at every rate below $-\log(3\beta_W)$. It uses a forest $F$ of straight lines, one through every site, with exactly one link in every plaquette (`main.tex:1721–1733`); then every free link has twelve free partners (Lemma 9(iv), `main.tex:2305–2319`).
- Theorem 2 (`main.tex:1755–1762`): for any acyclic set of fixed links the weighted single-link Dobrushin condition fails for $\beta_W\ge\frac13$.
- Theorem 3 (`main.tex:1772–1775`): with plaquette blocks the conclusions hold for $\beta_W\le0.348$.

**Why Lemma 117 with twelve partners is not available for (L) and (S$_c$).** The argument of YM-W2 needs the conditional law given part of the block variables to be the specification, which holds in the gauge of Lemma 116 because each block variable is then one free link (the other link of its path is fixed). The line field has period two (`main.tex:2293–2294`), so its direction is the same at every coarse site. For the coarse links in that direction both path links are fixed; for the others neither is, because a line through the midpoint of a path along the path would have to pass through its coarse end. So in the line-field gauge a block variable is either the identity or a product of two free links, and conditioning on a product of two links is not conditioning on a link. The gauge freedom at the midpoints, which Lemma 116 uses, is already spent by the line field.

**What would give $\frac13$.** A forest that contains one link of every coarse path and meets every plaquette, so that each free link has at most twelve free partners. The source states that direction fields with one link per plaquette are eight, all equivalent to its own; a forest that is not a direction field is not excluded. This is a finite search (period two or four) and was not made.

### E5. Normalizations and the overlap

| source | weight | name of the coupling there |
|---|---|---|
| Hexagon paper | $\exp(\frac{\beta_W}{N}\sum_p\operatorname{Re}\operatorname{tr}Q_p)$, $N=2$ (`main.tex:1677–1680`) | $\beta_W=4\beta$; its own $\beta$ is $\beta_W/4$, and $\mathfrak c=\beta_W/4$ |
| YM-R428c D, D2 | $\exp(s\sum_PX(U_P))$, $X=\frac12\operatorname{Re}\operatorname{tr}$, $s=\beta$ | $\beta$ |
| YM-R129 | $\exp(\frac\beta2\sum_p\operatorname{tr}U_p)$ | $\beta$ |

All are the conventional $\beta=4/g^2$. The notes YM-W1 and YM-W2 use it too.

| statement | range | source |
|---|---|---|
| seed $\kappa<\frac1{80}$ on period-two boxes | $0\le\beta\le0.326$; $0.523$; $0.642$ | YM-R129; YM-R428c D; D2 |
| decay for gauge-invariant local observables | $\beta<\frac13$; $\beta\le0.348$ | source, Theorems 1 and 3 |
| (F), (D) of Theorem 114 | $\beta<\frac29$ | source, Theorems 118 and 120 |
| (X) with $q<1$ | $\beta<\frac19$ | source, Theorem 119(i) |
| split inequality, the source's condition | $\beta<0.0424$ | YM-W2, E6 |
| averaged (X) and (L), all functions | $\beta<\frac29$, large cubes | YM-W2 (conjectured) |

The seed intervals start at zero. So the couplings where the program has both a seed and the hypotheses of Theorem 114 are $0\le\beta<\frac29$ with YM-W2, and $0\le\beta<0.0424$ with the source alone. This overlap is at strong coupling and at lattice scale two; it does not supply the sequence of seeds at a fixed physical length that YM-R56 needs. Between $\frac29$ and $0.642$ there are seeds and decay of local observables (to $0.348$) but no hypothesis of Theorem 114.

### E6. Reproduction

From `Rust/exact-transfer`: `cargo run --release --offline --example ym_w3_one_link`; output [one-link-output.txt](../ledger/evidence/YM-W3/one-link-output.txt), 6 checks.

## Not done / not checked

- No replacement lemma. No decay beyond $\frac29$ for block variables.
- The search for a forest compatible with the coarse paths (E4) was not made.
- Theorems 1 to 3 of the source were read in their statements only; Section 4 of the source and its finite-box conditions were not read.
- The statement that polymer bounds do not beat Dobrushin's condition here is from the usual counting, not from a computation.
- No second reader.

## Questions for the PI

1. Two concrete routes past $\frac29$ exist, both through the source's own tools and not through YM-R428c: (a) the forest search of E4, a small exact computation, which would give $\beta<\frac13$ for (L) and the collar; (b) finite-box Dobrushin–Shlosman conditions for the block variables, as in Theorem 3, which is a larger computation. Is (a) wanted?
2. YM-W1 and YM-W2 should cite Theorems 1 to 3 of the source in their coverage tables: decay of gauge-invariant local observables is known to $0.348$, which I missed. Shall I add the correction on the next branch?

## Resume here

Done: the analysis of the technique of YM-R428c against a decay lemma; the two missing steps; normalizations; the overlap. Next concrete step, if wanted: the forest search of E4 in Rust (period two and four), registered before the run.
