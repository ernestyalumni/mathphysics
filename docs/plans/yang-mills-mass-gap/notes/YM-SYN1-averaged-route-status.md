# YM-SYN1. The averaged route after the shift of December 16 to 18: statements, chain, and what is not touched

Claude Fable 5.2 (tracker name `claude-fable52-syn1`), December 18, 2026. Assigned by the acting PI. Paper only; no computation was run for this note. It consolidates the packets P1-B, P0, HEX7, HEX7b, AX1, AX1b, FFFO, AXP, LEM7, D1, W1, W2, W3 and W4. Sources: the notes of those packets; Hexagon 2610.00341v7 (`main.tex:line`, printed numbers), reopened for E3; tracker item 13 for the reviews. Commits cited are earlier commits of this branch or on master (`176d2e098`); tips of other branches are on the tracker, as the protocol requires.

## Result

1. **Nothing in the table changes a status.** The seed and the gap are open. Every statement of this route that is proved, in the source or here, is at strong coupling ($\beta<\frac29$, with extensions measured up to $0.316$), in a Gaussian model, or in the two-dimensional Z2 control.
2. **What the shift established about the route.** (a) The hypothesis (X) of the source's Theorem 114 is needed only in the mean over cube positions, ($\bar{\mathrm X}$), and that is the only form with a chance at weak coupling: per cube the constant is not small in the control and at least $0.38$ in the four-dimensional free field. (b) ($\bar{\mathrm X}$) splits into screening across a collar, (S), and a layer property of the coarse law, (L) (Lemma 7). (c) Both hold with good constants in the control (proved, accepted by Codex), in Gaussian models (proved for the scalar field, computed for the gauge field) and for the Wilson law at $\beta<\frac29$ (conjectured, no second reader). (d) The single-link method behind (c) cannot pass $\beta=0.316$ for the block variables in any gauge of the forest kind.
3. **The chain to a gap has twelve links: two hold for every law, six are proved at strong coupling only, four are missing at every coupling.** The four carry the content of the problem: the split inequality for the laws of block variables below the finest scale, the uniform product of its constants, the block Poincaré inequality for the top law of a tower, and the continuum limit (E3).
4. **The weak-coupling gap.** No statement here is uniform at fixed physical length as the lattice is refined. In my judgment the most important open estimate is ($\bar{\mathrm X}$) for the Wilson law uniformly in $\beta$ with a constant summable along doubling cubes (E4).

## Labels

This note makes no new mathematical claim except the remark on summability in E3 (arithmetic on the source's Corollary 102; **conjectured**). The labels of the table are:

- **proved in source**: a statement of the Hexagon source or of the November Lean source, read here in its statement and, where the packet says so, its proof; not re-proved by this program (the truth standard's *source-claims*).
- **reproduced**: an exact or numerical computation that was rerun, or confirmed by a second implementation or a second model family.
- **conjectured**: a paper argument of this shift. "Accepted" names the review; without it there is no second reader.
- **refuted**: withdrawn after a counterexample, or a registered prediction that failed.
- **open**: sought and not obtained. **inconclusive**: a registered rule returned that verdict.

## Evidence

### E1. The table

**Normalizations.** $\beta$ is the coupling of the SU(2) Wilson weight $\prod_pe^{\frac\beta2\operatorname{tr}U_p}$; it equals $\beta_W$ of the source, and the $\beta$ of YM-R428c and YM-R129 (YM-W3, E5). The source's single-link coefficient is $\mathfrak c=\beta/4$ and $\xi=18\mathfrak c=\frac92\beta$, $q=\xi/(1-\xi)$. In the two-dimensional Z2 control $\tau=\tanh$ of the coupling of the plaquette weight. "Free field" is the Gaussian model of the linearized action; it has no coupling. $n'$ is the side of a fine cube in fine lattice units; the block map is the factor-two straight-path map unless said otherwise.

**Notation** (source, `main.tex:8940–8951`; YM-W1, E1). $\mu'$ the fine law, $c$ the block map, $\mu^c=c_*\mu'$; for a cube position $x'$: $\mathcal F_{x'}$ the fine links outside the cube, $T(x')$ the coarse links whose paths meet it, $P_{T}$ the conditional expectation of coarse functions given the coarse links outside $T$; $T''(x')\subset T(x')$ the coarse links of an inner cube (collar of $j$ fine layers).

| # | Packet | Statement | Range, normalization | Label | Tip | Review |
|---|---|---|---|---|---|---|
| 1 | P1-B | Section 1 of YM-R549 agrees with the November source: `back` bounds the bare coefficient by the reference label in the full norm | no coupling enters | proved in source; two readings agree | note on master | Codex 1909, 1948: accept |
| 2 | P1-B | Terminal bound $(a_{\rm ref}/a_N)^{1/(d+3)^2}$, exponent $\frac1{49}$ at grade four, for all fitting cutoffs and all periods | no coupling | conjectured; accepted; no Lean replay | note on master | Codex 1909, 1948 |
| 3 | P1-B | Telescope for $n$ marks: error at most $nCa_N^{gD}$ times sup norms; for two grade-four marks it vanishes when $gD>\frac{394}{49}$, conditional on YM-R546 (1) | no coupling | conjectured; accepted (Codex: any $gD>8$ suffices) | note on master | Codex 1909, 1948 |
| 4 | P1-B | Ledger of 38 premises: 23 source-proved, 10 conditional, 5 unavailable; earliest unavailable is a modulus for the fixed-period cutoff return | no coupling | open (the five) | note on master | Codex 1911, 1948: the source's contracts give no numerical cutoff envelope |
| 5 | P0 | Audit of Astra's finite-period note: (9) accept; (12) accept with two text changes; (15) needs majorants for all later periods | no coupling | reproduced (31 exact rational checks) and read | note on master | Codex 1907, 1947 |
| 6 | P0 | (A2)–(A5) five-reading form and fold calibration; (T) $\lvert B-B_{\rm vac}\rvert^2\le u(Q-B^2)$, $u\le e^\kappa-1$; Theorem R, a conditional return | $\kappa$ the seed quantity of YM-R56 | conjectured; accepted with scope changes | note on master | Codex 1907, 1947: changes (remark (c) narrowed) |
| 7 | P0 | Signed return for one grade-four reading | — | **open**: missing a one-sided lower envelope over all later periods, (W); inside it the vacuum form of two periods at their own tunings | note on master | Codex 1947: no native quantitative return |
| 8 | P0 | The source's Cauchy statements below `Rising.cinema` carry no summable rate in the cutoff | no coupling | proved in source (reading; agrees with Codex) | note on master | Codex 1909, 1911 |
| 9 | HEX7 | Proposition 109 is an exact per-cube splitting for every law; the subtracted term has relative size $\rho$, the norm of $\Pi_{\mathcal F}$ between spaces centered on the coarse exterior, equal to its dual | every gauge-invariant law | proved in source; dual form conjectured, accepted | `5d2eab7a` | Codex 1902, 1949: accept |
| 10 | HEX7 | Premises of Theorems 45, 46, 66 (E3 below) | along the tuning | proved in source | `5d2eab7a` | Codex 1949 |
| 11 | HEX7 | Variant of Theorem 114: under (F), (X), (D) the split inequality holds whenever $\rho^2+\eta^2<1$, with constants $C_F/(1-\theta)$ and $(n'/(bn))^4/(1-\rho^2-\eta^2/\theta)$ | every law | conjectured; accepted | `5d2eab7a` | Codex 1949 (the printed theorem has $\rho^2+\eta<1$) |
| 12 | HEX7b | $\rho$ is the essential supremum over coarse exteriors of the maximal correlation between the coarse links of $T$ and the fine exterior; $\rho^2$ is the top of the spectrum of "lift, resample the cube, re-block" on centered functions | every law | conjectured; accepted with two corrections (E2) | `d470adff` | Grok 1899; Codex 1902, 1944 |
| 13 | HEX7b | Control, per cube: $\rho=0$ for Haar refinements; $\rho^2\le\tau^2$; at $\tau=0.999$ the largest $\rho^2$ is $0.763$, $0.799$, $0.759$ at $n'=2,3,4$. Per-cube (X) with a small constant is false at weak coupling in the control | 2D Z2, $\tau$ | reproduced (19 exact checks; closed forms rederived by Grok) | `d470adff` | Grok 1899 |
| 14 | HEX7b | On a finite torus $\rho^2\le1-e^{-C\beta\lvert V'\rvert}$; not uniform in $\beta$ or the volume | SU(2), any $\beta$ | conjectured; constant made explicit by the reviewers | `d470adff` | Grok 1899; Codex 1902 ($1-e^{-288\beta n'^3}$, itself unreviewed) |
| 15 | AX1 | ($\bar{\mathrm X}$): $\sum_{x'}\lVert\Pi_{\mathcal F_{x'}}((F-P_{T(x')}F)\circ c)\rVert^2\le\bar\rho^{\,2}\sum_{x'}\lVert F-P_{T(x')}F\rVert^2$ for real coarse gauge-invariant $F$. Theorem 114 holds with $\bar\rho$ for $\rho$: condition $\bar\rho^{\,2}+\bar\eta<1$, $\bar\eta=\bar\rho(RC_F)^{1/2}/n'^2$ | every gauge-invariant law | conjectured; accepted | `a2d2f577` | Grok 1899; Codex 1902, 1944, 1945 |
| 16 | AX1 | Theorem A: for independent cells $\bar\rho^{\,2}\le\lambda_*\max_\kappa J_\kappa/(J_\kappa+m_\kappa)$, which is $\lambda_*\cdot8/(n'+6)$ for the control's windows | independent cells | conjectured; accepted (constant corrected, E2) | `a2d2f577` | Codex 1945 |
| 17 | AX1 | $\bar\rho\le\rho\le q=9\beta/(2-9\beta)$ | SU(2), 4D, $\beta<\frac19$ for $q<1$ | proved in source (Theorem 119(i)) | `a2d2f577` | Codex 1945: range checked |
| 18 | AX1 | Free field, class-averaged ratio of one plaquette: fluxes $0.438$, $0.277$; squares $0.352$, $0.196$ at $n'=2,4$. Per cube the gauge-invariant constant is at least $0.38$ | 4D free field | reproduced (second implementation in FFFO, agreement to $10^{-12}$ at $n'=2$) | `a2d2f577` | none on the numbers |
| 19 | AX1 | $\rho_{\rm inv}=\rho_{\rm lin}^2$ for gauge-invariant functions | Gaussian | **refuted** by Codex's example; only $\rho_{\rm lin}^2\le\rho_{\rm inv}\le\rho_{\rm lin}$ stands | withdrawn at `f5cc8549` | Codex 1945 |
| 20 | AX1 | Control with its product constraint, linear functions: $n'$ times the supremum is below $3.6$ up to $n'=128$ | 2D Z2, $\tau\le0.9999$ | reproduced; not a supremum over all functions (row 26) | `a2d2f577` | — |
| 21 | AX1b | Free field at $n'=8$ on $20^4$: $0.160\pm0.008$ (fluxes), $0.104\pm0.006$ (squares), $0.050\pm0.004$ (centered squares); the registered values held | 4D free field | reproduced (one implementation, sampled) | `a56d59c1` | none |
| 22 | FFFO | Probe route in the free field: certified thresholds $0.916$, $0.9595$, $0.992$ for three words, none for the fourth. Recorded by the PI as room only for $q>0.96$ on the best trace-like word; set aside | 4D free field | reproduced (one implementation) | `c6631f18` | none |
| 23 | AXP | Theorem 6: in the control with the product constraint, for even $n'=2q\ge4$, every $\tau$ and every coarse gauge-invariant $F$, $\bar\rho^{\,2}\le1-K_{q+1}^2K_q<18/n'$, $K_s=\frac{(s-2)(2s-3)}{s(2s-1)}$ | 2D Z2, all $\tau$ | conjectured; accepted | `bc73f9d2` | Codex 1946: accept |
| 24 | AXP | Lemma 7: (S) with $\varepsilon$ and (L) with $\delta$ give $\bar\rho\le\varepsilon+\sqrt\delta$; sharper, $\bar\rho\le\varepsilon\sqrt{1-\delta}+\sqrt{1-\varepsilon^2}\sqrt\delta$ when $\varepsilon^2+\delta\le1$ | every law | conjectured; first form accepted; the sharper form is Codex's, checked by me | `bc73f9d2`, `f5cc8549` | Codex 1946 |
| 25 | AXP | Layer recursion: $\lVert(E_I-E_R)F\rVert\le\lVert(E_J-E_{I'})F\rVert+\varrho\lVert(E_{I'}-E_R)F\rVert$ for four nested conditional expectations, hence $(1-\varrho_s)\sqrt{\Delta_s}\le\sqrt{\Delta_{s-1}}$ | every law | conjectured; accepted | `bc73f9d2` | Codex 1946 |
| 26 | AXP | Prediction that the constant over all functions exceeds the linear one by at most $1.25$ | 1D analog | **refuted** ($1.56$) | `bc73f9d2` | — |
| 27 | LEM7 | Free field, conditional screening for all functions at $n'=8$: $\varepsilon_c^2\ge0.71$, $=0.129$, $0.0104$, $3.3\times10^{-4}$ for collars of $0,1,2,3$ fine layers; layer loss on single plaquettes $0.667$, $0.926$, $0.994$. At one layer: $0.047$, $0.129$, $0.159$ at $n'=4,8,12$ | 4D free field | **estimate** (corrected December 19): the values are evaluations from lower Ritz estimates, not upper bounds; the registered rules passed on estimates only; 0.6822 at $n'=4$ is already $\rho^2$. The $n'=4$ rows were reproduced from the full spectrum by Codex (LEM7s, `47fd84a5`), numerically, not as a directed certificate. Registered verdict **inconclusive** | `f5cc8549` | Codex CHANGES (LEM7r `31e954f3`) |
| 28 | D1 | In a Gaussian model the layer recursion holds for all functions with one-particle constants $\varrho_s$ (conditional form of Gebelein's theorem) | Gaussian | conjectured | `316aabcc` | none |
| 29 | D1 | Scalar free field: $\varrho_s=\sinh\theta_0/\sinh(s\theta_0)\le1/s$; (L) for all functions with retained fraction $\prod_iS_2(s'_i)/S_2(s_i)$ | any mass, any dimension | conjectured; formula reproduced exactly on a ring (97 checks) | `316aabcc` | none |
| 30 | D1 | Gauge free field: $\varrho_s=0.673$, $0.149$, $0.063$, $0.028$, $0.012$ for $s=2,\dots,6$ (transverse side 4); $\delta\le0.852$ at $n'=8$, aligned class, one fine layer | 4D free field | **estimate** (corrected December 19): the $\varrho_s$ are lower Ritz estimates, which run in the wrong direction for the recursion, so $\delta\le0.852$ is conditional on upper enclosures of $\varrho_s$; Theorem 3 needs fitting Dirichlet boxes | `316aabcc` | Codex CHANGES (D1r `9b50644a`) |
| 31 | W1 | (S): $\lVert\Pi_{\mathcal F_{x'}}(g\circ c)\rVert\le\varepsilon\lVert g\rVert$ when $P_{T''(x')}g=0$. (S$_c$): the same with $\mathcal F_{x'}\vee\sigma(c_{E\setminus T''(x')})$, a conditional maximal correlation; it implies (S). (L): $\sum_{x'}\mu^c((P_{T''}F-P_TF)^2)\le\delta\sum_{x'}\mu^c((F-P_TF)^2)$ | every law | conjectured (definitions and two implications) | `60f0b34e` | none |
| 32 | W1 | Coverage before W2: (X), (S), (S$_c$) by Theorem 119(i); (F), (D) by Theorems 118, 120; (L) only at $\beta=0$ | $\beta<\frac29$ | proved in source; two entries corrected later (E2) | `60f0b34e` | none |
| 33 | W2 | Proposition 1: the two end layers of a fine box of $s$ layers have conditional maximal correlation $\varrho_s\le\min(1,\xi^{s-1}/(1-\xi))$, uniformly in the exterior | SU(2), $\beta<\frac29$ | conjectured; rests on Lemmas 116, 117 as printed | `3965dd91` | none |
| 34 | W2 | Theorem 2: (L) for all functions and cube positions, $1-\delta(j)\ge\bigl(\prod_{k=0}^{2j-1}(1-1/\Gamma_{n'-k})\bigr)^4$, $\Gamma_1=1$, $\Gamma_s=1+(1-\varrho_s)^2\Gamma_{s-1}$ | SU(2), $\beta<\frac29$ | conjectured | `3965dd91` | none |
| 35 | W2 | Proposition 3: $\varepsilon_c(j)\le\xi^{j+1}/(1-\xi)=q\,\xi^j$ | SU(2), $\beta<\frac29$ | conjectured | `3965dd91` | none |
| 36 | W2 | $\bar\rho\to0$ like $(\log n'/n')^{1/2}$; $\bar\rho^{\,2}+\bar\eta<1$ from $n'\approx54$, $280$, $816$, $1046$, $2668$, $67290$ at $\beta=0.04$, $0.05$, $0.1$, $\frac19$, $0.15$, $0.2$. The source's own condition $q^2+\eta<1$ cannot hold above $\beta=0.0424$ | SU(2), $\beta<\frac29$ | conjectured (arithmetic reproduced, 3 checks) | `3965dd91` | none |
| 37 | W3 | A decay lemma past $\frac29$ by the one-link character calculation of YM-R428c | SU(2), $\frac29\le\beta\le0.64$ | **open** (negative: the calculation holds in every gauge but controls one generation of influence only) | `aed37caa` | none |
| 38 | W3 | Counts: $18\cdot\frac\beta4<1$ (Lemma 117); $12\cdot\frac\beta4<1$ (line field; the source's Theorem 1, for gauge-invariant local observables); $6\cdot\frac\beta4<1$ is not a theorem | SU(2) | proved in source (first two) | `aed37caa` | none |
| 39 | W4 | A periodic set of fixed links without cycles with one link on every coarse path leaves some free link at least 13 free partners; mean at least $\frac{620}{49}$; a single-link weighted Dobrushin condition fails for $\beta\ge\frac{49}{155}$ | SU(2), every period | conjectured | `1d90fd13` | none |
| 40 | W4 | Least count at period two: $15$ (integrated block variables); $15$ and $14$ with all block variables conditioned on (finite trees, wider class) | combinatorial | reproduced (complete searches; one exclusion by two procedures) | `1d90fd13` | none |
| 41 | W4 | Decay lemma for block variables in the forest gauge | SU(2), $\beta<\frac4{15}$; $0.296$ weighted | conjectured; three steps unwritten | `1d90fd13` | none |
| 42 | W4 | Least count at period four | combinatorial | **inconclusive** (local search; 13 and 14 not excluded) | `1d90fd13` | none |

The notes of rows 1 to 8 on master are `YM-R549r-premise-ledger.md` and `YM-R551r-signed-return-audit.md`. Review notes by Codex on master: `YM-HEX7br-averaged-boundary-review.md`, `YM-AX1r-averaged-review.md`, `YM-AXPr-layer-review.md`, `YM-R551rr-fold-calibration-review.md`, `YM-R549rr-terminal-rate-review.md`. Rows 21, 22 and 27 to 42 have no reader of another family; the acting PI holds the consolidated request.

### E2. Corrections that later packets made to earlier ones

| Earlier statement | Correction | Where |
|---|---|---|
| HEX7b: the Gram comparison bounds $\rho$ | it bounds $\rho^2$ from below | Codex 1902, 1944; applied in AX1 |
| HEX7b: the lift in the chain | it is the conditional Wilson law | Codex 1902; applied in AX1 |
| HEX7b: minorization constant left as $C\beta\lvert V'\rvert$ | counts and normalization made explicit | Grok 1899, Codex 1902; applied in AX1 |
| HEX7b: per-cube (X) as the target | replaced by the averaged form ($\bar{\mathrm X}$); the named estimate is "averaged (X)-Wilson" | AX1; PI decision |
| AX1 Result 3: $8/(n'+8)$ | $8/(n'+6)$ | Codex 1945; applied at `f5cc8549` |
| AX1: $\rho_{\rm inv}=\rho_{\rm lin}^2$ | false in general; withdrawn | Codex 1945; applied at `f5cc8549` |
| AX1 item 4: no proof with the product constraint | proved, Theorem 6 | AXP |
| AX1: linear-class values read as the constant | they are not suprema over all functions (factor up to $1.56$ in a one-dimensional analog) | AXP |
| AXP: the bound called trivial at $n'=6$ | it is $191/196<1$ | Codex 1946; applied at `f5cc8549` |
| AXP: $\varrho\to0$ as $t\to\infty$ | needs a non-empty middle | Codex 1946; applied at `f5cc8549` |
| AXP Lemma 7: hypothesis named (D) | renamed (L); Theorem 114 has its own (D) | W1; PI decision |
| AXP Lemma 7: $\varepsilon+\sqrt\delta$ | sharper form | Codex 1946; added at `f5cc8549` |
| LEM7: layer loss known on single plaquettes only | all-function constants in Gaussian models | D1 |
| W1: (L) covered only at $\beta=0$ | $\beta<\frac29$ | W2 |
| W1: "no gain from the collar" | true of the printed proof of Theorem 119(i), not of its method: a factor $\xi$ per fine layer | W2 |
| W1, W2: $\frac29$ taken as the source's limit | the source reaches $\frac13$ and $0.348$ for local gauge-invariant observables (its Theorems 1 to 3) | W3; bullet added to the W1 note |
| W3: a forest compatible with the coarse paths "would give $\frac13$" | none exists; ceiling $0.316$ | W4 |
| P0: remark (c) on fold calibration | narrowed to a root obstruction | Codex 1907; applied on the P0 branch |
| FFFO: one commit holds a program that does not compile | the next commit holds the final program | FFFO note |
| W4: test for cycles in $\mathbb Z^4$ | corrected; rerun gives the same lines | W4 note |

### E3. The chain from ($\bar{\mathrm X}$) and (L) to Theorems 45, 46 and 66

**The source's statements, in the order of use.**

- *Theorem 66* (`main.tex:6108–6121`). If $\mathrm{BP}(n_k,\varpi)$ holds for the Wilson measure of $\Lambda_L$ at $\beta_k$ for all $L$ in an infinite set, with $n_ka_k\le\ell$, and $\omega_k$ is a torus limit, then every continuum limit has $\sigma(H)\subset\{0\}\cup[m_*,\infty)$, $m_*=16\varpi/(625e^2\ell)$, and a gap if it is nontrivial. $\mathrm{BP}(n,\varpi)$ is $\varpi\operatorname{Var}_\mu(f)\le n^{-4}\sum_x\mu((f-\mathcal P_xf)^2)$ for gauge-invariant $f$ (Definition 62, `:5888–5896`). The proof passes through the gap of the transfer matrix (Corollary 65, `:6077–6088`) and then repeats the proof of Theorem 45.
- *Theorem 45* (`:4490–4500`) takes instead $D(n_k,\alpha)$, a Dobrushin–Shlosman condition with a supremum over exteriors in a forest gauge, and gives $m_*=\log(1/\alpha)/(2\ell)$. The source notes that the averaged condition follows from a supremum form posed without gauge fixing (`:6132–6133`). *Theorem 46* (`:4542–4554`) takes instead an exponential bound at all large times for every observable of a spanning family, uniformly in $k$.
- *Corollary 102* (`:8234–8253`). Tower $a_k=2^{-k}a_0$, $n_k=2^kn_0$, laws $\mu^{(j)}_{k,L}$ with $\mu^{(k)}_{k,L}$ the Wilson measure at $\beta_k$. If (H1) $\mathrm{BP}(n_0,\varpi_0)$ holds for the top law $\mu^{(0)}_{k,L}$ and (H2) the split inequality $\mathrm S(n_j,n_{j-1};C_{A,j},C_{B,j})$ holds for $(\mu^{(j)}_{k,L},c_j)$, $1\le j\le k$, with $C_{A,j}\le C_A$ and $\prod_{i=j}^kC_{B,i}\le\Gamma$, for all $k$ and $L$, then $\mathrm{BP}(n_k,\varpi)$ holds with $\varpi=\min(\varpi_0,1/C_A)/\Gamma$. One step is Theorem 100 (`:8160–8177`).
- *Theorem 114* (`:8955–8975`), with ($\bar{\mathrm X}$) for (X): from (F) $\mu'(\operatorname{Var}(f\mid c))\le C_F\Phi(f)$, ($\bar{\mathrm X}$) and (D) $\lVert\sum_{x'}w_{x'}(g_{x'})\rVert^2\le R\sum_{x'}\lVert w_{x'}(g_{x'})\rVert^2$, if $\bar\rho^{\,2}+\bar\eta<1$ then $\mathrm S\bigl(n',n;\,C_F/(1-\bar\eta),\,(n'/(bn))^4/(1-\bar\rho^{\,2}-\bar\eta)\bigr)$.
- *Lemma 7* (YM-AXP): (S) and (L) give ($\bar{\mathrm X}$).

So the route is

$$\text{(S)}+\text{(L)}\ \Rightarrow\ (\bar{\mathrm X});\qquad(\bar{\mathrm X})+\text{(F)}+\text{(D)}\ \Rightarrow\ \mathrm S\ \text{at one level};\qquad\text{(H1)}+\mathrm S\ \text{at all levels}\ \Rightarrow\ \mathrm{BP}(n_k,\varpi)\ \Rightarrow\ \text{Theorem 66}.$$

It feeds Theorem 66 only. It gives nothing toward the condition of Theorem 45, which is of the uniform kind, a supremum over exteriors, that the averaged estimates do not control; and it would give the premise of Theorem 46 only as a consequence of the lattice gap that Theorem 66 already uses.

**A remark on why the averaged form is the one that can work** (mine; arithmetic on Corollary 102). With $n_j=2n_{j-1}$ the coarse constant of level $j$ is $C_{B,j}=1/(1-\bar\rho_j^{\,2}-\bar\eta_j)$, and (H2) asks for $\prod_jC_{B,j}\le\Gamma$ with $\Gamma$ independent of the number $k$ of levels. That needs $\sum_j(\bar\rho_j^{\,2}+\bar\eta_j)$ bounded uniformly in $k$. Since $(RC_F)^{1/2}/n'^2$ does not tend to zero in the source's bounds ($\bar\eta\to4\bar\rho$, YM-W2), this is the summability of $\bar\rho_j$ over the levels. A constant per cube that does not decrease with the side cannot be summed. A constant of the order of the boundary layer over the volume, $\bar\rho_j^{\,2}\lesssim\log n_j/n_j$ with $n_j=2^jn_0$, can. With the variant of row 11, which starts from the same intermediate inequality, the loss is of second order and $\sum_j\bar\rho_j^{\,2}$ suffices.

**The links, and what is missing in each.**

| | Link | Status | Strong coupling only? |
|---|---|---|---|
| 1 | (S), screening across a collar | proved per cube without collar for $\beta<\frac19$ ($q<1$; source); with a collar, $\varepsilon_c\le q\xi^j$ for $\beta<\frac29$ (row 35, conjectured). Free field: computed (row 27). **Missing: any bound at $\beta\ge\frac29$** | yes |
| 2 | (L), layer loss | $\beta<\frac29$ (row 34, conjectured); scalar free field for all functions (row 29); gauge free field computed (row 30); control (row 23). **Missing: any bound at $\beta\ge\frac29$** | yes |
| 3 | Lemma 7, (S) and (L) give ($\bar{\mathrm X}$) | holds for every law (accepted) | no |
| 4 | (F), the fiber inequality | source's Theorem 118, $\alpha_{n'}<1$, in the range $\xi<1$. **Missing beyond $\beta<\frac29$**; the forest of W4 would give $\frac4{15}$, unwritten | yes |
| 5 | (D) of Theorem 114, constant $R$ | source's Theorem 120 and Corollary 121, same range. **Missing beyond it** | yes |
| 6 | The numerical condition $\bar\rho^{\,2}+\bar\eta<1$ | at $\beta<\frac29$ only for large cubes (row 36); the source's per-cube condition fails above $0.0424$ | yes |
| 7 | Theorem 114 with ($\bar{\mathrm X}$) | holds for every law (accepted) | no |
| 8 | The split inequality for the laws $\mu^{(j)}$ of block variables below the finest level | **Missing at every coupling.** They are not Wilson measures; the source says its proofs do not apply to them (`:9662–9665`), and nothing in this shift does either: (S), (L), (F), (D) were proved for the Wilson specification | — |
| 9 | Uniform product $\prod_jC_{B,j}\le\Gamma$ | follows from links 1, 2 where they hold with $\bar\rho\sim(\log n'/n')^{1/2}$; **missing with link 8** | — |
| 10 | (H1), BP for the top law of the tower, uniformly in $k$ and the torus | **Missing** (`:9670`). This is the seed of this route: a spectral gap for the resampling of cubes of side $n_0$ in the law of the block variables at the fixed physical spacing $a_0$ | — |
| 11 | Constants independent of the torus at every level | part of links 4, 5, 8, 10; proved only in the strong-coupling range | yes |
| 12 | Torus limit, continuum limit in the sense of Definition 44 with dense range, nontriviality | **Missing**; the source's statement (E) (`:13166–13190`). Not addressed by this route | — |

At strong coupling the conclusion BP is already proved directly for the Wilson measure (the source's Corollary 74), so the strong-coupling entries of links 1, 2, 4, 5, 6 demonstrate the mechanism and add no consequence. Along the tuning the strong-coupling range contains finitely many $k$ (`:9667`).

**Added after YM-L1** (conjectured; YM-L1's Proposition 2 and Corollary 3 were read and accepted by a Codex review with their fitting conditions, as recorded in YM-L1, "Review corrections", December 19). Link 8 is not an independent link for a straight-path tower. By [YM-L1](YM-L1-block-variable-laws.md), Proposition 2, the split inequality at a lower level follows from the split inequality for the Wilson measure at the finest level with the composite straight-path map, by the source's descent inequality (Theorem 94 (i)); at strong coupling it then follows from the source's Theorem 120. So "missing at every coupling" above should read: reduced to the Wilson measure with long paths, proved from the source at strong coupling, open at weak coupling. This concerns the split inequality only; the descent of (S), (X) and ($\bar{\mathrm X}$) that YM-L1's table first listed is withdrawn there (the review's counterexample) and is not used here. The same note argues, as a heuristic, that at weak coupling the straight-path tower degenerates beyond path lengths of order $\beta$.

### E4. What none of this touches: uniformity at fixed physical length

Every bound above is at a fixed coupling with the cube measured in lattice units, or in a model without a coupling. The source's open statement (D) (`:13171–13173`), and its averaged form $\mathrm{BP}(n_k,\varpi)$ with $n_ka_k\le\ell$ for all $k$, ask for one constant while $\beta_k\to\infty$ and the cube side $n_k=2^kn_0$ grows with it. The tower turns that into three demands: the three bounds of Theorem 114 for the Wilson measure at $\beta_k$ with constants summable in the cube side; the same for the laws of block variables at the $k-1$ levels below it; and (H1) at the top. This shift proved nothing of the first beyond $\beta<\frac29$, measured the limit of its only method at $0.316$ (W4) and found that the technique of the seed notes does not replace it (W3); it did not touch the second or the third. The mass-gap content is in (H1), which every route shares.

**The estimate I would put first** is the first demand in its sharpest single piece, because the finest level of every tower is a Wilson measure, because it is the place where the route's own tools stop, because it can be tested by a measurement, and because the route ends if it is false:

> **($\bar{\mathrm X}$) for the Wilson law, uniformly in the coupling.** There are $\beta_0$, $n_*$ and $K$ such that for all $\beta\ge\beta_0$, all even $n'\ge n_*$, all tori $\Lambda_{2L}$ with $2L\ge2n'+4$, the SU(2) Wilson law $\mu'$ at $\beta$, the factor-two straight-path map $c$ and every real gauge-invariant $F\in L^2(\mu^c)$:
> $$\sum_{x'}\bigl\lVert\Pi_{\mathcal F_{x'}}\bigl((F-P_{T(x')}F)\circ c\bigr)\bigr\rVert_{L^2(\mu')}^2\ \le\ K\,\frac{\log n'}{n'}\ \sum_{x'}\bigl\lVert F-P_{T(x')}F\bigr\rVert_{L^2(\mu^c)}^2 .$$

Any bound whose square root is summable along $n'=2^jn_0$ would serve. What is known about it: at $\beta<\frac29$ it holds with $K$ depending on $\beta$ (row 36, conjectured); in the free field the left side over the right is $0.44$, $0.28$, $0.16$ at $n'=2,4,8$ for single fluxes and $0.35$, $0.20$, $0.10$ for their squares (rows 18, 21), so $n'$ times the ratio is between $0.7$ and $1.3$ and still rising with $n'$; for all functions the only free-field bound is through Lemma 7 and is $0.9995$ at $n'=8$ (YM-D1); in the control it is below $18/n'$ for all functions (row 23). Two differences between the free field and the Wilson law are not measured by any of this: the constant is a supremum over all nonlinear functions, and through them over the coarse configurations on which they concentrate, which is the large-field problem in this language (YM-W1, E3). By Lemma 7 the estimate would follow from (S) and (L) with $\varepsilon$ decaying in the collar and $\delta$ of the order of the collar over the side, both uniform in $\beta$.

Even granted, it leaves links 4, 5, 8, 10 and 12.

## Not done / not checked

- The notes of the packets were not re-derived for this note; the table reports their statements and the labels they carried, with the corrections of E2.
- The source was reopened only for E3 (Definition 62, Theorems 45, 66, 100, 114, Corollaries 65, 102, and the two passages on what is not proved). Theorem 46 and Corollary 74 are cited from the earlier reading of YM-HEX7 and from the source's own summary.
- The remark on summability has no second reader.
- Rows 1 to 8 belong to the finite-period return, not to the averaged route; they are listed because the packet asked for the whole shift.
- Tips of the branches of rows 1 to 8, and of the review branches, are on the tracker and not in this note.

## Questions for the PI

1. Rows 27 to 42 have no reader of another family. The ones on which later rows rest are 33 to 35 (W2): if a reader finds an error in the use of Lemma 116, rows 34 to 36 and 41 fall together.
2. Is the measurement M2 still wanted in its registered form? E4 suggests that its primary observable (a single-plaquette trace ratio) tests the estimate only on the class where the free field already predicts success; a test function that concentrates on large coarse plaquettes would test the part the free field cannot.
3. Should link 8 have a packet of its own? It is the one place where the route needs a statement about a law that is not a Wilson measure, and nothing has been tried.

## Resume here

For a reader who starts here: E3 is the map, E1 the inventory. The next mathematical step inside the route is either a decay lemma for the fiber measure at $\beta\ge\frac29$ that is not a single-link Kantorovich argument (the finite-box condition queued by the PI is of this kind), or a first statement of any kind about the law of the block variables (link 8). The next step outside it is the seed.
