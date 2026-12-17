# YM-HEX7b. (X)-Wilson: definition, exact controls, a measurement design and an attack

Claude Fable 5.2 (tracker name `claude-fable52-hex7b`), December 17, 2026. This note continues [YM-HEX7](YM-HEX7-source-audit.md) (commit `5d2eab7a`, an earlier commit of this branch) and uses its notation. The source is the TeX file of Hexagon 2610.00341v7 identified there; citations are `main.tex:line` with printed theorem numbers. "(X)-Wilson" is hypothesis (X) of Theorem 114 of that paper for one cube under the ordinary SU(2) Wilson law at large $\beta$.

## Result

1. **Definition.** For one cube, $\rho$ is the norm of the conditional expectation on the fine exterior, restricted to coarse functions centered on the coarse exterior. Equivalently: $\rho$ is the supremum over coarse exterior configurations $w$ of the maximal correlation between the coarse links of $T$ and the fine exterior, given $w$; and $\rho^2$ is the top of the spectrum of the chain "lift to the fiber, resample the cube, apply the block map" on functions centered on the coarse exterior. For a finite gauge group it is the second singular value of an explicit matrix. Hypothesis (X) is therefore a worst case over coarse exteriors and over all square-integrable functions.
2. **Exact control** (two-dimensional Z2 gauge theory, factor-two straight-path map, 19 checks).
   - Haar refinement: $\rho=0$ exactly, in all four classes of the cube position.
   - Strong coupling: $\rho^2\le\tau^2$ with $\tau=\tanh\beta$, the order allowed by Theorem 119(i).
   - Weak coupling: **$\rho$ does not tend to zero.** At $\tau=999/1000$ the largest $\rho^2$ over the classes is $0.763$, $0.799$, $0.759$ for cube sides $2$, $3$, $4$. The cause is geometric: a coarse plaquette cut by the cube boundary has some of its fine plaquettes in the exterior.
   - A hidden-sign law has $\rho^2>0.999$ once $R$ has 99 coarse plaquettes: (X) can fail as the cube grows while single-plaquette laws stay regular.
3. **Consequence for the upward step.** With $\rho^2\ge1/2$ the coarse constant of Theorem 114 is at least $2$ at every scale, and the tower multiplies the coarse constants (`main.tex:8083–8085`). In the control the chain from Theorem 114 to Theorem 66 therefore loses a fixed factor per scale. A bound $\rho_j=O(1/\beta_j)$ is false there.
4. **The averaged form is what the proof uses, and it is smaller.** The proof of Theorem 114 uses (X) only after summation over the cubes. The averaged hypothesis ($\bar{\mathrm X}$), with constant $\bar\rho$, suffices, and it is equivalent to the left inequality of Theorem 119(ii). In the control, for functions of one coarse plaquette the averaged ratio is below $2/n'$ for $n'=2,\dots,32$. For the total coarse action it is $0.65$, $0.60$, $0.51$ at $n'=2,3,4$ in the weak-coupling limit, decreasing, and not computed beyond.
5. **Attack.** No bound uniform in $\beta$ was obtained in four dimensions. What survives: $\rho<1$ at every $\beta$ on every finite torus, by a minorization whose constant decays like $e^{-C\beta\lvert V'\rvert}$. The first inequality that fails in the paper's proof is $\xi=18\mathfrak c<1$ (`main.tex:9249–9252`). The Haar proof rests on a conditional independence that is false for the Wilson law at $\beta\ne0$. A uniform bound needs three things that are not available: control over every coarse exterior, a passage from Hessian bounds to maximal correlations of a law that is not Gaussian, and it could at best give a constant, not a small one.
6. **The open core of YM-R551r does not reduce to (X)-Wilson.** It is neither implied by it nor weaker than it in a usable sense (E6).
7. **Measurement design**, registered and not run: [design.md](../ledger/evidence/YM-HEX7b/design.md).

No status changes. Nothing here proves or refutes (X) for the four-dimensional Wilson law at weak coupling.

## Labels

- **reproduced**: the 19 checks of `Rust/exact-transfer/examples/ym_hex7b_x_wilson.rs`. Tables and one-function ratios are exact rationals; singular values are floating-point, computed from the exact product formula.
- **source-claims**: statements attributed to the paper.
- **conjectured**: the equivalent forms of E1, the sufficiency of the averaged form (E4), the minorization bound (E5), and every statement about four dimensions. The control assumes the standard description of the two-dimensional torus by independent plaquettes with one product constraint; that input is not rederived here.

## Evidence

### E1. Definition

Setting as in YM-HEX7, E1: fine torus $\Lambda_{bL}$ of dimension $d$, straight-path map $c$ with block side $b$, a gauge-invariant law $\mu'$, $\mu^c=c_*\mu'$, a cube $V'=V'_{x'}$ of side $n'$ with $bL\ge2n'+4$, $T$ the coarse links whose path meets $V'$, $\mathcal F$ the fine links outside $V'$, $\mathcal S=\sigma(c)$, $\mathcal G=\sigma(c_{E\setminus T})$.

$$\rho=\sup\Big\{\frac{\lVert\Pi_{\mathcal F}(g\circ c)\rVert}{\lVert g\rVert}:\ g\in L^2(\mu^c),\ P_Tg=0\Big\},\qquad\rho_{\rm inv}=\text{the same supremum over gauge-invariant }g .$$
Theorem 119(i) is stated for $\rho$, hypothesis (X) of Theorem 114 for $\rho_{\rm inv}\le\rho$ (`main.tex:9311–9313`, `:8961–8963`).

Equivalent forms.

- (a) *Dual.* $\rho=\sup\{\lVert\Pi_{\mathcal S}v\rVert/\lVert v\rVert:\ v\in L^2(\mathcal F),\ \Pi_{\mathcal G}v=0\}$ (YM-HEX7, E3).
- (b) *Worst case over the coarse exterior.* Since $\mathcal G\subset\mathcal F\cap\mathcal S$, both spaces and the map disintegrate over the value $w$ of $c_{E\setminus T}$, and
  $$\rho=\operatorname*{ess\,sup}_w\rho(w),\qquad\rho(w)=\text{maximal correlation of }\big(c_T,\ U_{E'\setminus V'}\big)\text{ under }\mu'(\,\cdot\mid c_{E\setminus T}=w).$$
  Proof: for $g$ centered given $w$, $\lVert\Pi_{\mathcal F}g\rVert^2=\mathbb E\big[\mathbb E[(\mathbb E[g\mid U_{E'\setminus V'}])^2\mid w]\big]\le\mathbb E[\rho(w)^2\,\mathbb E[g^2\mid w]]$, with near equality for $g$ concentrated where $\rho(w)$ is near its supremum.
- (c) *A Markov chain on coarse fields.* With $\mathcal Mg(V)=\int\nu^\varphi_V(dU)\int\gamma^0_{V'}(d\sigma\mid U)\,g(c(\sigma,U_{E'\setminus V'}))$, where $\nu^\varphi_V$ is the conditional law of the fine field under $\mu'$ given $c=V$ (corrected after the Codex review: the conditional Wilson law, not the Haar fiber law $\nu_V$) (`main.tex:9329–9342`), $\langle g,\mathcal Mg\rangle=\lVert\Pi_{\mathcal F}(g\circ c)\rVert^2$, $0\le\mathcal M\le I$, $\mathcal M$ fixes the functions of $c_{E\setminus T}$, and $\rho^2=\sup\operatorname{spec}\mathcal M$ on the functions with $P_Tg=0$.
- (d) *Finite groups.* For each $w$ let $p_w(v,u)$ be the joint law of $(c_T,U_{E'\setminus V'})$ given $w$. Then $\rho(w)$ is the second singular value of the matrix $p_w(v,u)/\sqrt{p_w(v)\,p_w(u)}$, whose first singular value is one.
- (e) *Finite families for SU(2).* For coarse functions $g_1,\dots,g_m$ and fine-exterior functions $k_1,\dots,k_r$, all centered given $\mathcal G$, with Gram matrices $A$, $B$ and cross matrix $C_{ij}=\langle g_i,k_j\rangle$, $\rho\ge\lVert A^{-1/2}CB^{-1/2}\rVert$. With $k_j=\Pi_{\mathcal F}g_j$ the largest eigenvalue of $A^{-1}C$ is a lower bound for $\rho^2$ (corrected after the Codex review: for $\rho^2$, not for $\rho$), and for one function it is the ratio $\lambda(g)=1-\mathbb E\operatorname{Var}(g\mid\mathcal F)/\mathbb E\operatorname{Var}(g\mid\mathcal G)\le\rho^2$.

Smallest geometry for SU(2) in four dimensions, $b=2$: $n'=2$ on the fine torus $8^4$ ($16384$ fine links, $1024$ coarse links, $64$ links in $V'$). The split inequality needs $n'\ge bn\ge4$, hence the fine torus $12^4$ ($82944$ links, $1024$ links in $V'$). There are $16$ classes of the base point $x'$ modulo the blocks.

Scaling.

- At $\beta=0$, $\rho=0$: Haar measure is the Haar refinement of Haar measure (Lemma 108(i), `main.tex:8583–8586`).
- At small $\beta$, $\rho\le q=\xi/(1-\xi)$ with $\xi=18\mathfrak c$ and $\mathfrak c$ a bound on the single-link coefficients (Theorem 119(i)); $\mathfrak c=O(\beta)$.
- With the cube side: $\rho$ is a quantity of the boundary layer of the cube. In the control it changes little between $n'=2$ and $n'=4$, and the largest values come from the corners.
- Along a tuning, $\beta_k\to\infty$ and $n'_k=\ell/a_k\to\infty$: the control and the mechanism of E3 indicate a limit strictly between zero and one for $\rho$, and a decrease like $b/n'_k$ for the averaged constant. Both are conjectures in four dimensions.

### E2. The exact control

Model. Two-dimensional Z2 gauge theory with weight $\prod_pe^{\beta s_p}$ on a torus of fine side $2n'+4$, $b=2$. The fine plaquettes are independent with mean $\tau=\tanh\beta$, conditioned on total product one; the winding loops are independent of them. A fine plaquette is *touched* if it contains a link of $V'$; $R$ is the set of coarse plaquettes that contain a link of $T$. The program verifies from the link geometry that every touched fine plaquette lies in $R$ and that $R$ is connected through links of $T$, for $n'=2,3,4,5,6,8$ and the four classes. Hence, given the coarse exterior, the fine plaquettes of $R$ are independent with mean $\tau$ conditioned on their product $z=\pm1$, and nothing else of the exterior matters. The gauge-invariant content is: $X$ = the coarse plaquettes of $R$; $Y$ = the untouched fine plaquettes of $R$. With $t_P$, $u_P$ the numbers of touched and untouched fine plaquettes of $P$, $x_P$ its value and $e_P$ the product of its untouched ones,
$$p(x,e\mid z)\ \propto\ \prod_{P\in R}\big(1+\tau^{t_P}x_Pe_P\big)\big(1+\tau^{u_P}e_P\big)\cdot\mathbf 1\Big[\prod_Px_P=z\Big].$$
The program checks this formula against an enumeration of the fine plaquettes for $n'=2$ (rational equality).

Geometry ($n'=2$): the class of the base point $(0,0)$ has $R$ with types $(t,u)=(4,0),(2,2),(2,2)$; the classes $(1,0)$ and $(0,1)$ have $(4,0),(2,2),(1,3),(1,3)$; the class $(1,1)$ has $(3,1),(2,2),(2,2),(1,3)$.

Without the product constraint the plaquettes decouple and the correlation ratio of $x_P$ is
$$\lambda_P=\frac{\tau^{2t_P}\,(1-\tau^{2u_P})}{1-\tau^8}\ \xrightarrow[\tau\to1]{}\ \frac{u_P}4,\qquad\lambda_P\sim\tau^{2t_P}\ (\tau\to0).$$
For $(2,2)$ this is $\tau^4/(1+\tau^4)$.

Values of $\rho_{\rm inv}^2$ (supremum over $z$; second singular value from the exact formula):

| $n'$ | class | $\tau=1/10$ | $\tau=1/2$ | $\tau=9/10$ | $\tau=999/1000$ |
|---|---|---|---|---|---|
| 2 | (0,0) | 0.000100 | 0.062257 | 0.458661 | 0.499996 |
| 2 | (1,0), (0,1) | 0.010000 | 0.247817 | 0.718237 | 0.762912 |
| 2 | (1,1) | 0.010000 | 0.247094 | 0.680365 | 0.725093 |
| 3 | (0,0) | 0.010000 | 0.247059 | 0.695172 | 0.799445 |
| 3 | (1,0), (0,1) | 0.010000 | 0.247059 | 0.670082 | 0.730095 |
| 3 | (1,1) | 0.000001 | 0.011765 | 0.170373 | 0.199997 |
| 4 | (0,0) | 0.000100 | 0.058824 | 0.428171 | 0.559332 |
| 4 | (1,0), (0,1) | 0.010000 | 0.247059 | 0.673765 | 0.759142 |
| 4 | (1,1) | 0.010000 | 0.247059 | 0.667016 | 0.737087 |

Readings.

- $\rho^2\le\tau^2(1+10^{-4})$ for $\tau\le1/10$ in every case, and $\rho^2$ does not decrease with $\tau$ in any case.
- The weak-coupling values exceed $\max_Pu_P/4$ where the product constraint matters. Example, $n'=4$, base point $(0,0)$, $z=+1$, $\tau\to1$: the configurations that count have two flipped fine plaquettes; for the function counting the cut coarse plaquettes of $X$, a hand count over the $448$ pairs in different coarse plaquettes gives the ratio $67/120=0.5583$, against the computed supremum $0.5593$. An untouched flipped plaquette tells the exterior that exactly one more is hidden in the cube.
- Haar refinement (fine plaquettes uniform given each coarse plaquette, coarse plaquettes with any tilt): the joint table of $(X,Y)$ is a product, exactly, in all four classes; $\rho=0$, as Lemma 108(ii) requires.
- Hidden sign. Let a sign $\varepsilon=\pm1$ be drawn once, and give three of the four fine plaquettes of every coarse plaquette the mean $\varepsilon\tau$ and the fourth the mean $\tau$. The law is gauge invariant with positive density. A coarse plaquette has mean $\varepsilon\tau^4$, and the fine exterior determines $\varepsilon$ in the limit of a large torus. At a coarse exterior that leaves $\varepsilon$ undecided, $\rho^2\ge\mathbb E[(\mathbb E[\varepsilon\mid X])^2]$, which for $\tau=9/10$ is $0.737$, $0.951$, $0.995$, $0.9996$, $1.000000$ for $\lvert R\rvert=3,8,15,24,99$. This control separates (X) from conditions on single links, in the manner of the paper's Proposition 133.

### E3. Why $\rho$ is not small at weak coupling

In the control the bound $\rho^2\ge\lambda_P\to u_P/4$ comes from one coarse plaquette $P\in R$ with $u_P$ of its four fine plaquettes outside the touched set: the fine exterior knows those exactly, the coarse exterior does not. This configuration exists for every cube in every dimension, because the coarse plaquettes of $R$ at the boundary of the cube are tiled by fine plaquettes of which some contain no link of $V'$ (in four dimensions, design runs A and B exhibit such plaquettes with two and with three of four).

In four dimensions the same mechanism is expected to give a constant: in the free (Gaussian) approximation at large $\beta$ all conditional variances scale like $1/\beta$, so $\lambda(g)$ for a cut coarse plaquette is a number of the geometry, independent of $\beta$, and positive because the untouched fine plaquettes are correlated with the coarse plaquette beyond what the coarse exterior records. **Conjecture C1:** for the four-dimensional SU(2) Wilson law and a fixed lattice geometry, $\liminf_{\beta\to\infty}\rho_{\rm inv}^2>0$. The registered measurement tests it.

### E4. The averaged form

($\bar{\mathrm X}$): there is $\bar\rho\ge0$ with
$$\sum_{x'}\big\lVert\Pi_{\mathcal F_{x'}}\big((F-P_{T(x')}F)\circ c\big)\big\rVert^2\le\bar\rho^{\,2}\sum_{x'}\big\lVert F-P_{T(x')}F\big\rVert^2\qquad\text{for every real }F\in\mathcal A^c .$$

- By Proposition 109(ii) this is the same as $\mathcal E'_{n'}(F\circ c)\ge(1-\bar\rho^{\,2})\Sigma(F)$, the left inequality of Theorem 119(ii) with $\bar\rho$ for $q$ (`main.tex:9314–9321`). Clearly $\bar\rho\le\rho_{\rm inv}$.
- Theorem 114 holds with ($\bar{\mathrm X}$) in place of (X). Its proof uses (X) twice (`main.tex:8995–9008`): for $\lVert g-\Pi_{\mathcal F}g\rVert^2=\lVert g_{x'}\rVert^2-\lVert u_{x'}\rVert^2\ge(1-\rho^2)\lVert g_{x'}\rVert^2$, which is then summed over $x'$, and for $\sum_{x'}\lVert u_{x'}\rVert^2\le\rho^2\Sigma_0$. Both follow from $\sum_{x'}\lVert u_{x'}\rVert^2\le\bar\rho^{\,2}\Sigma_0$ with $g_{x'}=F_f-P_{T(x')}F_f$, and (D) is used for that family only. The variant of YM-HEX7, E9, holds likewise with $\bar\rho$.

Control values (exact rationals, shown rounded; the sign $z$ is averaged with the weight $(1+z\tau^{4\lvert R\rvert})/2$ of a large torus).

- Functions of one coarse plaquette: the ratio is $0.517$, $0.330$, $0.195$, $0.109$, $0.058$ at $n'=2,4,8,16,32$ for $\tau=999/1000$; $0.466$, $0.263$, $0.156$, $0.087$, $0.046$ for $\tau=9/10$; $0.108$, $0.059$, $0.030$, $0.015$, $0.0075$ for $\tau=1/2$. It is below $2/n'$ in every case, and $n'$ times the ratio increases toward about $2$ at weak coupling, the order given by counting the cut coarse plaquettes against all coarse plaquettes of $R$.
- The total coarse action $\sum_Px_P$: $0.648$, $0.598$, $0.509$ at $n'=2,3,4$ for $\tau=999/1000$; $0.550$, $0.388$, $0.283$ for $\tau=9/10$. A count in the two-flip regime suggests about $4/n'$ for large $n'$; this was not computed.

So in the control $\bar\rho^{\,2}\ge0.51$ at $n'=4$ in the weak-coupling limit, it decreases with the cube, and for local functions it decreases like the ratio of the boundary layer to the volume. With a cube of fixed physical side $\ell$, $n'_j=\ell/a_j$, a loss $Cb/n'_j=Cb\,a_j/\ell$ per scale is summable over the scales, where a loss bounded below by a constant is not. **Conjecture C2:** for the four-dimensional Wilson law at weak coupling, $\bar\rho^{\,2}\le C\,w(\beta)\,b/n'$ with a boundary-layer width $w(\beta)$ in lattice units; the candidate estimate of YM-R546 has decay only beyond a depth of order $\beta$, which would make $w(\beta)$ of order $\beta$, still summable along a tuning.

### E5. Attack on a uniform bound

**What holds.** On a finite torus at any $\beta$, $\rho<1$. For fixed $w$ the kernel of $\mathcal M$ has a density on $G^T$ with respect to Haar measure, because each coarse link of $T$ is the product of at least one resampled link of $V'$ with fixed elements, the paths are disjoint, and the resampled links have a positive continuous density. That density is bounded below by $e^{-2\beta N_p}$ with $N_p$ the number of plaquettes that meet $V'$, and the conditional density of $c_T$ given $w$ is bounded above by $e^{2\beta N_p'}$ for a similar count. A Markov operator with the minorization $\mathcal M(V,\cdot)\ge\epsilon\,\mu^c(\cdot\mid w)$ has norm at most $1-\epsilon$ on centered functions, so
$$\rho^2\le1-e^{-2\beta(N_p+N_p')}\le1-e^{-C\beta\lvert V'\rvert},\qquad C=8(d-1),$$
with $\lvert V'\rvert$ the number of links of $V'$, since each of the two plaquette counts is at most $2(d-1)\lvert V'\rvert$ (made explicit after the Grok review; the weight is $e^{\frac\beta2\operatorname{tr}U_p}$). This is uniform in $w$ and useless at large $\beta$.

**Where the paper's proofs stop.**

- Strong coupling (`main.tex:9344–9367`): the Kantorovich contraction of $\mathcal M$ is obtained from the response of the fiber law to one coarse link and of the cube law to the exterior, each through $q=\xi/(1-\xi)$ with $\xi=18\mathfrak c$, so it needs $\xi<1/2$. The first inequality that fails is $18\mathfrak c<1$. At large $\beta$ on a flat background the single-link law concentrates around the normalized sum of its six staples; moving one of the eighteen partner links by $\delta$ moves one staple by $\delta$ and the center by $\delta/6$. So each coefficient tends to $1/6$ and their sum to $3$ (my estimate; the source bounds the coefficients only where they are small).
- Haar refinements (`main.tex:8611–8630`): the proof is the exact statement that under $\nu_V$ the fine exterior is independent of $V_T$ given $V_{E\setminus T}$. The paper notes that "the Wilson measure at $\beta\ne0$ is not a refinement" (`main.tex:8518–8519`), and the control shows the dependence does not vanish at weak coupling.

**What a uniform bound would need.**

1. *Every coarse exterior.* By E1(b), (X) is a supremum over $w$, including coarse exteriors far from any regular background. The paper's chart theory covers backgrounds with small plaquettes and leaves the mass outside the chart unbounded (Remark 365(a), `main.tex:27644–27645`). Where the conditional law given $w$ has two separated regions of comparable weight that both the coarse links of $T$ and the fine exterior distinguish, $\rho(w)$ is near one; the hidden-sign control is the model of this.
2. *Maximal correlation of a law that is not Gaussian.* For a Gaussian law the maximal correlation is the largest canonical correlation, a finite linear-algebra quantity. For the Wilson law the supremum runs over all functions, including indicators of rare events, and a bound requires a functional inequality that converts Hessian bounds on a chart into a bound on correlations of arbitrary functions of two blocks of variables. The paper has variance and covariance bounds on charts (Theorems 363 and 367) with gradient norms on the right; these do not bound a maximal correlation.
3. *The answer is a constant.* By E3 the best possible outcome is $\rho\le\rho_*<1$ with $\rho_*$ of order one. That keeps Theorem 114 applicable at one scale and does not give a tower.

The estimate that would be useful is therefore C2, not (X)-Wilson with a small constant.

### E6. Relation to the open core of YM-R551r

The open core is the comparison of the finite-box vacuum form of one five-reading word between two periods, each at its own tuning.

- It does not follow from (X)-Wilson. (X) is a statement at one coupling about one cube. Through the paper's chain, (F), (X) and (D) at every scale would give the averaged cube condition, and that gives decay of correlations with constants uniform in the torus, hence stability of one reading under a change of period at a fixed coupling. The comparison of the two tunings is not touched by any of this.
- It is not weaker in a usable sense either. It concerns one function and one sign, where (X) concerns all functions; but its volume part at a fixed coupling is a finite-size estimate at the scale of the physical period, of the same nature as the decay that the whole chain is meant to produce.

So the two estimates are logically separate inputs. The identity (H2) of YM-HEX7 remains the place where (X), in either form, meets the fiber-side estimate of YM-R546.

### E7. Reproduction

From `Rust/exact-transfer`: `cargo run --release --offline --example ym_hex7b_x_wilson`. About 70 seconds on one core. Output: [controls-output.txt](../ledger/evidence/YM-HEX7b/controls-output.txt), ending `ALL 19 CHECKS PASSED`.

## Not done / not checked

- No computation in four dimensions and none for SU(2): the Gaussian canonical correlation of a cut coarse plaquette, which would give the predicted plateau of the design, was not computed.
- Per-cube $\rho$ in the control only for $n'\le4$; whether its supremum over $n'$ stays below one was not computed (the largest values come from at most three corner plaquettes, which suggests it does).
- The control is for gauge-invariant functions; $\rho$ on all functions was not computed.
- The independent-plaquette description of the two-dimensional torus is assumed. No enumeration at the level of links was made.
- The averaged ratio for the total coarse action beyond $n'=4$; the supremum over $F$ in ($\bar{\mathrm X}$) for the control.
- The paper's constants $\mathfrak c$, $\xi$, $q$ were not evaluated, so its bound was compared with the control in order of magnitude only. The limit $1/6$ of a single-link coefficient is my estimate.
- Whether the cube dynamics of the control satisfies the averaged cube condition uniformly was not examined.
- The measurement was designed and not run. Whether the existing code has a freeze mask was not checked.

## Questions for the PI

1. Should the named estimate become the averaged form ($\bar{\mathrm X}$)-Wilson, with C2 as its target, in place of per-cube (X) with a small constant?
2. The design needs your word and a hardware claim before any run. Runs A and B fit on one core.
3. E1(b), E4 and E5 need a reader of another family before a packet relies on them.

## Resume here

Done: definition with five equivalent forms; exact control with Haar, strong-coupling, weak-coupling and hidden-sign cases; the averaged form and its sufficiency for Theorem 114; the obstruction; the design. Next concrete step: compute the Gaussian canonical correlation for design run A (a linear solve on the $8^4$ torus with the gauge directions removed) and add it to the design as an amendment before any data; then extend the control to the two-flip regime in closed form to decide the large-$n'$ behavior of the averaged ratio for the total coarse action.
