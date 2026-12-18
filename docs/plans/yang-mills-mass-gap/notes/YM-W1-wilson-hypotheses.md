# YM-W1. Screening and layer loss for the SU(2) Wilson law: statements, coverage, the gap, one check

Claude Fable 5.2 (tracker name `claude-fable52-w1`), December 18, 2026. Assigned by the acting PI. Paper only. Continues [YM-D1](YM-D1-layer-all-functions.md) (commit `4c5ef6c3`, an earlier commit of this branch), [YM-LEM7](YM-LEM7-free-field-collar.md), [YM-AXP](YM-AXP-product-constraint.md) and [YM-AX1](YM-AX1-averaged-x.md). Source: Hexagon 2610.00341v7, cited as `main.tex:line` with printed theorem numbers (SHA-256 of the file begins `793b8255fc1808a8`).

## Result

1. **Statements.** For the periodic SU(2) Wilson law with the factor-two straight-path map, screening across a collar is hypothesis (X) of Theorem 114 with a smaller set of resampled coarse links, and the layer loss is a doubling inequality for the paper's quantity $\Sigma$ between two cube sizes. Both are written below as conditional maximal correlations. The layer loss is called **(L)** here, because Theorem 114 already has a hypothesis (D) that says something else.
2. **Coverage.**
   - (S) for every collar, also in its conditional form (S$_c$), follows from (X) for the inner cube, so Theorem 119(i) covers it for $\beta<2/9$, with the constant $q=9\beta/(2-9\beta)$, which is below one only for $\beta<1/9$. The theorem gives no gain from the collar.
   - (L) is covered at $\beta=0$ only, where the coarse links are independent. For every $\beta>0$ no stated result applies; the paper has the comparison in the opposite direction only.
   - The purity results of YM-R428c (D: $\beta\le0.523$; D2: $\beta\le0.642$) and YM-R129 ($\beta\le0.326$) bound the seed $\kappa$ of a period-two box. They are not statements about conditional expectations of block variables and cover none of (S), (L), (X), (F), (D).
   - **First coupling with no result:** $\beta=1/9$ for a constant below one in (S) and (X) ($\beta=2/9$ for the theorem as stated); every $\beta>0$ for (L).
3. **The gap.** The two lemmas that carry the argument (Lemma 7 and the layer recursion) hold for any law. The free field entered at one point: the norm $\lVert(E_I-E_R)(E_{I'}-E_R)\rVert$ on $L^2$, and its analog for (S), are one-particle numbers that do not depend on the exterior. For the Wilson law the same norms are essential suprema, over the coarse exterior, of maximal correlations over all nonlinear functions. That is the first inequality where non-Gaussianity enters, in two ways: uniformity in the exterior configuration, and nonlinear against linear functions.
4. **One check, design only.** Measure, for the trace of a coarse plaquette, the fraction of its conditional variance that the fine exterior of the cube explains, without a collar and with a collar of one fine layer, at $n'=4$ on $12^4$, at a strong and at a moderate coupling. The free field predicts a drop by an order of magnitude ($0.20$ to below $0.03$). A few GPU-hours once the constrained sampler of design M2 exists.

No status changes. Nothing is proved here.

## Labels

- **source-claims**: the statements and ranges of the paper (E1, E2), read in the source at the cited lines; the statements of YM-R428c and YM-R129, read in their notes.
- **conjectured**: the reductions and readings of E1 to E3 (paper arguments of mine, no second reader); every expectation about the Wilson law in E3 and E4.

## Evidence

### E1. The statements

**Setting of the paper** (`main.tex:8940–8951`): $\mu'$ a gauge-invariant probability measure on the fine links, $c$ the block map, $\mu^c=c_*\mu'$, $Q=\Pi_{\sigma(c)}$; for a cube position $x'$: $V'_{x'}$ the cube, $\mathcal F_{x'}$ the $\sigma$-algebra of the fine links outside it, $T(x')$ the coarse links it touches, $\mathcal G'_{x'}=\sigma(c_{E\setminus T(x')})\subset\mathcal F_{x'}$, and $P^{\mu^c}_{T(x')}$ the conditional expectation of coarse functions given the coarse links outside $T(x')$. Here $\mu'$ is the Wilson law with weight $\prod_pe^{\frac\beta2\operatorname{tr}U_p}$ on the torus $\Lambda_{2L}$, $G=\mathrm{SU}(2)$, $c_{(y,\nu)}=U_{(2y,\nu)}U_{(2y+e_\nu,\nu)}$.

**The three hypotheses of Theorem 114** (`main.tex:8955–8965`), for reference:

- (F) $\mu'(\operatorname{Var}(f\mid c))\le C_F\,\Phi(f)$ for every real $f\in\mathcal A'$;
- (X) $\lVert\Pi_{\mathcal F_{x'}}(g\circ c)\rVert\le\rho\lVert g\rVert$ for every $x'$ and every real $g\in\mathcal A^c$ with $P^{\mu^c}_{T(x')}g=0$;
- (D) $\lVert\sum_{x'}w_{x'}(g_{x'})\rVert^2\le R\sum_{x'}\lVert w_{x'}(g_{x'})\rVert^2$, with $w_{x'}(g)=(I-Q)\Pi_{\mathcal F_{x'}}(g\circ c)$ (`main.tex:8950`).

YM-AX1, E1 showed that the proof uses (X) only after summation over $x'$, for the family $g_{x'}=F-P^{\mu^c}_{T(x')}F$ of one function $F$: the averaged form ($\bar{\mathrm X}$) with a constant $\bar\rho\le\rho$.

**Collar.** For each $x'$ let $T''(x')\subset T(x')$. In mind: $T''(x')=T(x'')$ for a cube $V'_{x''}\subset V'_{x'}$ of side $n''=n'-2j$ at $x''=x'+j(1,1,1,1)$.

**(S), screening across the collar.** For every $x'$ and every real $g\in\mathcal A^c$ with $P^{\mu^c}_{T''(x')}g=0$:
$$\lVert\Pi_{\mathcal F_{x'}}(g\circ c)\rVert\le\varepsilon\,\lVert g\rVert .$$
It is (X) with $T''$ in place of $T$ and the same exterior $\sigma$-algebra. The averaged form asks for $\sum_{x'}\lVert\Pi_{\mathcal F_{x'}}((F-P_{T''(x')}F)\circ c)\rVert^2\le\varepsilon^2\sum_{x'}\lVert F-P_{T''(x')}F\rVert^2$ for every $F$.

**(S$_c$), the conditional form.** With $\mathcal G''_{x'}=\sigma(c_{E\setminus T''(x')})$, for the same $g$:
$$\lVert\Pi_{\mathcal F_{x'}\vee\mathcal G''_{x'}}(g\circ c)\rVert\le\varepsilon_c\,\lVert g\rVert .$$
Here $\varepsilon_c$ is a conditional maximal correlation: the essential supremum, over the coarse configurations $w$ outside $T''(x')$, of the maximal correlation between $c_{T''(x')}$ and the fine links outside $V'_{x'}$ under the law conditioned on $c_{E\setminus T''(x')}=w$. (S$_c$) implies (S) with $\varepsilon\le\varepsilon_c$. Without a collar the two coincide, because $\mathcal G'_{x'}\subset\mathcal F_{x'}$ (`main.tex:8943–8944`). With a collar the coarse links of the collar are not functions of the fine exterior, and the example of YM-LEM7, E1 shows that (S) cannot be read off from linear functionals. The conditional form is the one that reduces to a canonical correlation in a Gaussian model, and it is the one computed there.

**(L), layer loss** (hypothesis (D) of Lemma 7 of YM-AXP, renamed). For every real $F\in L^2(\mu^c)$:
$$\sum_{x'}\mu^c\big((P_{T''(x')}F-P_{T(x')}F)^2\big)\le\delta\sum_{x'}\mu^c\big((F-P_{T(x')}F)^2\big).$$
With the paper's $\Sigma_{n'}(F)=n'^{-4}\sum_{x'}\mu^c((F-P_{T(x')}F)^2)$ (`main.tex:9319–9320`) and $T''$ from cubes of side $n''$, this is the doubling inequality
$$n''^4\,\Sigma_{n''}(F)\ \ge\ (1-\delta)\,n'^4\,\Sigma_{n'}(F).$$
It involves $\mu^c$ alone. The paper proves the opposite direction, which is monotonicity: $\Sigma(F)\ge(bn/n')^4\mathcal E^c_n(F)$ (`main.tex:9323`).

**(L) through layers** (YM-AXP, E2 and E4; YM-D1, E2; valid for any law). For boxes of coarse links, with $E_W$ the conditional expectation given the coarse links outside $W$ and $L$, $L'$ the two end layers of a box $R$ of $s$ layers:
$$\varrho_s=\lVert(E_{R\setminus L}-E_R)(E_{R\setminus L'}-E_R)\rVert_{L^2(\mu^c)},$$
the essential supremum over the coarse exterior of $R$ of the maximal correlation between $c_L$ and $c_{L'}$. Then $(1-\varrho_s)\sqrt{\Delta_s}\le\sqrt{\Delta_{s-1}}$ and (L) follows with $1-\delta=\prod(1-1/\Gamma_s)$.

**How they combine.** (S) and (L) give ($\bar{\mathrm X}$) with $\bar\rho\le\varepsilon\sqrt{1-\delta}+\sqrt{1-\varepsilon^2}\sqrt\delta$ when $\varepsilon^2+\delta\le1$ (Lemma 7 of YM-AXP, sharper form). ($\bar{\mathrm X}$), (F) and (D) give the split inequality of Theorem 114. (S) and (L) do not touch (F) and (D).

### E2. Coverage

Couplings are the $\beta$ of the weight above, which is the paper's $\beta_W$ (`main.tex:9497`).

| statement | covered by | range | constant |
|---|---|---|---|
| (X) | Theorem 119(i), `main.tex:9308–9313` | $\xi=\frac92\beta<1$, that is $\beta<\frac29$ (`main.tex:9251–9252`, `:9497–9499`) | $q=\frac{\xi}{1-\xi}=\frac{9\beta}{2-9\beta}$; below one for $\beta<\frac19$ |
| (S), any collar | (X) for the inner cube (below) | the same | the same $q$; no gain from the collar |
| (L) | counting lemma of YM-AX1, E2, for independent coarse links | $\beta=0$ | the fraction of removed links |
| (L) | none | every $\beta>0$ | |
| (F) | Theorem 118 (fiber inequality), `main.tex:9258–9261` | $\beta<\frac29$ and $\alpha_{n'}<1$ | $C_F=1/(1-\alpha_{n'})$ |
| (D) | inside Theorem 120, `main.tex:9397–9405`; ranges in Corollary 121(i), `main.tex:9493–9499` | $\beta<\frac29$, used with $q^2+\eta<1$ | $R=R_{n'}$ as printed there |

- **(S) and (S$_c$) from (X).** If $V'_{x''}\subset V'_{x'}$, the fine exterior of the larger cube is contained in that of the smaller one, and so is the coarse exterior of the inner cube: $\mathcal F_{x'}\vee\mathcal G''_{x'}\subset\mathcal F_{x''}$. For $g$ with $P_{T(x'')}g=0$: $\lVert\Pi_{\mathcal F_{x'}\vee\mathcal G''_{x'}}(g\circ c)\rVert\le\lVert\Pi_{\mathcal F_{x''}}(g\circ c)\rVert\le\rho\lVert g\rVert$. So $\varepsilon\le\varepsilon_c\le\rho$ of the inner cube, and Theorem 119(i) gives $\varepsilon_c\le q$. In the free field the collar gains a factor five in $\varepsilon^2$ already at one fine layer (YM-LEM7); the theorem cannot show such a gain, because its constant does not depend on the cube.
- **A constant below one.** $q<1$ needs $\xi<\frac12$, $\beta<\frac19$. For $\frac19\le\beta<\frac29$ Theorem 119(i) holds and says nothing. Examples: $q=0.29$ at $\beta=0.05$, $q=0.82$ at $\beta=0.1$.
- **(L) at $\beta>0$.** The law of the block variables is not a Wilson measure. The paper lists as not proved its split inequality "for the laws $\mu^{(j)}$ of the block variables below the finest scale" (`main.tex:9662–9665`); (L) is a statement of that kind about the first block law. In the Dobrushin range a bound on $\varrho_s$ by the method of Theorem 119 is plausible and was not attempted (YM-AX1, E5, gap (b)). At strong coupling (L) is not needed: the collar zero has $\delta=0$ and Lemma 7 reduces to (X).
- **YM-R428c D and D2, YM-R129.** Their statements are $\kappa=2\log Z(B)-\log Z(D_{\rm box})<\frac1{80}$ on the boxes $(2,4,4,4)$ and $(4,4,4,4)$ for $\beta\le0.523$ (D), $\beta\le0.642$ (D2) and $\beta\le0.326$ (R129), with $\frac1{45}$ up to $0.545$, $0.659$ and $0.348$. $\kappa$ measures the purity of the thermal state of one box across a period-two cut. It enters the program through the seed chain of YM-R56, not through Theorem 114. None of (S), (L), (X), (F), (D) is a consequence: those are bounds on conditional expectations given exteriors, for every function and every exterior configuration, and a bound on a ratio of partition functions does not control conditional laws. Their technique (integrating a link that appears on one side only, with character majorants) bounds conditional single-plaquette laws up to $\beta\approx0.6$ and might extend the range of a Dobrushin-type argument beyond $\frac29$; no such statement exists.
- **Added after YM-W3.** The source also proves decay of truncated correlations of gauge-invariant local observables for $\beta<\frac13$ and, with plaquette blocks, for $\beta\le0.348$ (its Theorems 1 and 3, `main.tex:1736–1748`, `:1772–1775`), in a gauge that does not make the block variables single links. These are statements about the infinite-volume state, not about conditional laws given block variables, and they do not change the table: none of (S), (L), (X), (F), (D) is covered by them (YM-W3, E4).

**First coupling at which no known result applies.**

| statement | first $\beta$ without a result |
|---|---|
| (X), (S) with a constant below one | $1/9\approx0.111$ |
| (X), (S), (F), (D) as theorems | $2/9\approx0.222$ |
| (L) | any $\beta>0$ |
| seed $\kappa<1/80$ (a different chain) | above $0.642$ |

Between $0.222$ and $0.642$ the program has seeds for single boxes and no hypothesis of Theorem 114.

### E3. The gap: where the free field was used

**What is model-free.** Lemma 7 (YM-AXP, E8), the four-projection inequality (YM-AXP, E2) and the summation over translates (YM-AXP, E4) are statements about orthogonal projections on a Hilbert space. They hold for the Wilson law with $\varepsilon$ and $\varrho_s$ defined as the $L^2$ norms of E1.

**What was Gaussian.** In the free field (YM-LEM7, E1; YM-D1, E2):

1. the conditional law given a coarse exterior is Gaussian with a covariance that does not depend on the exterior configuration;
2. the maximal correlation of two Gaussian families is their largest canonical correlation (Gebelein), so only linear functionals matter;
3. hence $\varepsilon$ and $\varrho_s$ are eigenvalues of one quadratic form, computed once.

**The first inequality where non-Gaussianity enters** is Lemma 1 of YM-D1 and its analog for (S): the identification of the norm with a one-particle number. For the Wilson law
$$\varepsilon=\operatorname*{ess\,sup}_w\ \varepsilon(w),\qquad\varrho_s=\operatorname*{ess\,sup}_w\ \varrho_s(w),$$
where $w$ is the coarse exterior configuration and $\varepsilon(w)$, $\varrho_s(w)$ are maximal correlations over all functions under the conditional law at $w$. Two things are lost.

- **Uniformity in the exterior.** The suprema run over every coarse exterior, including rough ones of small probability. Because the hypotheses ask for every $F\in L^2$, a function can be concentrated on such exteriors, so a bound in probability does not suffice. For a calm exterior at large $\beta$ the conditional law is close to a Gaussian law whose covariance is $1/\beta$ times a free-field one, and maximal correlations do not change under scaling; so the expectation is that $\varepsilon(w)$ and $\varrho_s(w)$ tend to the free-field numbers of YM-LEM7 and YM-D1 on calm exteriors. For rough exteriors nothing is known. This is the large-field problem in the form it takes here. The paper records the related missing object for its own construction, the constrained minimizer (`main.tex:46474–46481`).
- **Nonlinear functions.** Without Gebelein the maximal correlation is not attained on linear functionals. The control already shows the effect: in the Z2 model nonlinear functions exceeded linear ones by up to $1.56$ (YM-AXP, E6), while in the Gaussian ring they did not (YM-D1, E4).

**What an interacting version would need.** One of:

- (a) bounds on $\varepsilon(w)$ and $\varrho_s(w)$ uniform in $w$. At strong coupling this is what Theorem 119 does through Dobrushin's condition, and it is why its constant is the same for every cube;
- (b) versions of Lemma 7 and of the recursion in which the essential supremum is replaced by a weighted average, together with a version of Theorem 114 that tolerates an exceptional set of exteriors. Neither exists. The summed form ($\bar{\mathrm X}$) does not help by itself: it still quantifies over all $F$.

### E4. One computable check (design only; registration and authorization are the PI's)

**Question.** Does a collar of one fine layer reduce the exterior information on a block observable by an order of magnitude for the Wilson law at moderate coupling, as it does in the free field?

**Quantity.** For the trace $g$ of a coarse plaquette of the inner set $R''$, and $\mathcal A$ one of the four conditionings below, $D_{\mathcal A}(g)=\mathbb E\operatorname{Var}(g\mid\mathcal A)$, estimated as $\frac12\mathbb E(g_a-g_b)^2$ over pairs of replicas that share the conditioning variables and are otherwise independent given them.

| conditioning | frozen | moves |
|---|---|---|
| $\mathcal G$ | coarse links outside $T$ | everything else, with fixed pair products |
| $\mathcal F$ | fine links outside $V'$ | fine links of $V'$ |
| $\mathcal G''$ | coarse links outside $T''$ | everything else, with fixed pair products |
| $\mathcal F\vee\mathcal G''$ | fine links outside $V'$ and coarse links outside $T''$ | fine links of $V'$, with fixed pair products in the collar |

Reported: $\lambda(g)=1-D_{\mathcal F}/D_{\mathcal G}$ (no collar; this is the observable of design M2 of YM-AX1) and $\tilde\lambda(g)=1-D_{\mathcal F\vee\mathcal G''}/D_{\mathcal G''}$ (collar), class-weighted over the five classes of cube positions. $\lambda(g)$ is a lower bound for $\rho^2$ of (X), and $\tilde\lambda(g)$ for $\varepsilon_c^2$ of (S$_c$).

**Size.** $n'=4$, $n''=2$ on $12^4$. Couplings $\beta=0.05$ (control: Theorem 119 gives $\lambda\le q^2=0.084$) and $\beta=2.3$ (the coupling of the program's current lattice runs). About $10^4$ equilibrium configurations per coupling, five classes, four replica evolutions of some tens of sweeps each: of the order of $10^7$ sweeps of $12^4$, a few hours on one of the two cards. It needs the constrained sampler (fixed products of link pairs) that design M2 already requires and that the nested sampler of YM-R511 does not provide.

**Free-field predictions** (YM-AX1, YM-LEM7). For fluxes at $n'=4$: $\lambda=0.277$, $\tilde\lambda=0.026$. For traces, which are of second order in the fluxes: $\lambda\approx0.20$ and $\tilde\lambda$ below $0.03$.

**Suggested rule.** At $\beta=2.3$: consistent with (S$_c$) if $\tilde\lambda/\lambda<0.3$; speaks against a small $\varepsilon_c$ if $\tilde\lambda/\lambda>0.6$; otherwise undecided. A single observable can refute a small $\varepsilon_c$; it cannot establish one, and it says nothing about rough exteriors, which a simulation in equilibrium does not visit.

## Not done / not checked

- The paper was read at the cited lines only. The proof of Theorem 119 was not re-read for a version with a collar; Lemma 117 was read in its statement in YM-AX1.
- No bound on $\varrho_s$ or on $\varepsilon$ with a collar was attempted at strong coupling.
- The statement that the technique of YM-R428c might extend a Dobrushin-type range is a guess.
- The predictions for traces in E4 use the second-order rule of YM-AX1 for one flux; the collar value for traces was not computed in the free field.
- No reader of another family.

## Questions for the PI

1. Is the renaming (L) acceptable in the program's vocabulary, to keep Theorem 114's (D) free?
2. If the check of E4 is wanted, it should be registered together with design M2, since it uses the same sampler and adds two conditionings.
3. A paper packet at strong coupling is available: $\varepsilon$ with a collar and $\varrho_s$ from the method of Theorem 119, which would give (L) for small $\beta$ and show whether the paper's method can see the gain of a collar.

## Resume here

Done: the statements, the coverage table, the gap, the design of one check. Next concrete step, if wanted: question 3, starting from the proof of Theorem 119(i) at `main.tex:9331–9367`.
