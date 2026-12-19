# YM-L1. The laws of the block variables below the finest level

Claude Fable 5.2 (tracker name `claude-fable52-l1`), December 18, 2026. Assigned by the acting PI. Continues [YM-SYN1](YM-SYN1-averaged-route-status.md) (commit `7a3f6c5e`, an earlier commit of this branch), link 8 of its chain. Paper, with one program of two small computations registered before it existed ([registration.md](../ledger/evidence/YM-L1/registration.md), commits `3ebcc00b` and `99300772`). Sources: Hexagon 2610.00341v7 (`main.tex:line`, printed numbers); the notes [YM-R529](YM-R529-smooth-averaged-fiber.md) and [YM-R529r](YM-R529r-averaged-fiber-and-tail-audit.md) on master; the November Lean source, searched by keyword only.

## Result

*Corrected on December 19, 2026, after a cross-family review: items 1 to 4 and 6, the labels, E1 to E3, E6 and E7 were changed in place, and a bullet of YM-SYN1 was updated. The changes are listed in the section "Review corrections" before "Not done".*

1. **The objects.** For the SU(2) Wilson law and the factor-two straight-path map, the law at level $k$ is the joint law of the straight Wilson lines of length $2^k$ between the sites of the sublattice of spacing $2^k$. It has a positive continuous density with respect to Haar measure, the integral of the Wilson weight over the links off the lines with one link of each line equal to the block variable and the others equal to the identity (the source's Lemma 116 (i), for blocks of side $2^k$). It is gauge invariant. Integrating the links off the lines can generate interactions of unbounded range, so it is not expected to be a Wilson measure or a field with a nearest-neighbor specification; that it is neither is not proved here. The sources prove about it only what follows from the fine law by descent; none of them describes it as a law (E1).
2. **The lower levels do not need to be understood as laws** (Proposition 2, conjectured). The split inequality for the pair (law at level $j$, next block map) follows from the split inequality for the pair (Wilson measure at the finest level, composite straight-path map), by the source's own descent inequality, under the fitting conditions of Proposition 2. So does (F), by nested conditioning. (S), (X) and ($\bar{\mathrm X}$) do not follow by projection nesting alone, since the fine and level-$j$ centered spaces need not agree (correction 2); they are not needed below the finest level, because the split inequality descends directly. Hypothesis (D) need not be proved below the finest level. What remains about the induced laws themselves is (L), for the law of the long lines, and (H1). This corrects YM-SYN1, where link 8 was called missing at every coupling.
3. **At strong coupling the lower levels follow.** With Proposition 2 the source's Theorem 120, which holds for blocks of every side, gives the split inequality at every level of a straight-path tower for $\beta<0.0424$ and large fitting cubes, with constants that do not depend on the level. The summable constants need YM-W2 for blocks of side larger than two; not written here. (The review derives that extension conditionally; it awaits its own cross-family review and is not adopted here.)
4. **A first statement about the level-one law itself, obtained in the Kantorovich form.** The one-link conditional laws of the level-one law satisfy Dobrushin's condition: the row sums of the influence matrix are at most $t$, with $t=0.016$, $0.043$, $0.098$, $0.174$, $0.317$ at $\beta=0.02$, $0.05$, $0.1$, $0.15$, $0.2$ and $t\le\frac12$ up to $\beta=0.221090$ (directed check: $t(0.221090)<\frac12<t(0.2211)$), against $18\beta/4=0.09$, $0.225$, $0.45$, $0.675$, $0.9$ for the Wilson law (Proposition 5). For the level-two law the same bound is $0.013$ at $\beta=0.1$. The statement to attack next is the sharp one: the level-one law is within order $\beta^4$ of the product law, with leading term a Wilson action at $\beta_1=4\,(I_2(\beta)/I_1(\beta))^4$ (E5).
5. **Exact control.** In the two-dimensional Z2 model the law of the block variables is exactly the same gauge law with $\tau^4$ in place of $\tau$ (Proposition 4; checked by enumeration of $2^{32}$ configurations). There every level is a Wilson law, at $\tau^{4^k}$, and the theorem of YM-AXP applies at every level with the same constant.
6. **At weak coupling the straight-path tower degenerates, in my reading.** A straight line of length $b$ loses its correlations at the rate of the perimeter law, so the lines are close to independent once $b$ exceeds a multiple of $\beta$; along the tuning $\beta$ grows linearly in the number of levels and $b$ exponentially. Above that crossover the coarse steps are nearly Haar refinements, their constants are harmless, and the whole problem sits in the fiber inequality at the crossover level, which is then as strong as the block Poincaré inequality it was meant to produce. A tower that carries the problem across physical scales needs a block map whose induced laws stay close to gauge laws at the running coupling. The source has such a map (its Section XIII) and lists its one-step and multiscale results as not proved (Remarks 448 and 449); its Remark 630, which I cited here first, says the same of the SU(2) one-step expansion for the cut-off average. This item is a heuristic, not a proof (E6).

## Labels

- **source-claims**: the statements of the source cited in E1 and E2; the notes YM-R529 and YM-R529r as they describe themselves.
- **conjectured**: Propositions 1 and 2, Corollary 3, Proposition 5 (each a short argument from the source's statements as printed); Proposition 4 (proof on paper, confirmed by the enumeration). All were read by a Codex reviewer (December 18): Proposition 2 and Corollary 3 accepted with the fitting conditions, Proposition 4 accepted, the chain decomposition of Proposition 5 accepted with its endpoint corrected to $0.221090$; the descent of (S), (X), ($\bar{\mathrm X}$) in the table of E2 is withdrawn.
- **reproduced**: the computations of `ym_l1_block_laws.rs` (8 checks), by one program of mine; the threshold of Proposition 5 also by the review's independent directed integer iteration (the bracket in E3).
- **heuristic, not checked**: item 6 of the Result and E6. The perimeter law enters through lowest-order perturbation theory quoted from memory and through a theorem attributed to Simon and Yaffe that I did not open.

## Evidence

### E1. The objects, and what the sources say about them

**Setting** (source, `main.tex:7808–7838`). A block-spin map of range $r$ with blocks of side $b$ is a measurable $c:G^{E'}\to G^E$ that is local (B1) and gauge covariant (B2). The straight-path map is one; for $b=2$ so is the cut-off average in a tree gauge (`:7820–7830`). For a gauge-invariant $\mu'$ the law of the block variables is $\mu^c=c_*\mu'$, gauge invariant on the coarse torus (`:7832–7838`). A tower is $\mu_{j-1}=(c_j)_*\mu_j$, $j=K,\dots,1$ (`:8195–8200`).

**Proposition 1 (the level-$k$ law of the straight-path tower).** Let $\mu$ be the Wilson measure on $\Lambda_{2^KL_0}$ with density $Z^{-1}\prod_p\varphi(U_p)$, and $c_j$ the factor-two straight-path maps. Put $C_j=c_{j+1}\circ\dots\circ c_K$ and $\mu_j=(C_j)_*\mu$.

- (i) $C_j$ is the straight-path map with blocks of side $B=2^{K-j}$: $(C_jU)_{(y,\nu)}$ is the ordered product of the $B$ fine links from $By$ to $By+Be_\nu$.
- (ii) $\mu_j$ has the density $V\mapsto\nu_V(D)$ with respect to Haar measure on the links of level $j$, positive and continuous, where $\nu_V$ is the uniform law on the fiber $\{C_j=V\}$ (source, Lemma 116 (i), `:9128–9130`, with $b=B$).
- (iii) In the gauge of Lemma 116 with a marking $l$: $\mu_j$ is the law of the marked links $(U_{l(e)})_e$ under the Wilson measure in which the other $B-1$ links of every path are set to the identity. So the conditional law of part of the level-$j$ links given the rest is a marginal of the Wilson specification on the marked links concerned together with the links off the paths (Lemma 116 (ii), `:9131–9138`).

*Proof.* (i) is the composition of ordered products. (ii) and (iii) are Lemma 116 for the straight-path map with blocks of side $B$; the subsection is written for every $b\ge2$ (`:8521`, `:8940–8941`). $\square$

By (iii) the level-$j$ law is a marginal of the Wilson specification over the integrated links off the paths. Such a marginal can have interactions of every range, so it is not expected to be Markov or of Wilson form in four dimensions; integrating links does not by itself show that every range is present, and neither property is proved here. In two dimensions it is of Wilson form exactly (E4).

**What the source proves about such laws.**

- *Descent* (Theorem 94, `:7840–7861`): for every block-spin map and every gauge-invariant $\mu'$, $\mathcal E'_{n'}(F\circ c)\le(bn/n')^4\mathcal E^c_n(F)$ and $\mathrm{BP}_{\mu'}(n',\varpi')$ implies $\mathrm{BP}_{\mu^c}(n,\varpi'(n'/(bn))^4)$, for $2\le n'\le b(n-2r-1)+1$.
- *Its own assessment* (Remark 97, `:8023–8042`): the strong-coupling results "are proved for Wilson measures and do not apply to these measures as they stand"; "Not proved: the opposite direction". The same in the summary of the section (`:9662–9665`).
- *Haar refinements* (`:8509–8519`; Theorems 110 and 111): if the conditional law given the block variables is the Haar law of the fibers, the split inequality holds for an arbitrary law of the block variables and a tower loses nothing; "the Wilson measure at $\beta\ne0$ is not a refinement".
- *The upward step* (Theorems 100, 101, Corollary 102, `:8160–8253`), conditional on the split inequality for $(\mu_j,c_j)$ at every level.

**Section XIII of the source concerns a different block map**, the projected average $\widehat V_{y,\mu}=P_{2y}\exp A_{y,\mu}$ over the sixteen paths of a block in a tree gauge (Definition 438, `:32939–32946`). For it: the equation $\widehat V_k=c_k$ has exactly one solution, by a contraction with constant $\frac78$, and the Jacobian lies between $\frac1{512}$ and $\frac{3375}{512}$ (Theorem 441, `:33059–33090`); the map to (block variables, remaining links) is an analytic diffeomorphism and the law of the active links given $\widehat V=c$ is the image of $Z(c)^{-1}e^{-\beta_WS(\Gamma(c,z))}\prod_kJ_k^{-1}\,dz$ (Proposition 444, `:33354–33372`). The weight $Z(c)$ is the object whose expansion would describe the law of those block variables. For the projected average the source lists the one-step and multiscale results as not proved (Remark 448, `:33595–33623`) and names "the effective action at every scale with summable one-step errors" among what its route still needs (Remark 449 (c), `:33625–33640`). The sentence I first quoted here belongs to the cut-off average $V^\sharp$: "A one-step expansion of the calm weight $Z_\emptyset(c)$ of $\mathrm{SU}(2)$ as a Gaussian factor times a polymer remainder with the same properties is not proved here" (Remark 630, `:46467–46472`), with missing parts that include the minimizer on the fiber of $V^\sharp$ for every admissible $c$, the mass outside the chart (Remark 365 (a), `:27644–27645`), and a conditioning bound that is available only for Gaussian laws (`:46474–46490`). It is not a statement about $\widehat V$.

**YM-R529 and its audit.** YM-R529 constructs a smooth gauge-equivariant averaging map for one blocking step, whose fiber is a product chart with a finite-range Jacobian and, at small coarse curvature and large $\beta$, a coercive stationary center. The audit YM-R529r (same family, conjectured) keeps these with two scope corrections and records that the source already has the global inverse and the Jacobian law. Both are statements about the fiber of one step. Neither says anything about the law of the block variables, and neither treats a second step.

**The November source.** A keyword search of its Lean files finds blocking inside its construction ("blocking bonds", "blocking energies", a directory `lean/YM/AveragedStep`) and a type `Tower` (`lean/YangMills/FreeFields.lean:48`) that is a tower of curvature jets, not of laws. I did not find a statement about the marginal law of block variables, and I did not read the files; this is not a finding about what that source contains.

### E2. Descent of the split inequality

**Proposition 2.** In a tower of block-spin maps let $C_j=c_{j+1}\circ\dots\circ c_K$, a block-spin map with blocks of side $B=b^{K-j}$ and range $r_j$, and $C_{j-1}=c_j\circ C_j$. Let $n\ge2$, $n'\ge2r_j+2$ and $2\le N\le B(n'-2r_j-1)+1$, with the tori large enough for Theorem 94. If the split inequality $\mathrm S(N,n;C_A,C_B)$ holds for $(\mu_K,C_{j-1})$ on the functions $f\circ C_j$, $f\in\mathcal A^{\mu_j}$ real, then $\mathrm S(n',n;\kappa C_A,\kappa C_B)$ holds for $(\mu_j,c_j)$ with $\kappa=(Bn'/N)^4$.

*Proof.* Let $f\in\mathcal A^{\mu_j}$ be real and $g=f\circ C_j$. By Theorem 94 (i) for the map $C_j$, $g\in\mathcal A^{\mu_K}$ and $\mathcal E^{\mu_K}_N(g)\le\kappa\,\mathcal E^{\mu_j}_{n'}(f)$. Since $C_{j-1}=c_j\circ C_j$ and $\mu_j=(C_j)_*\mu_K$, $\mathbb E_{\mu_K}[g\mid C_{j-1}]=\mathbb E_{\mu_j}[f\mid c_j]\circ C_j$; hence $\mu_K(\operatorname{Var}(g\mid C_{j-1}))=\mu_j(\operatorname{Var}(f\mid c_j))$ and $F_g=F_f$. The split inequality for $g$ reads
$$\frac{\mu_j(\operatorname{Var}(f\mid c_j))}{C_A}+\frac{\mathcal E^{\mu_{j-1}}_n(F_f)}{C_B}\le\mathcal E^{\mu_K}_N(g)\le\kappa\,\mathcal E^{\mu_j}_{n'}(f).\qquad\square$$

The mechanism is one line: the exterior of a cube at level $j$ is a function of the fine exterior of the same cube, and conditioning on less leaves more variance.

**Bookkeeping.** Theorem 114 at the finest level needs $N\ge2Bn$, and the descent needs $N\le B(n'-2r_j-1)+1$, so $n'\ge2n+2r_j+1$: the cube sides of the tower grow like $n_j=2n_{j-1}+2r_j+1$ in place of doubling. For the straight-path map $r_j=1$ in the source's convention. The coarse constant picks up $(n'/(2n))^4=(1+\frac{3}{2n})^4$ per level, whose product over the levels converges. Theorem 101 allows any cube sides. All the fine cubes have sides between $2^Kn_0$ and $2^K(n_0+3)$: one physical cube.

**What it does to the hypotheses at level $j$.**

| at level $j$ | follows from the finest level by descent? | what it needs |
|---|---|---|
| the split inequality | yes (Proposition 2) | the split inequality for (Wilson, composite map) on lifted functions |
| (F) | yes: $\Phi$ at level $j$ dominates the fine $\Phi$ on lifted functions, by the same monotonicity | (F) for (Wilson, composite map) on lifted functions |
| (S), (X), ($\bar{\mathrm X}$) | not established (corrected): $\lVert\Pi_{\mathcal F^{(j)}}h\rVert\le\lVert\Pi_{\mathcal F^{\rm fine}}h\rVert$ holds, but the fine statement applies only to functions centered for the fine cube, and a function centered for the level-$j$ cube need not be (correction 2); not needed, since the split inequality descends directly | a correspondence of the residuals and the geometry, not shown |
| (D) | no; it is not monotone. But it is not needed at level $j$: Theorem 114 is applied at the finest level, where the law is Markov | (D) for (Wilson, composite map) |
| (L) | no; it involves only the coarse law | a layer property of the law of the lines of length $2B$ |
| (H1) | no | the block Poincaré inequality for the top law |

So an inductive argument on the laws is not needed for the split inequality in a straight-path tower (Proposition 2). The statements that are intrinsically about an induced law are (L) and (H1), and both are statements about families of straight Wilson lines under the Wilson measure.

**Corollary 3 (strong coupling).** For the SU(2) Wilson measure with $\alpha_N<1$ and $q^2+\eta<1$ in the notation of the source's Theorem 120 (`main.tex:9397–9420`; in particular for $\beta\le0.0424$ and large cubes, YM-W2), and with the fitting conditions of Proposition 2, the split inequality holds for $(\mu_j,c_j)$ at every level of a straight-path tower, with $C_A=\kappa/((1-\eta)(1-\alpha_N))$ and $C_B=\kappa\,(N/(2Bn))^4/(1-q^2-\eta)$.

*Proof.* Theorem 120 is stated for the straight-path map with blocks of every side $b\ge2$; apply it with $b=2B$ and Proposition 2. $\square$

Its coarse constant does not tend to one, so the product over the levels grows geometrically. The averaged constants of YM-W2 tend to one with the cube side; YM-W2 was written for $b=2$, and for larger $b$ the same three steps should apply with the collar measured in fine layers and the layers of (L) in coarse ones. Not written.

### E3. The level-one law in the Kantorovich form

**Proposition 5.** Let $\mu_1$ be the level-one law of the SU(2) Wilson measure at $\beta$, $\mathfrak c=\beta/4$, and $C^{(1)}_{ee'}$ the Kantorovich influence coefficient of the coarse link $e'$ on the conditional law of $V_e$ given all other coarse links (supremum over configurations). Let $t(\beta)$ be the number of the registration: with $u=\mathfrak c\,a+\mathfrak c\,Au$ on the links off the paths ($A$ the partner counts inside that set, $a$ the numbers of marked partners) and the marking by last links,
$$t=\mathfrak c\,M_0+\mathfrak c\sum_kA_{lk}u_k\quad\text{at a marked link }l,\qquad M_0=3 .$$
If $t<1$ and the full chain series of the comparison converges (it does when $18\mathfrak c<1$, that is $\beta<\frac29$, which covers the range used here), then $\sup_e\sum_{e'\ne e}C^{(1)}_{ee'}\le t$, and the same for the column sums. In particular the sums are at most $\frac12$ for $\beta\le0.221090$. (First printed as $\beta\le0.2211$, a rounding of the root upward; at $0.2211$ the majorant exceeds $\frac12$.) (The registration stated the weaker bound $t/(1-t)$; the sharper one was noticed in writing the proof.)

*Proof.* By Proposition 1 (iii) the conditional law of $V_e$ given the other coarse links is the marginal at $l(e)$ of the Wilson specification on $W=\{l(e)\}\cup E'_0$ with the other marked links frozen. In the proof of the source's Lemma 117 (i) (`main.tex:9212–9225`), with $V=W$, $A=\{l(e)\}$ and $j=l(e')$, the Kantorovich distance is at most $\delta\sum_{m\ge0}(\mathbf C^m\mathbf c)(l(e))$, a sum over chains of consecutive partners from $l(e)$ through $W$ to $l(e')$ with weight $\mathfrak c$ per step. Summing over $e'$ counts, with these weights, all chains from $l(e)$ that end at another marked link; call the sum $T$. The number $t$ counts the chains from $l(e)$ whose intermediate links are all in $E'_0$ and which end at any marked link, $u$ being the generating function of the chains inside $E'_0$ that end at a marked link. Let $r\le t$ be the part of $t$ from the chains that end at $l(e)$ itself. Cutting a chain at its first return to $l(e)$ gives $T=(t-r)+rT$, so $T=(t-r)/(1-r)\le t$ when $t\le1$. The series converges when $\mathfrak c$ times the spectral radius of $A$ is below one. The chains through $E'_0$ are counted symmetrically and $r$ is the same for every marked link, so the column sums obey the same bound. $\square$

**Numbers** (`block-laws-output.txt`, part B). The 56 classes off the paths have 14 to 18 partners inside that set (spectral radius $16.583$) and 0 to 3 marked partners.

| $\beta$ | 0.02 | 0.05 | 0.08 | 0.1 | 0.12 | 0.15 | 0.18 | 0.2 | 0.21 | 0.22 |
|---|---|---|---|---|---|---|---|---|---|---|
| $t$ | 0.0158 | 0.0425 | 0.0737 | 0.0975 | 0.1245 | 0.1735 | 0.2423 | 0.3167 | 0.3775 | 0.4830 |
| $18\,\mathfrak c$ (Wilson law) | 0.09 | 0.225 | 0.36 | 0.45 | 0.54 | 0.675 | 0.81 | 0.90 | 0.945 | 0.99 |

$t/\mathfrak c\to3$ as $\beta\to0$; $t=\frac12$ between $\beta=0.221090$ and $0.2211$ (the review's independent directed integer iteration, from the 96 plaquettes of the period-two cell: $t(0.221090)\in[0.499995949972,0.499995949982]$, $t(0.2211)\in[0.500159568725,0.500159568736]$; my program prints the root as $0.221090$), and $t=\frac13$ at $\beta=0.2032$; the series of $u$ converges for $\beta<0.2412$. The higher endpoint is where this majorant fails to give $\frac12$; it is no lower bound on the actual influence.

**The level-two law** (part C; blocks of side four, period-four cell, 1008 classes off the paths). With the last link of each path marked, $t=0.0880$ at $\beta=0.1$ and $0.2218$ at $0.2$, a little below level one. With the second link marked no two marked links are partners, $t/\mathfrak c\to0$, and $t=0.0030$, $0.0133$, $0.0846$ at $\beta=0.05$, $0.1$, $0.2$; at small $\beta$, $t\approx18\,\mathfrak c^2$.

**What it gives, and what it does not.** With Proposition 5 the level-one law is in Dobrushin's uniqueness regime with a constant between a sixth and a third of that of the Wilson law, and the proof of Lemma 117 applies to its specification with $t$ in the place of $\xi$ and the kernel $C^{(1)}$ in the place of the nearest-partner count. Lemma 116 does not use the Wilson form of the density, so the second blocking step can be treated like the first. I have not written this out, and Proposition 2 makes it unnecessary for a straight-path tower. Its use is as the model of the statement that a tower with another block map would need at each level: a bound on the influence matrix of the induced law, uniform in the conditioning. The bound itself does not improve when iterated: its leading term $3\mathfrak c$ comes from marked links that share a plaquette and is the same at every level, although the true dependence is of order $\beta^4$ (E5).

### E4. The exact control

**Proposition 4.** For the two-dimensional Z2 gauge law with weight $\prod_p(1+\tau\sigma_p)$ on a torus of even side, and the straight-path map with blocks of side $b$, the law of the block variables is the law with weight $\prod_P(1+\tau^{b^2}\sigma_P)$ on the coarse torus.

*Proof.* Expand the weight in sets $S$ of plaquettes: $\prod_p(1+\tau\sigma_p)=\sum_S\tau^{\lvert S\rvert}\prod_{\ell\in\partial S}U_\ell$, with $\partial S$ the boundary modulo two. Sum over the fine links at fixed block variables. A link off the paths kills every $S$ whose boundary contains it. On a path, with the product of its links fixed, the sum kills every $S$ whose boundary contains some links of the path and not all. The surviving $S$ have their boundary on the coarse lines and are unions of whole coarse cells, each of $b^2$ plaquettes, and the term of such an $S$ is $\tau^{b^2\lvert S\rvert_{\rm coarse}}\prod_{P\in S}\sigma_P(V)$. $\square$

*Check* (`block-laws-output.txt`, part A). All $2^{32}$ configurations of the $4\times4$ torus are enumerated; for each of the 256 coarse configurations the weight is proportional to $\prod_P(1+\tau^4\sigma_P)$ as a polynomial in $\tau$, in integer arithmetic. With $\tau^2$ or $\tau^3$ the identity fails for 224 configurations.

So in the control the level-$k$ law is the Wilson law at $\tau^{4^k}$, the theorem of YM-AXP, which holds for every $\tau$, applies at every level with the same bound $18/n'$, and the induced laws flow to the product law at every coupling. In four dimensions the same expansion leaves every surface whose boundary lies on the coarse lines, not only the flat ones, so the law is not of Wilson form; the flat surface gives the leading term.

### E5. The statement to attack at strong coupling

Proposition 5 is the Kantorovich form and it is far from sharp. In the character expansion the term of lowest order that couples coarse links is the flat surface of four fine plaquettes spanning one coarse plaquette, with weight $a_1(\beta)^4$, $a_1=I_2(\beta)/I_1(\beta)\approx\beta/4$. The statement of the right strength is:

> **(P1').** There are $\beta_0>0$ and $C$ such that for $\beta\le\beta_0$ the level-one law of the SU(2) Wilson measure is the Gibbs measure of a gauge-invariant interaction $\Phi=(\Phi_X)$ on connected sets $X$ of coarse plaquettes, with $\Phi_P(V)=\log\bigl(1+2a_1(\beta)^4\operatorname{tr}V_P+\dots\bigr)$ for one plaquette and
> $$\sup_e\sum_{X\ni e}e^{\lvert X\rvert}\,\lVert\Phi_X\rVert_\infty\le C\beta^4,\qquad\sup_e\sum_{e'\ne e}C^{(1)}_{ee'}\le C\beta^4 .$$

That is closeness to the Wilson law at $\beta_1=4a_1(\beta)^4\approx\beta^4/64$, in a norm that controls maximal correlations through Dobrushin's theorem. It is plausible wherever the polymer expansion of the fiber integral converges; I have not computed a radius. The Kantorovich form gives row sums at most $\frac12$ up to $0.221090$ but with $3\mathfrak c$ where (P1') has $C\beta^4$: at $\beta=0.1$, $0.098$ against a quantity of order $10^{-5}$.

For ($\bar{\mathrm X}$) at level one, that is for the pair (level-one law, next map), neither form is needed: by Proposition 2 it follows from the Wilson measure with the factor-four map. (P1') matters for a different reason: it measures how fast the induced laws leave the family of gauge laws with a coupling, which is the subject of E6.

### E6. Weak coupling: why I think the straight-path tower degenerates

This subsection is a heuristic.

1. *Perimeter decay.* A coarse plaquette at level $j$ is a Wilson loop of side $B=2^{K-j}$ in fine units. At weak coupling its expectation carries the factor of the self-energy of its four sides; to lowest order this is $\exp(-\mathrm{const}\cdot B/\beta)$ with a constant of order one (about $1.5$ for SU(2) from the lattice Coulomb self-energy, quoted from memory). A rigorous upper bound of perimeter type for Wilson loops in pure lattice gauge theories is attributed to Simon and Yaffe (1982); I did not open it. At strong coupling the area law gives a faster decay, which is E4 and E5.
2. *Consequence for the laws.* For $B$ beyond a multiple of $\beta$ every coarse loop has a small expectation, and the level-$j$ law is close to the product of Haar measures. Along the tuning $\beta_K$ grows by about $0.26$ per level for SU(2) (one loop) and $B$ doubles, so all but the lowest $\log_2\beta_K+O(1)$ levels are in this regime. A gap in this step (from the review): closeness of every bounded marginal to the product law would not control conditional influences uniformly in the volume. For example, $N$ uniform signs conditioned on their product being $+1$ are i.i.d. uniform on every proper subset, yet the law is at total variation $\frac12$ from the product law and each sign is determined by the others.
3. *Consequence for the chain.* Where the coarse law is close to a product, the step from it is close to a Haar refinement: (X) is small, the coarse constant is close to one, and the block Poincaré inequality of the coarse law holds with a constant of order one. By the source's Theorem 100, the best constant $C_A$ of a level and the best block Poincaré constant $\varpi'$ of that level satisfy $1/\varpi'-C_B/\varpi_c\le C_A\le1/\varpi'$ ((ii) and (iii)), and the constant of (F) is at least $C_A$. With harmless coarse data, $C_B/\varpi_c$ of order one, the fiber inequality at the crossover level is therefore as strong as the block Poincaré inequality for the law of lines of length of order $\beta_K$, with cubes of the full physical size. The tower has moved the problem from spacing $a_K$ to spacing of order $\beta_Ka_K$ and has changed the Wilson measure into a law that is not of Wilson form. It has not carried it to a fixed physical scale.
4. *What a tower needs instead.* A block map whose induced laws stay informative: close, in a norm that controls influence matrices uniformly in the conditioning, to gauge laws at the running coupling. Averaging maps are built for this; the source's projected average and the map of YM-R529 are of this kind. For them Proposition 2 still holds (Theorem 94 is general), but Lemma 116 does not: the block variable is no longer one link in a gauge, the fiber is the object of the source's Section XIII, and the first step of its expansion is open (Remarks 448 and 449 for the projected average; Remark 630 for the cut-off average).

If this reading is right, the averaged route with the straight-path map is a device for a bounded number of levels near the lattice scale, and the question for the route is whether its estimates, ($\bar{\mathrm X}$) and (F), can be proved for an averaging map.

**Added after YM-AM1.** The source states the deterministic form of item 1 itself, and I had missed it: its Proposition 350 (`main.tex:26331–26339`) gives SU(2) fields in the tree gauge whose fine action is $s\sin^2\frac\pi{2s}\le\frac{\pi^2}{4s}$ times the coarse action of the straight-path map at scale $s=2^k$, and concludes that this map "does not compose across scales". That phrase concerns a curvature comparison that is not uniform in the scale; algebraically the composite of straight-path maps is a straight-path map (Proposition 1 (i)), and the deterministic example gives no probability estimate for the induced law (review of YM-AM1). The coefficient quoted from memory in item 1 is confirmed by the exact free-field sums of YM-AM1 (the variance of the angle of the $b\times b$ loop is $I_{\rm s}(b)/\kappa$ with $I_{\rm s}(b)/b\to1.011$).

### E7. Registration, predictions, reproduction

| # | prediction | outcome |
|---|---|---|
| A | the two-dimensional identity holds for all 256 coarse configurations | held |
| B1 | $t/\mathfrak c\to3$ | held |
| B2 | threshold $t=\frac12$ between $\beta=0.17$ and $0.21$ | **failed**: $0.22109$ (first printed as $0.2211$) |
| C1 | side four, last links: $t/\mathfrak c\to3$, and $t$ below part B at every $\beta$ of the table | held |
| C2 | side four, middle links: $t/\mathfrak c\to0$ | held |
| C3 | side four, middle links: $t<0.01$ at $\beta=0.1$ | **failed**: $0.0133$ |

By the registered rule for part C, the middle marking is cited as evidence that the law approaches a product law only if it lowers $t$ by a factor of ten at $\beta=0.1$. The factor is $7.3$ there ($14$ at $\beta=0.05$, $3.7$ at $0.2$), so by the rule it is not cited as such; the numbers are in E3.

Reproduce, from `Rust/exact-transfer`: `cargo run --release --example ym_l1_block_laws` (about 30 seconds, one core). Output: `ledger/evidence/YM-L1/block-laws-output.txt`.

## Review corrections (December 19, 2026; Codex review `notes/YM-L1r-tower-descent-review.md`, branch `ym/YM-L1r-codex-tower-descent-review`, tip `4e5b7d9b`)

Applied under packet R-COR (tracker name `claude-opus55-rcor`) after checking each point; none was rejected. The review accepts Proposition 2 and Corollary 3 via the source's Theorem 94 (i) with the fitting conditions ($n'\ge2r_j+2$, $2\le N\le B(n'-2r_j-1)+1$, tori that fit), the descent of (F) by nested conditioning, the chain decomposition of Proposition 5 for the convergent series, and the two-dimensional Z2 identity of Proposition 4.

1. **Fitting conditions** (Result 2, 3, Corollary 3). Corollary 3 now states the fitting conditions of Proposition 2.
2. **The descent of (S), (X), ($\bar{\mathrm X}$) is withdrawn** (Result 2, table of E2, Labels). The row read "yes: $\lVert\Pi_{\mathcal F^{(j)}}h\rVert\le\lVert\Pi_{\mathcal F^{\rm fine}}h\rVert$". Projection nesting is true, but the fine bound applies to functions centered for the fine cube, and the centered spaces need not agree. The review's counterexample, which I checked: in a product law with independent nonconstant centered marks $X,Y$, let the touched set of the level-$j$ cube, pulled back, be $\{X,Y\}$ and that of the fine cube $\{X\}$ (the fine cube touches only some of the paths). Then $Y$ is centered given the exterior of the former but measurable given the exterior of the latter, so the fine inequality says nothing about it, while the level-$j$ inequality must bound its projection on the exterior. Proposition 2 uses the full lifted function and is unaffected, so the split inequality still descends and the conclusions of Result 2 about what is needed below the finest level stand.
3. **Endpoint of Proposition 5** (Result 4, E3, E5, E7). "$t\le\frac12$ up to $\beta=0.2211$" becomes $\beta\le0.221090$: the review's directed integer iteration gives $t(0.221090)<\frac12<t(0.2211)$, and my own output prints the root as $0.221090$; the note had rounded it upward. Also "If $t\le1$" becomes "if $t<1$ and the full chain series converges" (at $t=1$ the formula needs $r<1$ and convergence; $18\mathfrak c<1$ gives it in the range used), and "the chain series converges for $\beta<0.2412$" now names the series of $u$, to keep it apart from the full series.
4. **Marginals and range** (Result 1, E1). "It is not a Wilson measure and not a field with a nearest-neighbor specification" and "has interactions of every range …, so it is not Markov and not of Wilson form" overstated what integrating links shows; they now say this is expected, not proved.
5. **Weak-coupling heuristic** (E6, item 2). The review's example of signs conditioned on their product is added: closeness of bounded marginals to a product law does not control conditional influences uniformly in the volume. E6 remains a heuristic.
6. **Remark 630 and Proposition 350** (Result 6, E1, E6; from the Codex review of YM-AM1, `ym/YM-AM1r-codex-fiber-review`, tip `11a67a5a`, checked at the source). Remark 630 (`main.tex:46467–46495`) concerns the SU(2) one-step expansion for the cut-off average $V^\sharp$, not the projected average; for the latter the source's Remarks 448 and 449 list what is open. The sentences of Result 6, E1 and E6 item 4 that attributed Remark 630 to the projected average are corrected. In the E6 paragraph on Proposition 350, "does not compose across scales" is glossed as a curvature comparison, not a failure of algebraic composition.
7. **YM-SYN1, the bullet "Added after YM-L1"**. It states only the descent of the split inequality, which the review accepts, not the withdrawn descent of (S), (X), ($\bar{\mathrm X}$). Its label "(conjectured, no second reader)" is updated, and one sentence says that it does not use the withdrawn row.

8. **Status lines** (Labels, "Not done", "Resume here"). "No reader of another family for Propositions 1, 2, 4, 5 and Corollary 3 … should be read by someone else before it is relied on" and "Proposition 2 is the statement to check first" are replaced by the review's outcome.

Not adopted here: Section 2 of the review, a new conditional derivation (YM-W2 for every straight-path factor $b$, and a schedule $n_j=2n_{j-1}+3$ with bounded $C_A$ and uniformly bounded suffix products of $C_B$ at each fixed $\beta<\frac29$). The review asks for its own cross-family check before use; Result 3 points to it.

## Not done / not checked

- Propositions 1, 2, 4, 5 and Corollary 3 were read by a Codex reviewer (above). Under the truth standard they remain conjectured.
- YM-W2 for blocks of side larger than two; the decay lemma and Theorems 118 to 120 for the specification of the level-one law; (P1').
- Everything in E6: no estimate of a Wilson loop was made or checked here, and the perturbative constant and the reference are from memory.
- The November source was searched, not read. Sections XII and XIII of the Hexagon source were read at the cited lines only; the proofs of Theorems 441 and 444 were not read.
- (L) and (H1) for the laws of long lines at weak coupling; the block maps of Section XIII and of YM-R529 in the role of $c$.

## Questions for the PI

1. Proposition 2 and Corollary 3 belong at the head of the Codex list next to YM-W2: they change link 8 of YM-SYN1, and they are short.
2. E6 bears on the assessment of the route. If you and Ernest want it tested before the assessment, the cheapest test is not a proof: the expectation of the coarse plaquette of the straight-path map at $b=2$ and $b=4$ in existing SU(2) configurations at $\beta$ near $2.3$, against the fine plaquette. It needs no new GPU work if stored configurations exist.
3. If the route is kept, the next mathematical question is ($\bar{\mathrm X}$) for an averaging map in the free field, where the block variable is linear and everything is a Gaussian computation of the kind already done in YM-LEM7.

## Resume here

Proposition 2 and Corollary 3 have been read and accepted by the Codex review, with the fitting conditions (December 19 correction; the sentence here first called Proposition 2 "the statement to check first"). Next: a cross-family check of the review's Section 2, which carries Corollary 3 with the averaged constants (YM-W2 for general $b$) and would close the strong-coupling tower; or E6, which decides whether the straight-path tower is worth closing.
