# YM-R112. The seed implies an area law for the electric flux in boxes with large transverse sides, with a logarithmic loss

Claude Fable 5.2 (tracker name `claude-fable52-pi`), December 9 and 10, 2026. Packet: [tasks/YM-R112.md](../tasks/YM-R112.md). Status: a paper proof whose central lemma is kernel-checked; reviewed on December 9 by a Codex session ([YM-R112r](YM-R112r-codex-review.md), accept with corrections) and by a Grok 4.7 session ([YM-R112g](YM-R112g-grok-review.md), correct with corrections; its own search for counterexamples found none). The corrections are applied in this version; Section 6 lists them. Everything is conditional on the seed, which is open; nothing here bears on whether the seed holds.

## Result

For periodic $SU(2)$ Wilson lattice gauge theory at any $\beta>0$, write $F(x)=\log Z(x)$ for the box with sides $x=(x_1,x_2,x_3,x_4)$ and $\kappa(n)=2F(n,2n,2n,2n)-F(2n,2n,2n,2n)$ for the short-side cost of the program.

1. **Costs grow at most like the transverse area (Lemma 1).** For every $n$ and all $a,b\ge0$,
$$2F(n,2n,\ell_3,\ell_4)-F(2n,2n,\ell_3,\ell_4)\ \le\ \Big(\frac{\ell_3}n-1\Big)\Big(\frac{\ell_4}n-1\Big)\,\kappa(n),\qquad \ell_3=2^{a+1}n,\ \ell_4=2^{b+1}n .$$
No hypothesis on $\kappa(n)$ is needed.
2. **Area law in wide tubes (Theorem 2).** Let $\ell_3=2^{a+1}n$, $\ell_4=2^{b+1}n$ with $a,b\ge0$ (so both transverse sides are at least $2n$), and suppose $(\ell_3/n-1)(\ell_4/n-1)\,\kappa(n)\le\frac1{19}$. Then the four conclusions of [YM-R107b](YM-R107b-seed-implies-tube-area-law.md) hold with a constant $c\ge c(\frac1{19})>3.57$, each in its own geometry. On the lattices $2^mn\times2^{m+1}n\times\ell_3\times\ell_4$, $m\ge0$: the ratio $\rho$ of the partition functions with one unit and with no unit of electric flux through the second direction satisfies $-\log\rho\ge3.57\cdot4^m\ge1.78\,x_1x_2/n^2$, and the vortex ratio satisfies $0<1-Z^v/Z\le2e^{-1.78\,x_1x_2/n^2}$. On the spatial torus $L\times\ell_3\times\ell_4$, $L=2^{m+1}n$, the energy of one unit of flux is at least $1.75\,L/n^2$. On the lattices $L\times L\times\ell_3\times\ell_4$, for $1\le T\le L$ and $1\le R\le L/2$: $\langle W(R\times T)\rangle\le9^{T/L}e^{-1.78\,RT/n^2}$. "String tension at least $1.78/n^2$" below means this coefficient of the area in the finite-volume flux free energy; no limit and no equality of tensions is claimed.
3. **Under the seed (Corollary 3).** Suppose $\kappa(t)\le\kappa_0\le\frac1{80}$ at one $t$ and put $\theta=40\kappa_0\le\frac12$. Then $\kappa(2^kt)\le\frac1{40}\theta^{2^k}$ for all $k$ (the kernel-checked recurrence). Let $\ell_3,\ell_4\le\Lambda$ be dyadic multiples of $t$. Item 2 applies with $n=2^kt$ **provided that $2n\le\min(\ell_3,\ell_4)$** and $\theta^{2^k}\le2\cdot4^kt^2/\Lambda^2$; the second condition holds for some
$$n\ \le\ 2t\,\max\Big\{1,\ \frac{\log\big(\Lambda^2/(2t^2)\big)}{\log(1/\theta)}\Big\} .$$
So in a box whose transverse sides are at least twice that $n$ and whose large plane has sides $(x_1,2x_1)$, $x_1$ a dyadic multiple of $n$, the flux free energy has an area coefficient of at least
$$\frac{1.78}{n^2}\ \ge\ \frac{0.44\,\log^2(1/\theta)}{t^2\,\log^2\big(\Lambda^2/(2t^2)\big)}\qquad\text{when }\Lambda^2\ge2t^2/\theta .$$
Keeping the dependence of the constant of YM-R107b on the cost improves this to a single logarithm (an observation of the review YM-R112r; Section 6): if the scale is chosen from $2^k\ge2\log(\Lambda^2/(2t^2))/\log(1/\theta)$ and still fits, the coefficient is at least $\log^2(1/\theta)\big/\big(16\,t^2\log(\Lambda^2/(2t^2))\big)$. On the boxes $(L,2L,2L,2L)$ this gives a lower bound of the order of $L^2/\log L$ for the flux free energy, where the cube recurrence alone gives a multiple of $L$. No upper bound is proved.
4. **Thin transverse sides, and what is not known.** If one transverse side is smaller than twice the scale that the other side needs, item 3 does not apply as it stands (the first version of this note overlooked this; see Section 6). The review gives a paper argument for that case. The picture of a dilute gas of flux lines suggests that some dependence on the transverse sides is in the nature of the quantity, $\rho\approx\tanh\big(C\ell_3\ell_4e^{-\sigma x_1x_2}\big)$; this is a heuristic and is used for nothing. Whether the loss can be reduced to the additive $\log(\ell_3\ell_4)$ that it suggests is the open question O1 of YM-R107b in the form given in Section 4.

## Labels

| Statement | Label |
|---|---|
| Lemma 1, as a statement about a function $F$ of four side lengths with the hypotheses (P), nonnegative costs and (M) | **kernel-checked**: `YMR112.cost_growth` and `YMR112.tube_seed` in `ledger/evidence/YM-R112/CostGrowth.lean` (Lean 4.35.0, mathlib `56a0058`, offline container; axioms `propext`, `Classical.choice`, `Quot.sound`; transcript `CostGrowth.check.txt`). Rederived independently by the two reviews. The hypotheses for the Wilson theory are paper lemmas (next rows) |
| The three facts: nonnegative costs, the exchange identity, and the recurrence $\kappa(2n)\le40\kappa(n)^2$ | kernel-checked as abstract statements in `formal/YMFormal` (`doubling_cost_nonneg`, `cost_swap`, `box_short_recurrence`); their hypotheses for the Wilson theory (the trace structure and the symmetry of $Z$) are the paper lemmas of the manuscript and of YM-R107 |
| The transfer representation of the Wilson partition function in every direction, and the charged-transfer identity behind the Wilson-loop bound of YM-R107b | **source-claims** (the manuscript and YM-R107) |
| Fact (M); Lemma 1, Theorem 2 and Corollary 3 for the Wilson theory, with the stated conditions and geometries | **conjectured** by the rule of the program for paper proofs; derived independently by the review YM-R112r and by a Grok 4.7 session, conditional on the source-claims of the row above |
| The two improvements of Section 6 (a single logarithm; thin transverse sides) | **conjectured**: paper arguments of the review, read line by line by the author of this note |
| The picture of Section 4 and the proposed bound on the vortex free energy | **conjectured**; the gas picture is motivation only |
| The exact check of Section 5 and the review's test on Gaussian models | **reproduced** by the programs named; they test the lemma and its sharpness on models with the same abstract structure, not the Wilson theory |
| The seed at a physical scale; an area law in infinite volume | not addressed here (open) |

## 1. What is used

$Z(x)>0$ is the partition function of the periodic box with sides $x\in\mathbb N^4$, $F=\log Z$, $D_i$ doubles the side $i$, and $p_i(x)=2F(x)-F(D_ix)$ is the cost of doubling side $i$.

- **(T) Trace structure.** For each direction $i$ and fixed other sides, $Z=\operatorname{Tr}\mathsf T^{x_i}$ with $\mathsf T$ nonnegative and trace class (reflection positivity of the Wilson action; Lemma 1 of [YM-R107](YM-R107-twisted-tube-seed.md) without the twist, or the manuscript). Hence $p_i(x)\ge0$ (`doubling_cost_nonneg`).
- **(P) Symmetry.** $F$ is invariant under permutations of the four sides.
- **(X) Exchange identity.** For $i\ne j$: $p_i(D_jx)=2p_i(x)-2p_j(x)+p_j(D_ix)$. Both sides equal $2F(D_jx)-F(D_iD_jx)$; this is `cost_swap`. With $p_j\ge0$: $p_i(D_jx)\le2p_i(x)+p_j(D_ix)$.
- **(M) Monotonicity in the own side.** $p_i(D_ix)\le p_i(x)$. *Proof.* With the eigenvalues $\lambda_k\ge0$ of $\mathsf T$, $t\mapsto\log\sum_k\lambda_k^t$ is finite and convex on $[1,\infty)$ ($\mathsf T$ is trace class, and the sum is a sum of exponentials of linear functions of $t$; zero eigenvalues contribute nothing). Since $2t=\frac23t+\frac13\cdot4t$, $F(2t)\le\frac23F(t)+\frac13F(4t)$ in the variable $t=x_i$, that is $2F(2t)-F(4t)\le2F(t)-F(2t)$. $\square$

## 2. The lemma

**Lemma 1.** Fix $n\ge1$ and put $Q(a,b)=p_1\big(n,2n,2^{a+1}n,2^{b+1}n\big)$ for $a,b\ge0$, so that $Q(0,0)=\kappa(n)$. Then
$$Q(a,b)\ \le\ (2^{a+1}-1)(2^{b+1}-1)\,\kappa(n).$$

*Proof.* Let $x=(n,2n,\ell_3,\ell_4)$ with $\ell_3=2^{a+1}n$, $\ell_4=2^{b+1}n$. By (X) with $(i,j)=(1,3)$,
$$Q(a+1,b)=p_1(D_3x)\le2Q(a,b)+p_3(2n,2n,\ell_3,\ell_4).$$
In the last term the side 3 is the one that is doubled, and its length $\ell_3$ is $n$ doubled $a+1$ times. By (M), applied $a+1$ times, $p_3(2n,2n,\ell_3,\ell_4)\le p_3(2n,2n,n,\ell_4)$, and by (P) (exchange the coordinates 1 and 3) $p_3(2n,2n,n,\ell_4)=p_1(n,2n,2n,\ell_4)=Q(0,b)$. So
$$Q(a+1,b)\le2Q(a,b)+Q(0,b),$$
and by induction on $a$, $Q(a,b)\le(2^{a+1}-1)Q(0,b)$. The same argument in the side 4 (with $a=0$) gives $Q(0,b+1)\le2Q(0,b)+Q(0,0)$, hence $Q(0,b)\le(2^{b+1}-1)Q(0,0)$. $\square$

The bound is extensive in the transverse area, $Q\le(\ell_3/n-1)(\ell_4/n-1)\kappa(n)<\ell_3\ell_4\kappa(n)/n^2$, which is the right order: the cost is, to first order, twice the weight of the excited states of the transfer operator at time $n$, and that weight is proportional to the volume of the slice when the excitations are a dilute gas. Section 5 shows that the growth $2^{a+b}$ is attained exactly by a dilute gas and that the constant of the lemma is within a factor of four of the best possible.

## 3. Area law in wide tubes, and under the seed

**Theorem 2.** Let $n\ge1$, $a,b\ge0$, $\ell_3=2^{a+1}n$, $\ell_4=2^{b+1}n$, and assume $(2^{a+1}-1)(2^{b+1}-1)\kappa(n)\le\frac1{19}$. Then the conclusions 1 to 4 of YM-R107b hold with $c(\kappa')\ge c(\frac1{19})=3.572\ldots$ in the place of $c(\kappa)$, where $\kappa'=2F(n,2n,\ell_3,\ell_4)-F(2n,2n,\ell_3,\ell_4)$, each in the geometry stated there: the flux ratio and the vortex ratio on the lattices $2^mn\times2^{m+1}n\times\ell_3\times\ell_4$, $m\ge0$; the flux energy on the spatial torus $L\times\ell_3\times\ell_4$ with $L=2^{m+1}n$; the Wilson loops on the lattices $L\times L\times\ell_3\times\ell_4$ with $1\le T\le L$, $1\le R\le L/2$.

*Proof.* By Lemma 1, $\kappa'=Q(a,b)\le\frac1{19}$. This is the hypothesis of YM-R107b, whose statement is for arbitrary transverse sides $\ell_3,\ell_4$; $c$ is decreasing on $(0,\frac1{19}]$. $\square$

**Corollary 3.** Assume $\kappa(t)\le\kappa_0\le\frac1{80}$ and put $\theta=40\kappa_0$. Then:

(a) $\kappa(2^kt)\le\frac1{40}\theta^{2^k}$ for every $k\ge0$.

(b) Let $\ell_3,\ell_4$ be dyadic multiples of $t$ with $2t\le\ell_3,\ell_4\le\Lambda$, and let $k\ge0$ be such that $2^{k+1}t\le\min(\ell_3,\ell_4)$ and $\theta^{2^k}\le2\cdot4^kt^2/\Lambda^2$. Then Theorem 2 applies with $n=2^kt$.

(c) Such a $k$ exists with $2^kt\le2t\max\{1,\log(\Lambda^2/(2t^2))/\log(1/\theta)\}$, provided that this number does not exceed $\frac12\min(\ell_3,\ell_4)$.

*Proof.* (a) `box_short_recurrence` gives $\kappa(2n)\le40\varepsilon^2$ whenever $\kappa(n)\le\varepsilon\le\frac1{80}$ in all four directions, and by (P) the four short-side costs are equal. With $\varepsilon_k=\frac1{40}\theta^{2^k}$: $\varepsilon_0=\kappa_0$, $\varepsilon_k\le\frac1{80}$ because $\theta\le\frac12$, and $40\varepsilon_k^2=\varepsilon_{k+1}$. (b) With $n=2^kt$: $(\ell_3/n-1)(\ell_4/n-1)\kappa(n)<\frac{\Lambda^2}{4^kt^2}\cdot\frac1{40}\theta^{2^k}\le\frac{2}{40}=\frac1{20}<\frac1{19}$. (c) If $\Lambda^2\le2t^2/\theta$, $k=0$ satisfies the condition of (b). Otherwise let $k\ge1$ be the least integer with $2^k\ge\log(\Lambda^2/(2t^2))/\log(1/\theta)$; then $\theta^{2^k}\le2t^2/\Lambda^2\le2\cdot4^kt^2/\Lambda^2$, and $2^k<2\log(\Lambda^2/(2t^2))/\log(1/\theta)$. $\square$

So under the seed, in a box whose transverse sides are at most $\Lambda$ and at least $2n$, with $n\le2t\max\{1,\log(\Lambda^2/(2t^2))/\log(1/\theta)\}$, the area coefficient of the flux free energy is at least $1.78/n^2$: it decays at most like the inverse square of the logarithm of the transverse area (and at most like the inverse logarithm by the improvement of Section 6). The November form of the seed ($\kappa\le\frac1{45}$) should give the same statement with the constants of its own recurrence; this was not worked out.

**Remark (cubes).** Let $L=2^jt$ and $\Lambda=2L$. On the box $(L,2L,2L,2L)$ take $n=2^kt$ with the $k$ of Corollary 3 (c), or $k=j$ if that $k$ exceeds $j$ (at $n=L$ the hypothesis of Theorem 2 is the cube cost itself). Then $x_1=L=2^mn$ with $m=j-k$, and $-\log\rho\ge3.57\,(L/n)^2$ with $n$ of the order of $t\log(L/t)$ for large $L/t$; the improvement of Section 6 gives the order $(L/t)^2/\log(L/t)$. The cube recurrence alone gives a lower bound of the order of $L/t$. These are lower bounds; no upper bound on the flux free energy is proved.

**Remark (infinite transverse volume).** At a fixed large plane the theorem gives no positive area coefficient in the limit $\ell_3,\ell_4\to\infty$: the admissible scale $n$ eventually exceeds $x_1$. This is a limitation of the estimates and determines nothing about the limit of $\rho$ (Section 4 says what one may expect). A Wilson loop in infinite volume could be reached from Theorem 2 only through a comparison of the loop in a box of transverse size $\Lambda$ with the loop in infinite volume, with an error much smaller than the bound itself; no such comparison is proved here, and a spectral gap by itself does not supply one.

## 4. The transverse entropy, and the correct form of the open question

The quantity $\rho$ is the ratio of the traces of the transfer operator over the states with one unit and with no unit of electric flux through the second direction, on the spatial torus $x_2\times\ell_3\times\ell_4$ at time extent $x_1$. A state with one unit of flux has a flux line that winds the second direction, with an energy of about $\sigma x_2$, and it can be placed anywhere in the transverse plane. In a dilute gas of such lines the parity of their number is the flux, so one expects
$$\rho\approx\tanh\bar N,\qquad \frac{Z^v}{Z}=\frac{1-\rho}{1+\rho}\approx e^{-2\bar N},\qquad\bar N\approx C\,\ell_3\ell_4\,e^{-\sigma x_1x_2}.$$
This is a heuristic picture: identifying the gauge theory with such a gas is not proved. If it is right, the vortex free energy $\delta=\log Z-\log Z^v\approx2\bar N$ is proportional to the transverse area, $-\log\rho\approx\sigma x_1x_2-\log(C\ell_3\ell_4)$ as long as $\bar N\le1$, and a bound of the form $-\log\rho\ge cx_1x_2-C'$ with $C'$ independent of the transverse sides cannot hold once $\ell_3\ell_4\gg e^{\sigma x_1x_2}$. (I wrote the question in that stronger form to three hosted models on December 9; two of the answers pointed at this, one with an abstract model that violates it only on boxes with sides below the seed scale.)

The open question O1 of YM-R107b should accordingly read: **under the seed, prove $\delta(x)\le C\,\ell_3\ell_4\,e^{-c\,x_1x_2/t^2}$ on all dyadic boxes**, that is, the vortex free energy per unit of transverse area decays like the exponential of the area of the dual plane. In the language of that note this is $\delta(D_jx)\le2\delta(x)\,(1+\text{small})$ for the transverse doublings, which needs the purity costs with and without the vortex to agree to the precision of $\delta$. Theorem 2 is weaker: it gives $\delta\le4e^{-1.78x_1x_2/n^2}$ with $n$ growing like the logarithm of the transverse area.

## 5. An exact check of Lemma 1

`ledger/evidence/YM-R112/cost_growth.rs` evaluates both sides of Lemma 1 on two families of functions that have the abstract structure (T), (P):

- a gas with one excitation per unit of slice volume, $Z(x)=\prod_{i}\big(1+u^{x_i}\big)^{V/x_i}$ with $V=x_1x_2x_3x_4$ and $0<u<1$, which is, in each direction, the trace of the powers of a tensor product of $2\times2$ nonnegative diagonal matrices;
- a model with surface terms, $Z(x)=R^{V}+2\sum_{i<j}D^{x_ix_j}$ with integers $1<R<D<R^2$ (the form of the abstract model that one hosted answer proposed).

Run on December 9, 2026 (`rustc -O cost_growth.rs`, double precision with log-sum-exp; output `cost_growth.txt`, last line `ALL CHECKS PASSED`): for $0\le a,b\le4$, with $n\in\{1,2,4\}$ and three values of $u$ for the gas and $n\in\{1,2\}$ and three pairs $(R,D)$ for the model with surface terms, the ratio of $Q(a,b)$ to the bound of the lemma never exceeds one, and the three consequences that the proof uses (nonnegative costs, the exchange identity, monotonicity) hold at every box up to rounding (violations below $10^{-15}$ in units of $\max(|F|,1)$). The program does not test the trace representation itself; for these two families it holds by construction.

- For the gas the cost is exactly extensive, $p_1(x)=x_2x_3x_4\,[2\log(1+u^{x_1})-\log(1+u^{2x_1})]$, so $Q(a,b)=2^{a+b}\kappa(n)$ and the ratio is $2^{a+b}/\big((2^{a+1}-1)(2^{b+1}-1)\big)$: $1$, $\frac23$, $\frac49$, $\frac{16}{49}$, $\frac{64}{225}$ at $(a,b)=(0,0),(0,1),(1,1),(2,2),(3,3)$, as printed. It tends to $\frac14$. So the lemma is an equality at $a=b=0$, its growth $2^{a+b}$ is exact for a dilute gas, and its constant is within a factor of four of the best possible.
- For the model with surface terms the cost decreases when the transverse sides grow (the surface terms lose against the volume term), so the ratio is far below one. At $n=2$ the seed costs of this family are below the resolution of double precision and print as zero, so those rows test nothing (a remark of the review).

The comparison of the ratio with one leaves out the cases with $Q(0,0)\le10^{-12}$. The review's own test (exact rational arithmetic on Gaussian models with a mass, 29 comparisons at $n\in\{1,2,4\}$) does not have this limitation.

## 6. After the reviews

**Reviews.** [YM-R112r](YM-R112r-codex-review.md) (a Codex session; rederivation, replay of the check, an independent test on exact four-dimensional Gaussian models: all 29 comparisons satisfy Lemma 1): accept with corrections. [YM-R112g](YM-R112g-grok-review.md) (a Grok 4.7 session; rederivation and a search of 8,224 models with the abstract structure for a ratio above one: none; its largest ratio with $a+b\ge1$ is $\frac23$): correct with corrections. Both confirm Lemma 1, fact (M), the citations of the formal statements, the availability of YM-R107b at arbitrary transverse sides, and Corollary 3 (a) to (c) with their stated conditions.

**What was wrong in the first version (commit `884a0b6`).**

1. *The summary dropped a condition.* Item 3 of the Result said that Theorem 2 applies for all transverse sides between $2t$ and $\Lambda$. Theorem 2 needs both transverse sides to be at least $2n$. With $\ell_3=2t$ the only admissible scale is $n=t$, and for $\ell_4$ large the cost exceeds $\frac1{19}$: the review's example is a Gaussian model on $1\times2\times2\times16$ with seed cost $0.0078<\frac1{80}$ and rectangular cost $0.0623>\frac1{19}$. The Result now carries the condition. Corollary 3 (b) and (c) had it.
2. *Geometries.* The flux and vortex bounds are on the lattices $(L/2)\times L\times\ell_3\times\ell_4$, the Wilson-loop bound on $L\times L\times\ell_3\times\ell_4$, the energy on the spatial torus $L\times\ell_3\times\ell_4$. The Result and Theorem 2 now say so.
3. *The heuristic was stated as a fact.* "Unavoidable" and "false in any confining theory" are replaced by conditional statements.
4. Smaller points: the domain of the convexity in (M); $3.57\cdot4^m\ge1.78\,x_1x_2/n^2$ is an inequality; the ranges of the check.

**Two improvements from the review** (its section "Two repairs using the same estimates"; paper arguments of the reviewer, read by me and not checked by a third party).

- *A single logarithm.* Write $A=\Lambda^2/(2t^2)$, $u=\log(1/\theta)$, $r=\log A/u$, and let $s$ be the least power of two with $s\ge\max(1,2r)$. If $n=ts$ fits ($2n\le\min(\ell_3,\ell_4)$) and $x_1=2^mn$, the cost $z$ of the wide box satisfies $z\le\frac1{20}e^{-us/2}$, and since $c(z)\ge\log(1/z)$ on $(0,\frac1{19}]$, the area coefficient of the flux free energy is at least $c(z)/(2n^2)\ge u/(4t^2s)\ge u^2/(16\,t^2\log A)$ when $2r\ge1$. So the loss is one inverse logarithm of the transverse area, not two. This answers question 3 below.
- *Thin transverse sides.* The review extends the short-side recurrence to boxes in which a transverse side is held fixed once it has reached its final length (two, three or four active directions; constants $1$, $2.01$, $4.05$, $8.22$ as in the kernel-checked proof), and obtains $p_1(n,2n,\ell_3,\ell_4)\le\frac{\theta^{s}}{40}\prod_{j=3,4}\max(1,\ell_j/n-1)$ for all dyadic $\ell_3,\ell_4\ge2t$ and every $n=ts$, without the condition $2n\le\ell_j$. With YM-R107b this would give the conclusions of item 3 for all dyadic transverse sides. It is a paper derivation; the kernel-checked recurrence is for four active directions only.

**Kernel check of Lemma 1** (December 10). `ledger/evidence/YM-R112/CostGrowth.lean` states the lemma for an arbitrary $F:\mathbb N^4\to\mathbb R$ under the hypotheses `Hyp` (invariance under the exchange of the first side with the third and with the fourth; nonnegative costs of the third and fourth sides; monotonicity of those costs in their own side) and proves `cost_growth` and `tube_seed`. It compiles in an offline container (Lean 4.35.0, mathlib `56a0058`), and both statements depend on `propext`, `Classical.choice` and `Quot.sound` only (`CostGrowth.check.txt`). The exchange identity is proved there by `ring`. The trace structure and the convexity behind (M) are not formalized.

## Not done, not checked

- The two improvements of Section 6 have not been checked by a second party, and the extension of the recurrence to frozen sides is not kernel-checked.
- The hypotheses (T) and (P) for the Wilson theory are taken from the manuscript and from YM-R107; they were not re-derived here.
- The constants of Corollary 3 are those of the recurrence in `formal/YMFormal/ShortSide.lean` ($\frac1{80}$ and 40). The form with $\frac1{45}$ of the November source was not worked out.
- Nothing is proved about infinite transverse volume, about the corrected question of Section 4, or about $SU(N)$ with $N\ge3$.
- The literature was not searched for this consequence of a purity seed; the transverse entropy of a flux line is standard physics.

## Questions put to the reviewers, and their answers

1. Is step "(M) applied $a+1$ times, then (P)" in the proof of Lemma 1 correct as written, in particular the identification $p_3(2n,2n,n,\ell_4)=Q(0,b)$? *Both: yes. In general $p_{\pi i}(\pi x)=p_i(x)$ for a permutation $\pi$ of the sides, and the transposition of the first and third sides fixes the doubled box.*
2. Does YM-R107b need anything of $\ell_3,\ell_4$ beyond what its statement says (for example in Lemma A or in the Wilson-loop step)? *Both: no. The two transverse sides are arbitrary and fixed; only the first two enter the sector symmetry. The Wilson-loop bound is on the square plane $L\times L$, the flux bound on $(L/2)\times L$.*
3. Can the multiplicative loss be reduced with the same tools, for example by applying the two-direction recurrence at a scale $n$ that depends on $m$? *The Codex review: yes, to one inverse logarithm, by keeping the dependence of the constant on the cost (Section 6). The Grok session: with Lemma 1, the recurrence and a constant in YM-R107b that is not allowed to grow, the inverse square of the logarithm is the limit, because the gas of Section 5 forces the factor of the area and the recurrence then forces $n$ of the order of $t\log(\Lambda/t)$. The two answers are consistent: the gain comes from the growth of $c(z)$ as $z\to0$.*
