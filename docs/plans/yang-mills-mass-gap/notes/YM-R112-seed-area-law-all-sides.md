# YM-R112. The seed implies an area law for the electric flux at all dyadic transverse sides of at least twice the seed scale, with a logarithmic loss

Claude Fable 5.2 (tracker name `claude-fable52-pi`), December 9 and 10, 2026. Packet: [tasks/YM-R112.md](../tasks/YM-R112.md). Status: a paper proof whose two lemmas are kernel-checked as statements about a real function of four side lengths. The first version (`884a0b6`) was reviewed on December 9 by a Codex session ([YM-R112r](YM-R112r-codex-review.md), accept with corrections) and by a Grok 4.7 session ([YM-R112g](YM-R112g-grok-review.md), correct with corrections). The third version (`c8c1287`), with Lemma 2 and its kernel check, was reviewed on December 10 by a second Codex session ([YM-R112r2](YM-R112r2-codex-review.md), accept with corrections: no fatal or substantive finding, two corrections of wording, applied here). Section 7 says what changed between the versions. Everything is conditional on the seed, which is open; nothing here bears on whether the seed holds.

## Result

For periodic $SU(2)$ Wilson lattice gauge theory at any $\beta>0$, write $F(x)=\log Z(x)$ for the box with sides $x=(x_1,x_2,x_3,x_4)$, $p_1(x)=2F(x)-F(2x_1,x_2,x_3,x_4)$ for the cost of doubling the first side, and $\kappa(n)=p_1(n,2n,2n,2n)$ for the short-side cost of the program.

1. **Costs grow at most like the transverse area (Lemma 1).** For every $n$ and all $a,b\ge0$,
$$p_1(n,2n,\ell_3,\ell_4)\ \le\ \Big(\frac{\ell_3}n-1\Big)\Big(\frac{\ell_4}n-1\Big)\,\kappa(n),\qquad \ell_3=2^{a+1}n,\ \ell_4=2^{b+1}n .$$
No hypothesis on $\kappa(n)$ is needed.
2. **The recurrence survives when transverse sides stop growing (Lemma 2).** Suppose $\kappa(t)\le\kappa_0\le\frac1{80}$ at one $t$ and put $\theta=40\kappa_0\le\frac12$. Let $\ell_3,\ell_4$ be dyadic multiples of $t$, each at least $2t$. Then for every $k\ge0$, with $n=2^kt$,
$$p_1\big(n,2n,\min(2n,\ell_3),\min(2n,\ell_4)\big)\ \le\ \frac{\theta^{2^k}}{40},$$
and therefore, by Lemma 1 applied to one side at a time,
$$p_1(n,2n,\ell_3,\ell_4)\ \le\ \max\Big\{1,\frac{\ell_3}n-1\Big\}\,\max\Big\{1,\frac{\ell_4}n-1\Big\}\,\frac{\theta^{2^k}}{40}.\tag{$\star$}$$
3. **Area law (Theorem 3).** Whenever the right side of $(\star)$ is at most $\frac1{19}$, the four conclusions of [YM-R107b](YM-R107b-seed-implies-tube-area-law.md) hold at the scale $n$ with a constant $c\ge c(\frac1{19})>3.57$, each in its own geometry. On the lattices $2^mn\times2^{m+1}n\times\ell_3\times\ell_4$, $m\ge0$: the ratio $\rho$ of the partition functions with one unit and with no unit of electric flux through the second direction satisfies $-\log\rho\ge3.57\cdot4^m\ge1.78\,x_1x_2/n^2$, and the vortex ratio satisfies $0<1-Z^v/Z\le2e^{-1.78\,x_1x_2/n^2}$. On the spatial torus $L\times\ell_3\times\ell_4$, $L=2^{m+1}n$, the energy of one unit of flux is at least $1.75\,L/n^2$. On the lattices $L\times L\times\ell_3\times\ell_4$, for $1\le T\le L$ and $1\le R\le L/2$: $\langle W(R\times T)\rangle\le9^{T/L}e^{-1.78\,RT/n^2}$.
4. **The scale (Corollary 4).** If in addition $\ell_3,\ell_4\le\Lambda$, the right side of $(\star)$ is at most $\frac1{20}$ as soon as $\theta^{2^k}\le2\cdot4^kt^2/\Lambda^2$, and this holds for some
$$n=2^kt\ \le\ 2t\,\max\Big\{1,\ \frac{\log\big(\Lambda^2/(2t^2)\big)}{\log(1/\theta)}\Big\} .$$
So for **all** dyadic transverse sides between $2t$ and $\Lambda$, in every box whose large plane has sides $(x_1,2x_1)$ with $x_1$ a dyadic multiple of that $n$, the coefficient of the area in the flux free energy is at least
$$\frac{1.78}{n^2}\ \ge\ \frac{0.44\,\log^2(1/\theta)}{t^2\,\log^2\big(\Lambda^2/(2t^2)\big)}\qquad\text{when }\Lambda^2\ge2t^2/\theta .$$
Keeping the dependence of the constant of YM-R107b on the cost (an observation of the review YM-R112r) gives, at a scale at most twice as large, a coefficient of at least
$$\frac{\log^2(1/\theta)}{16\,t^2\,\log\big(\Lambda^2/(2t^2)\big)}\qquad\text{when }\Lambda^2\ge2t^2/\sqrt\theta .$$
On the boxes $(L,2L,2L,2L)$ this is a lower bound of the order of $(L/t)^2/\log(L/t)$ for the flux free energy, where the cube recurrence alone guarantees only a multiple of $L/t$. No upper bound is proved.
5. **What is not known.** "Coefficient of the area" means a lower bound on $-\log\rho/(x_1x_2)$ in finite volume; no limit and no equality of tensions is claimed, and nothing is proved in infinite transverse volume. The picture of a dilute gas of flux lines suggests that some dependence on the transverse sides is in the nature of the quantity, $\rho\approx\tanh\big(C\ell_3\ell_4e^{-\sigma x_1x_2}\big)$; this is a heuristic and is used for nothing. Whether the loss can be reduced to the additive $\log(\ell_3\ell_4)$ that it suggests is the open question O1 of YM-R107b in the form given in Section 5.

## Labels

| Statement | Label |
|---|---|
| Lemma 1, as a statement about a function $F$ of four side lengths with the hypotheses (P), nonnegative costs and (M) | **kernel-checked**: `YMR112.cost_growth` and `YMR112.tube_seed` in `ledger/evidence/YM-R112/CostGrowth.lean`; the one-side forms with arbitrary other sides are `YMR112W.grow3` and `YMR112W.grow4` in `SeedAllWidths.lean` |
| Lemma 2 and $(\star)$, as statements about a function $F$ of four side lengths with the hypotheses (P), nonnegative costs, (M) and (S) | **kernel-checked**: `YMR112W.recurrence_step`, `YMR112W.frozen_recurrence`, `YMR112W.seed_all_widths`, `YMR112W.tube_seed_all` in `ledger/evidence/YM-R112/SeedAllWidths.lean` |
| Both files | Lean 4.35.0, mathlib `56a0058`, offline container; axioms `propext`, `Classical.choice`, `Quot.sound`; transcripts `CostGrowth.check.txt` and `SeedAllWidths.check.txt` |
| Nonnegative costs, the exchange identity, the sharp one-doubling estimate, and the recurrence $\kappa(2n)\le40\kappa(n)^2$ | kernel-checked as abstract statements in `formal/YMFormal` (`doubling_cost_nonneg`, `cost_swap`, `doubling_cost_sharp`, `box_short_recurrence`). The review YM-R112r2 points to a second record for the Wilson box itself: `YM.GraphWilson.native_costs` in `ledger/evidence/YM-R56/WilsonRecursion.lean` (nonnegative cost and the estimate with $\frac{29}{50}$ on every axis with positive side); I have not audited that file for this note |
| The transfer representation of the Wilson partition function in every direction, its invariance under permutations of the sides, and the charged-transfer identity behind the Wilson-loop bound of YM-R107b | **source-claims** (the manuscript and YM-R107) |
| Fact (M); Lemmas 1 and 2, Theorem 3 and Corollary 4 for the Wilson theory | **conjectured** by the rule of the program for paper proofs: the abstract statements are kernel-checked, their hypotheses for the Wilson theory rest on the source-claims of the row above, and Theorem 3 rests on YM-R107b (reviewed, its abstract inequality kernel-checked) |
| The coefficient with a single logarithm in item 4 | **conjectured**: arithmetic from $(\star)$ and the formula for $c$; the idea is the first review's, the derivation of Section 4 is mine and was redone by the review YM-R112r2 |
| The picture of Section 5 and the proposed bound on the vortex free energy | **conjectured**; the gas picture is motivation only |
| The exact check of Section 6 and the tests of the two reviews | **reproduced** by the programs named; they test Lemma 1 and its sharpness on models with the same abstract structure, not the Wilson theory |
| The seed at a physical scale; an area law in infinite volume | not addressed here (open) |

## 1. What is used

$Z(x)>0$ is the partition function of the periodic box with sides $x\in\mathbb N^4$, $F=\log Z$, $D_i$ doubles the side $i$, and $p_i(x)=2F(x)-F(D_ix)$ is the cost of doubling side $i$.

- **(T) Trace structure.** For each direction $i$ and fixed other sides, $Z=\operatorname{Tr}\mathsf T^{x_i}$ with $\mathsf T$ nonnegative and trace class (reflection positivity of the Wilson action; Lemma 1 of [YM-R107](YM-R107-twisted-tube-seed.md) without the twist, or the manuscript). Hence $p_i(x)\ge0$ (`doubling_cost_nonneg`).
- **(P) Symmetry.** $F$ is invariant under permutations of the four sides. Consequently $p_{\pi i}(\pi x)=p_i(x)$ for every permutation $\pi$.
- **(X) Exchange identity.** For $i\ne j$: $p_i(D_jx)=2p_i(x)-2p_j(x)+p_j(D_ix)$. Both sides equal $2F(D_jx)-F(D_iD_jx)$; this is `cost_swap`. With $p_j\ge0$: $p_i(D_jx)\le2p_i(x)+p_j(D_ix)$.
- **(M) Monotonicity in the own side.** $p_i(D_ix)\le p_i(x)$. *Proof.* With the eigenvalues $\lambda_k\ge0$ of $\mathsf T$, $t\mapsto\log\sum_k\lambda_k^t$ is finite and convex on $[1,\infty)$ ($\mathsf T$ is trace class, and the sum is a sum of exponentials of linear functions of $t$; zero eigenvalues contribute nothing). Since $2t=\frac23t+\frac13\cdot4t$, $F(2t)\le\frac23F(t)+\frac13F(4t)$ in the variable $t=x_i$, that is $2F(2t)-F(4t)\le2F(t)-F(2t)$. $\square$ (The review YM-R112r gives a second proof: with the weights $w_k=\lambda_k^t/Z(t)$ and $S_q=\sum_kw_k^q$, the claim is $S_4\ge S_2^3$, which is Jensen's inequality for the cube.)
- **(S) The sharp one-doubling estimate.** If $p_i(x)\le\frac19$ then $p_i(D_ix)\le\frac{29}{50}\,p_i(x)^2$. This is `doubling_cost_sharp`, a consequence of (T); it is the estimate that drives the recurrence of the program.

## 2. The cost grows at most like the transverse area

**Lemma 1.** Fix $n\ge1$ and put $Q(a,b)=p_1\big(n,2n,2^{a+1}n,2^{b+1}n\big)$ for $a,b\ge0$, so that $Q(0,0)=\kappa(n)$. Then
$$Q(a,b)\ \le\ (2^{a+1}-1)(2^{b+1}-1)\,\kappa(n).$$

*Proof.* Let $x=(n,2n,\ell_3,\ell_4)$ with $\ell_3=2^{a+1}n$, $\ell_4=2^{b+1}n$. By (X) with $(i,j)=(1,3)$,
$$Q(a+1,b)=p_1(D_3x)\le2Q(a,b)+p_3(2n,2n,\ell_3,\ell_4).$$
In the last term the side 3 is the one that is doubled, and its length $\ell_3$ is $n$ doubled $a+1$ times. By (M), applied $a+1$ times, $p_3(2n,2n,\ell_3,\ell_4)\le p_3(2n,2n,n,\ell_4)$, and by (P) (exchange the coordinates 1 and 3) $p_3(2n,2n,n,\ell_4)=p_1(n,2n,2n,\ell_4)=Q(0,b)$. So
$$Q(a+1,b)\le2Q(a,b)+Q(0,b),$$
and by induction on $a$, $Q(a,b)\le(2^{a+1}-1)Q(0,b)$. The same argument in the side 4 (with $a=0$) gives $Q(0,b+1)\le2Q(0,b)+Q(0,0)$, hence $Q(0,b)\le(2^{b+1}-1)Q(0,0)$. $\square$

**One side at a time.** The argument does not use the lengths of the sides that it does not touch: for arbitrary $x_2,x_4$,
$$p_1(n,x_2,2^{a+1}n,x_4)\le(2^{a+1}-1)\,p_1(n,x_2,2n,x_4),$$
and likewise in the fourth side for arbitrary $x_2,x_3$ (`grow3`, `grow4`). This form is used in Section 3.

The bound is extensive in the transverse area, $Q\le(\ell_3/n-1)(\ell_4/n-1)\kappa(n)<\ell_3\ell_4\kappa(n)/n^2$, which is the right order: the cost is, to first order, twice the weight of the excited states of the transfer operator at time $n$, and that weight is proportional to the volume of the slice when the excitations are a dilute gas. Section 6 shows that the growth $2^{a+b}$ is attained exactly by a dilute gas and that the constant of the lemma is within a factor of four of the best possible.

## 3. The recurrence with transverse sides held fixed

Lemma 1 starts from the cube cost $\kappa(n)$, so by itself it needs both transverse sides to be at least $2n$. If one transverse side is short and the other long, the scale that the long side needs does not fit into the short one. (The first version of this note overlooked this; both reviews found it.) The review YM-R112r proposed the remedy: run the recurrence with a transverse side held fixed once it has reached its final length. With the symmetry (P) this takes one elementary step.

**Step (enlarging one side).** Let $x$ be a box with $x_i=n$ and $x_j=2n$ for some $j\ne i$, and suppose $p_i(x)\le\frac19$. Then
$$p_i(D_jx)\ \le\ 2\,p_i(x)+\tfrac{29}{50}\,p_i(x)^2 .$$

*Proof.* By (X) and (T), $p_i(D_jx)\le2p_i(x)+p_j(D_ix)$. In the box $D_ix$ the sides $i$ and $j$ both have length $2n$, so the box is invariant under their exchange, and by (P) $p_j(D_ix)=p_i(D_ix)$. By (S), $p_i(D_ix)\le\frac{29}{50}p_i(x)^2$. $\square$

The two sides of $x$ other than $i$ and $j$ play no role. This is the difference from the proof of the formal recurrence `short_side_recurrence`, which does not assume (P) and therefore carries a bound for all four directions through a class of boxes; with (P) the recurrence closes on the single number $p_i$, and sides that are not enlarged may have any length.

**Lemma 2.** Suppose $\kappa(t)\le\kappa_0\le\frac1{80}$ and put $\theta=40\kappa_0$. Let $\ell_3,\ell_4$ be dyadic multiples of $t$, each at least $2t$. For $k\ge0$ and $n=2^kt$ put $d_j(n)=\min(2n,\ell_j)$, $j=3,4$. Then
$$p_1\big(n,2n,d_3(n),d_4(n)\big)\ \le\ \varepsilon_k:=\frac{\theta^{2^k}}{40},\qquad\text{and}\qquad p_1(n,2n,\ell_3,\ell_4)\le\max\Big\{1,\frac{\ell_3}n-1\Big\}\max\Big\{1,\frac{\ell_4}n-1\Big\}\,\varepsilon_k .$$

*Proof.* Induction on $k$. For $k=0$ the box is $(t,2t,2t,2t)$ and $\varepsilon_0=\kappa_0$. Note that $0\le\varepsilon_k\le\frac1{80}$ and $40\varepsilon_k^2=\varepsilon_{k+1}$.

Let the bound hold at $n=2^kt$ and write $E=\varepsilon_k$, $P=p_1(n,2n,d_3,d_4)\le E$.

- Enlarge the second side (the step with $j=2$): $p_1(n,4n,d_3,d_4)\le2E+\frac{29}{50}E^2\le2.01\,E$.
- The third side. If $\ell_3\ge4n$ then $d_3=2n$, and the step with $j=3$ gives $p_1(n,4n,4n,d_4)\le2(2.01E)+\frac{29}{50}(2.01E)^2\le4.05\,E$. Otherwise $\ell_3\le2n$ (the sides are dyadic multiples of $t$), $d_3=\ell_3$, and the side stays as it is.
- The fourth side, in the same way: at most $8.22\,E$ if it is enlarged.

In every case $p_1\big(n,4n,d_3(2n),d_4(2n)\big)\le8.22\,E\le\frac19$, and (S) gives $p_1\big(2n,4n,d_3(2n),d_4(2n)\big)\le\frac{29}{50}(8.22E)^2\le40E^2=\varepsilon_{k+1}$.

For the second inequality, a transverse side with $\ell_j\le2n$ equals $d_j(n)$ already; a side with $\ell_j\ge4n$ is reached from $d_j(n)=2n$ by the one-side form of Lemma 1, at the price of the factor $\ell_j/n-1$. $\square$

With both transverse sides fixed from the start the lemma is a two-direction recurrence of the kind proved in YM-R107 (there with the constant $\frac{12}5$ and the threshold $\frac1{19}$); with none fixed it is the recurrence of the program. The constants $2.01$, $4.05$, $8.22$ are those of the kernel-checked proof `short_side_recurrence`, and the abstract form of the lemma is `frozen_recurrence`.

## 4. Area law at all transverse sides

**Theorem 3.** Assume the seed $\kappa(t)\le\kappa_0\le\frac1{80}$, let $\ell_3,\ell_4\ge2t$ be dyadic multiples of $t$, $n=2^kt$, and assume that the right side of $(\star)$ is at most $\frac1{19}$. Then the conclusions 1 to 4 of YM-R107b hold with $c(z)\ge c(\frac1{19})=3.572\ldots$ in the place of $c(\kappa)$, where $z=p_1(n,2n,\ell_3,\ell_4)$, each in the geometry stated there: the flux ratio and the vortex ratio on the lattices $2^mn\times2^{m+1}n\times\ell_3\times\ell_4$, $m\ge0$; the flux energy on the spatial torus $L\times\ell_3\times\ell_4$ with $L=2^{m+1}n$; the Wilson loops on the lattices $L\times L\times\ell_3\times\ell_4$ with $1\le T\le L$, $1\le R\le L/2$.

*Proof.* By Lemma 2, $z\le\frac1{19}$. This is the hypothesis of YM-R107b, whose statement is for arbitrary transverse sides (confirmed by both reviews); $c$ is decreasing on $(0,\frac1{19}]$. $\square$

Here $c(z)=\log(2/y)-\log(1+y^2)-\frac{17}{25}z$ with $y=e^z-1$, the constant of YM-R107b.

**Corollary 4.** Assume the seed, let $\ell_3,\ell_4$ be dyadic multiples of $t$ with $2t\le\ell_3,\ell_4\le\Lambda$, and write $A=\Lambda^2/(2t^2)$, $u=\log(1/\theta)$, $r=\log A/u$.

(a) If $\theta^{2^k}\le2\cdot4^kt^2/\Lambda^2$, then the right side of $(\star)$ is at most $\frac1{20}$ and Theorem 3 applies with $n=2^kt$.

(b) The condition of (a) holds for $k=0$ if $A\le1/\theta$, and otherwise for the least $k$ with $2^k\ge r$, for which $n<2tr$. With this $n$ the coefficient of the area is at least $1.78/n^2$, and for $A\ge1/\theta$ this is at least $0.44\,u^2/(t^2\log^2A)$.

(c) Let $s=2^k$ be the least power of two with $s\ge\max\{1,2r\}$ and $n=ts$. Then the right side of $(\star)$ is at most $\frac1{20}e^{-us/2}$, and the coefficient of the area is at least $u/(4t^2s)$; for $2r\ge1$ this is at least $u^2/(16\,t^2\log A)$.

*Proof.* Write $M$ for the right side of $(\star)$, so that $z\le M$ by Lemma 2. Each of its first two factors is at most $\max\{1,\Lambda/n-1\}$. If $\Lambda\ge2n$ their product is less than $\Lambda^2/n^2=2A/4^k$; if $\Lambda<2n$ it is one.

(a) In the first case $M<\frac{2A}{4^k}\cdot\frac{\theta^{2^k}}{40}\le\frac{2A}{4^k}\cdot\frac{4^k}{40A}=\frac1{20}$; in the second $M=\varepsilon_k\le\frac1{80}$.

(b) If $A\le1/\theta$ then $\theta\le1/A=2t^2/\Lambda^2$, which is the condition of (a) at $k=0$. Otherwise $r>1$, the least $k$ with $2^k\ge r$ is at least one and satisfies $2^k<2r$, and $\theta^{2^k}\le\theta^r=1/A\le2\cdot4^kt^2/\Lambda^2$. The coefficient is $c(z)/(2n^2)\ge1.786/n^2$, because $-\log\rho\ge c(z)4^m$ and $x_1x_2=2\cdot4^mn^2$. For $A>1/\theta$, $n<2tr$ gives $1.78/n^2>0.445\,u^2/(t^2\log^2A)$; for $A=1/\theta$, $n=t$ and $r=1$.

(c) In the first case $M<\frac{A}{20s^2}e^{-us}\le\frac1{20}Ae^{-us}\le\frac1{20}e^{-us/2}$, because $us\ge2\log A$; in the second $M=\frac1{40}e^{-us}$. On $(0,\frac1{19}]$ one has $c(z)\ge\log(1/z)$: since $y\le ze^z$ and $\log(1+y^2)\le y^2$, $c(z)-\log(1/z)\ge\log2-\frac{42}{25}z-y^2>0$. As $0<z\le M$ (the cost is positive in the Wilson theory, YM-R107b), $c(z)\ge\log(1/z)\ge us/2$, and the coefficient is at least $c(z)/(2t^2s^2)\ge u/(4t^2s)$. If $2r\ge1$ then $s<4r$, and $u/(4t^2s)>u/(16t^2r)=u^2/(16t^2\log A)$. $\square$

So under the seed, for all dyadic transverse sides between $2t$ and $\Lambda$, the coefficient of the area in the flux free energy decays at most like the inverse of the logarithm of the transverse area. The November form of the seed ($\kappa\le\frac1{45}$) should give the same statement with the constants of its own recurrence; this was not worked out.

**Remark (cubes).** Let $L=2^jt$ and $\Lambda=2L$. On the box $(L,2L,2L,2L)$ take the scale of (c), or $n=L$ if that scale exceeds $L$ (at $n=L$ the cost is $\kappa(L)\le\varepsilon_j$). Then $x_1=L=2^mn$, and for large $L/t$ the flux free energy is at least $c(z)(L/n)^2\ge\frac{u}{2s}(L/t)^2$, of the order of $(L/t)^2/\log(L/t)$. The cube recurrence alone guarantees $\log(1/\kappa(L))\ge\log40+uL/t$, a lower bound of the order of $L/t$; the logarithm itself may be larger (in the model with surface terms of Section 6 it grows like $L^4$, as the review YM-R112r2 observes). These are lower bounds; no upper bound on the flux free energy is proved.

**Remark (infinite transverse volume).** At a fixed large plane the theorem gives no positive coefficient in the limit $\ell_3,\ell_4\to\infty$: the scale $n$ eventually exceeds $x_1$. This is a limitation of the estimates and determines nothing about the limit of $\rho$ (Section 5 says what one may expect). A Wilson loop in infinite volume could be reached from Theorem 3 only through a comparison of the loop in a box of transverse size $\Lambda$ with the loop in infinite volume, with an error much smaller than the bound itself; no such comparison is proved here, and a spectral gap by itself does not supply one.

## 5. The transverse entropy, and the form of the open question

The quantity $\rho$ is the ratio of the traces of the transfer operator over the states with one unit and with no unit of electric flux through the second direction, on the spatial torus $x_2\times\ell_3\times\ell_4$ at time extent $x_1$. A state with one unit of flux has a flux line that winds the second direction, with an energy of about $\sigma x_2$, and it can be placed anywhere in the transverse plane. In a dilute gas of such lines the parity of their number is the flux, so one expects
$$\rho\approx\tanh\bar N,\qquad \frac{Z^v}{Z}=\frac{1-\rho}{1+\rho}\approx e^{-2\bar N},\qquad\bar N\approx C\,\ell_3\ell_4\,e^{-\sigma x_1x_2}.$$
This is a heuristic picture: identifying the gauge theory with such a gas is not proved. If it is right, the vortex free energy $\delta=\log Z-\log Z^v\approx2\bar N$ is proportional to the transverse area, $-\log\rho\approx\sigma x_1x_2-\log(C\ell_3\ell_4)$ as long as $\bar N\le1$, and a bound of the form $-\log\rho\ge cx_1x_2-C'$ with $C'$ independent of the transverse sides cannot hold once $\ell_3\ell_4\gg e^{\sigma x_1x_2}$. (I wrote the question in that stronger form to three hosted models on December 9; two of the answers pointed at this, one with an abstract model that violates it only on boxes with sides below the seed scale.)

The open question O1 of YM-R107b should accordingly read: **under the seed, prove $\delta(x)\le C\,\ell_3\ell_4\,e^{-c\,x_1x_2/t^2}$ on all dyadic boxes**, that is, the vortex free energy per unit of transverse area decays like the exponential of the area of the dual plane. In the language of that note this is $\delta(D_jx)\le2\delta(x)\,(1+\text{small})$ for the transverse doublings, which needs the purity costs with and without the vortex to agree to the precision of $\delta$. Theorem 3 is weaker: it gives $\delta\le4e^{-c(z)x_1x_2/(2n^2)}$ with $n$ growing like the logarithm of the transverse area. The Grok review looked for a model with the full abstract structure that violates the proposed bound and found none; it proved nothing in either direction.

## 6. An exact check of Lemma 1

`ledger/evidence/YM-R112/cost_growth.rs` evaluates both sides of Lemma 1 on two families of functions that have the abstract structure (T), (P):

- a gas with one excitation per unit of slice volume, $Z(x)=\prod_{i}\big(1+u^{x_i}\big)^{V/x_i}$ with $V=x_1x_2x_3x_4$ and $0<u<1$, which is, in each direction, the trace of the powers of a tensor product of $2\times2$ nonnegative diagonal matrices;
- a model with surface terms, $Z(x)=R^{V}+2\sum_{i<j}D^{x_ix_j}$ with integers $1<R<D<R^2$ (the form of the abstract model that one hosted answer proposed).

Run on December 9, 2026 (`rustc -O cost_growth.rs`, double precision with log-sum-exp; output `cost_growth.txt`, last line `ALL CHECKS PASSED`): for $0\le a,b\le4$, with $n\in\{1,2,4\}$ and three values of $u$ for the gas and $n\in\{1,2\}$ and three pairs $(R,D)$ for the model with surface terms, the ratio of $Q(a,b)$ to the bound of the lemma never exceeds one, and the three consequences that the proof uses (nonnegative costs, the exchange identity, monotonicity) hold at every box up to rounding (violations below $10^{-15}$ in units of $\max(|F|,1)$). The program does not test the trace representation itself; for these two families it holds by construction.

- For the gas the cost is exactly extensive, $p_1(x)=x_2x_3x_4\,[2\log(1+u^{x_1})-\log(1+u^{2x_1})]$, so $Q(a,b)=2^{a+b}\kappa(n)$ and the ratio is $2^{a+b}/\big((2^{a+1}-1)(2^{b+1}-1)\big)$: $1$, $\frac23$, $\frac49$, $\frac{16}{49}$, $\frac{64}{225}$ at $(a,b)=(0,0),(0,1),(1,1),(2,2),(3,3)$, as printed. It tends to $\frac14$. So the lemma is an equality at $a=b=0$, its growth $2^{a+b}$ is exact for a dilute gas, and its constant is within a factor of four of the best possible.
- For the model with surface terms the cost decreases when the transverse sides grow (the surface terms lose against the volume term), so the ratio is far below one. At $n=2$ the seed costs of this family are below the resolution of double precision and print as zero, so those rows test nothing (a remark of the review).

The comparison of the ratio with one leaves out the cases with $Q(0,0)\le10^{-12}$. The review's own test (exact rational arithmetic on Gaussian models with a mass, 29 comparisons at $n\in\{1,2,4\}$) does not have this limitation. Lemma 2 has no numerical check of its own; its abstract statement is kernel-checked.

## 7. Reviews, and what changed between the versions

**Reviews of the first version (`884a0b6`, December 9).** [YM-R112r](YM-R112r-codex-review.md) (a Codex session; rederivation, replay of the check, an independent test on exact four-dimensional Gaussian models: all 29 comparisons satisfy Lemma 1): accept with corrections. [YM-R112g](YM-R112g-grok-review.md) (a Grok 4.7 session; rederivation and a search of 8,224 models with the abstract structure for a ratio above one: none; its largest ratio with $a+b\ge1$ is $\frac23$): correct with corrections. Both confirm Lemma 1, fact (M), the citations of the formal statements, the availability of YM-R107b at arbitrary transverse sides, and the corollary of the first version with its stated conditions.

**What was wrong in the first version.**

1. *The summary dropped a condition.* The Result said that the area law holds for all transverse sides between $2t$ and $\Lambda$, on the strength of Lemma 1 alone. Lemma 1 needs both transverse sides to be at least $2n$. With $\ell_3=2t$ the only scale it admits is $n=t$, and for $\ell_4$ large the cost then exceeds $\frac1{19}$: the review's example is a Gaussian model on $1\times2\times2\times16$ with seed cost $0.0078<\frac1{80}$ and rectangular cost $0.0623>\frac1{19}$; the Grok review gives a gas with the same effect. The statement of the first version was therefore unproved for thin transverse sides.
2. *Geometries.* The flux and vortex bounds are on the lattices $(L/2)\times L\times\ell_3\times\ell_4$, the Wilson-loop bound on $L\times L\times\ell_3\times\ell_4$, the energy on the spatial torus $L\times\ell_3\times\ell_4$.
3. *The heuristic was stated as a fact.* "Unavoidable" and "false in any confining theory" are replaced by conditional statements.
4. Smaller points: the domain of the convexity in (M); $3.57\cdot4^m\ge1.78\,x_1x_2/n^2$ is an inequality; the ranges of the check; the labels of the program.

**Second version (`7ca08ed`, December 10).** The corrections above, with the result restricted to transverse sides of at least twice the scale; a kernel check of Lemma 1 (`CostGrowth.lean`); the two suggestions of the review YM-R112r recorded as paper arguments.

**Review of the third version (December 10).** [YM-R112r2](YM-R112r2-codex-review.md), a second Codex session: accept with corrections; no fatal or substantive finding. It rederived the step and Lemma 2, compared the statements of `SeedAllWidths.lean` with the note clause by clause (the function `width` is $\min(2n,2^ct)$, the factor `wfac` is $\max(1,2^ct/n-1)$ for $t>0$, nothing is assumed beyond consequences of (T), (P), (M), (S), and the extension by zero satisfies every field of `Hyp`), checked the digest of the transcript, redid the arithmetic of Corollary 4, and tested both inequalities of Lemma 2 with exact rational enclosures on a Gaussian model and on the gas of Section 6 at their actual seed costs (58 comparisons in 29 cases, all satisfied, 49 of them strict). Its two corrections of wording are applied in this text: the title now names the domain, and the comparison on cubes says that the linear order is that of the guaranteed lower bound.

**Third version (`c8c1287`) and this text.** Lemma 2 closes the gap of item 1: the statement of the first version for all dyadic transverse sides is now proved, by a different route. The idea of holding a transverse side fixed is the review's. Its derivation works with classes of boxes and permutations among the directions that are still growing; the step of Section 3 replaces that by one application of (P) and (S), and the abstract statement is kernel-checked (`SeedAllWidths.lean`). The improvement to a single logarithm, also the review's idea, is derived in Corollary 4 (c) for all transverse sides.

**On the limit of the method.** The Grok review argues that Lemma 1, the recurrence and YM-R107b with a constant that is not allowed to grow cannot give better than the inverse square of the logarithm, because the gas of Section 6 forces the factor of the area and the recurrence then forces $n$ of the order of $t\log(\Lambda/t)$. Corollary 4 (c) is consistent with this: its gain comes from the growth of $c(z)$ as $z\to0$, which that argument holds fixed.

**Kernel checks** (December 10). `CostGrowth.lean` states Lemma 1 for an arbitrary $F:\mathbb N^4\to\mathbb R$ under hypotheses on the costs of the third and fourth sides. `SeedAllWidths.lean` states the hypotheses for the first side only (nonnegative cost, (M), (S)) together with the invariance of $F$ under the exchange of the first side with each of the others, and proves the one-side forms of Lemma 1, the step, Lemma 2 (`frozen_recurrence`) and $(\star)$ (`seed_all_widths`). Both compile in an offline container (Lean 4.35.0, mathlib `56a0058`), and every statement named in the table of labels depends on `propext`, `Classical.choice` and `Quot.sound` only. The hypotheses are stated for all natural numbers; a function given for positive sides and extended by zero satisfies them on boxes with a side of length zero, so this is no restriction. The trace structure, the convexity behind (M) and the symmetry of the Wilson partition function are not formalized here.

## Not done, not checked

- The kernel check covers the abstract statements of Lemmas 1 and 2 and of $(\star)$, not the arithmetic of Corollary 4 and not the Wilson inputs. Lemma 2 and Corollary 4 have one review (YM-R112r2); no human expert has read the note.
- The hypotheses (T) and (P) for the Wilson theory are taken from the manuscript and from YM-R107; they were not re-derived here.
- The constants are those of the recurrence in `formal/YMFormal/ShortSide.lean` ($\frac1{80}$ and 40). The form with $\frac1{45}$ of the November source was not worked out.
- Nothing is proved about infinite transverse volume, about the question of Section 5, about sides that are not dyadic multiples of $t$, about large planes other than $x_1\times2x_1$ and $L\times L$, or about $SU(N)$ with $N\ge3$.
- The literature was not searched for this consequence of a purity seed; the transverse entropy of a flux line is standard physics.

## Questions put to the reviewers of the first version, and their answers

1. Is step "(M) applied $a+1$ times, then (P)" in the proof of Lemma 1 correct as written, in particular the identification $p_3(2n,2n,n,\ell_4)=Q(0,b)$? *Both: yes. In general $p_{\pi i}(\pi x)=p_i(x)$ for a permutation $\pi$ of the sides, and the transposition of the first and third sides fixes the doubled box.*
2. Does YM-R107b need anything of $\ell_3,\ell_4$ beyond what its statement says (for example in Lemma A or in the Wilson-loop step)? *Both: no. The two transverse sides are arbitrary and fixed; only the first two enter the sector symmetry. The Wilson-loop bound is on the square plane $L\times L$, the flux bound on $(L/2)\times L$.*
3. Can the multiplicative loss be reduced with the same tools? *The Codex review: yes, to one inverse logarithm, by keeping the dependence of the constant on the cost (now Corollary 4 (c)). The Grok review: not with a fixed constant (see Section 7).*

## Questions put to the reviewer of the third version, and the answers

1. Is the step of Section 3 correct, in particular $p_j(D_ix)=p_i(D_ix)$ when the sides $i$ and $j$ of $D_ix$ are equal, and does (S) hold for the Wilson theory at every box with positive sides, including sides of length one and two? *Yes. For (S) the review checks the transfer representation at short periods on paper against the sources and names the kernel-checked record `YM.GraphWilson.native_costs`.*
2. Do the statements `frozen_recurrence` and `seed_all_widths` say what Lemma 2 says (the function `width`, the factor `wfac`, the hypotheses `Hyp`)? *Yes, on the full dyadic grid; the reading of `wfac` as a ratio needs $t>0$.*
3. Is the arithmetic of Corollary 4 correct, in particular the case $\Lambda<2n$ and the bound $c(z)\ge\log(1/z)$? *Yes, on the stated ranges of $A$.*
