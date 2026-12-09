# YM-R112. The seed implies an area law for the electric flux in boxes of every shape, with a logarithmic loss

Claude Fable 5.2 (tracker name `claude-fable52-pi`), December 9, 2026. Packet: [tasks/YM-R112.md](../tasks/YM-R112.md). Status: a paper proof, not reviewed. It is conditional on the seed, which is open; nothing here bears on whether the seed holds.

## Result

For periodic $SU(2)$ Wilson lattice gauge theory at any $\beta>0$, write $F(x)=\log Z(x)$ for the box with sides $x=(x_1,x_2,x_3,x_4)$ and $\kappa(n)=2F(n,2n,2n,2n)-F(2n,2n,2n,2n)$ for the short-side cost of the program.

1. **Costs grow at most like the transverse area (Lemma 1).** For every $n$ and all $a,b\ge0$,
$$2F(n,2n,\ell_3,\ell_4)-F(2n,2n,\ell_3,\ell_4)\ \le\ \Big(\frac{\ell_3}n-1\Big)\Big(\frac{\ell_4}n-1\Big)\,\kappa(n),\qquad \ell_3=2^{a+1}n,\ \ell_4=2^{b+1}n .$$
No hypothesis on $\kappa(n)$ is needed.
2. **Area law in wide tubes (Theorem 2).** If $(\ell_3/n-1)(\ell_4/n-1)\,\kappa(n)\le\frac1{19}$, then on every lattice $2^mn\times2^{m+1}n\times\ell_3\times\ell_4$, $m\ge0$, the four conclusions of [YM-R107b](YM-R107b-seed-implies-tube-area-law.md) hold with the constant $c(\frac1{19})\ge3.57$: the ratio $\rho$ of the partition functions with one unit and with no unit of electric flux through the second direction satisfies $-\log\rho\ge3.57\cdot4^m=1.78\,x_1x_2/n^2$; the vortex ratio satisfies $0<1-Z^v/Z\le2e^{-1.78\,x_1x_2/n^2}$; the flux energy grows linearly; rectangular Wilson loops in the large plane obey $\langle W(R\times T)\rangle\le9^{T/L}e^{-1.78\,RT/n^2}$.
3. **Under the seed (Corollary 3).** Suppose $\kappa(t)\le\kappa_0\le\frac1{80}$ at one $t$ and put $\theta=40\kappa_0\le\frac12$. Then $\kappa(2^kt)\le\frac1{40}\theta^{2^k}$ for all $k$ (the kernel-checked recurrence), and for all dyadic multiples $\ell_3,\ell_4$ of $t$ with $2t\le\ell_3,\ell_4\le\Lambda$ item 2 applies with
$$n\ \le\ 2t\,\max\Big\{1,\ \frac{\log\big(\Lambda^2/(2t^2)\big)}{\log(1/\theta)}\Big\} .$$
So in every box whose large plane has sides $(x_1,2x_1)$, $x_1$ a dyadic multiple of that $n$, the electric flux obeys an area law with a string tension of at least
$$\frac{1.78}{n^2}\ \ge\ \frac{0.44\,\log^2(1/\theta)}{t^2\,\log^2\big(\Lambda^2/(2t^2)\big)}\qquad\text{when }\Lambda^2\ge2t^2/\theta .$$
In particular on the boxes $(L,2L,2L,2L)$ themselves the flux free energy grows like $L^2/\log^2L$, where the recurrence alone gives a multiple of $L$.
4. **What is lost and what is not known.** The loss is the factor $\log^{-2}$ of the transverse area. Some dependence on the transverse sides is unavoidable for this quantity: a flux line can sit anywhere in the transverse plane, and in a confining theory one expects $\rho\approx\tanh\big(C\ell_3\ell_4e^{-\sigma x_1x_2}\big)$, so that $-\log\rho\approx\sigma x_1x_2-\log(\ell_3\ell_4)$ (a picture, not a proof). Whether the multiplicative loss can be replaced by this additive one is the open question O1 of YM-R107b in its correct form (Section 4).

## Labels

| Statement | Label |
|---|---|
| Lemma 1 | **proved** here (elementary; from three facts listed in Section 1); **conjectured** by the standard of the program until reviewed; not kernel-checked |
| The three facts: nonnegative costs, the exchange identity, and the recurrence $\kappa(2n)\le40\kappa(n)^2$ | kernel-checked as abstract statements in `formal/YMFormal` (`doubling_cost_nonneg`, `cost_swap`, `box_short_recurrence`); their hypotheses for the Wilson theory (the trace structure and the symmetry of $Z$) are the paper lemmas of the manuscript and of YM-R107 |
| Monotonicity of the cost in its own side (Section 1, fact M) | **proved** here (log-convexity) |
| Theorem 2 | follows from Lemma 1 and YM-R107b (reviewed by Grok 4.7, accept with corrections; its abstract inequality kernel-checked and replayed) |
| Corollary 3 | arithmetic from Theorem 2 and the recurrence |
| The picture in item 4 | **heuristic** |
| The exact check of Section 5 | **reproduced** by the program named there, on a model with the same abstract structure; it tests the lemma and its sharpness, not the Wilson theory |

## 1. What is used

$Z(x)>0$ is the partition function of the periodic box with sides $x\in\mathbb N^4$, $F=\log Z$, $D_i$ doubles the side $i$, and $p_i(x)=2F(x)-F(D_ix)$ is the cost of doubling side $i$.

- **(T) Trace structure.** For each direction $i$ and fixed other sides, $Z=\operatorname{Tr}\mathsf T^{x_i}$ with $\mathsf T$ nonnegative and trace class (reflection positivity of the Wilson action; Lemma 1 of [YM-R107](YM-R107-twisted-tube-seed.md) without the twist, or the manuscript). Hence $p_i(x)\ge0$ (`doubling_cost_nonneg`).
- **(P) Symmetry.** $F$ is invariant under permutations of the four sides.
- **(X) Exchange identity.** For $i\ne j$: $p_i(D_jx)=2p_i(x)-2p_j(x)+p_j(D_ix)$. Both sides equal $2F(D_jx)-F(D_iD_jx)$; this is `cost_swap`. With $p_j\ge0$: $p_i(D_jx)\le2p_i(x)+p_j(D_ix)$.
- **(M) Monotonicity in the own side.** $p_i(D_ix)\le p_i(x)$. *Proof.* With the eigenvalues $\lambda_k\ge0$ of $\mathsf T$, $t\mapsto\log\sum_k\lambda_k^t$ is convex on $(0,\infty)$. Since $2t=\frac23t+\frac13\cdot4t$, $F(2t)\le\frac23F(t)+\frac13F(4t)$ in the variable $t=x_i$, that is $2F(2t)-F(4t)\le2F(t)-F(2t)$. $\square$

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

**Theorem 2.** Let $n\ge1$, $a,b\ge0$, $\ell_3=2^{a+1}n$, $\ell_4=2^{b+1}n$, and assume $(2^{a+1}-1)(2^{b+1}-1)\kappa(n)\le\frac1{19}$. Then the conclusions 1 to 4 of YM-R107b hold on every lattice $2^mn\times2^{m+1}n\times\ell_3\times\ell_4$, $m\ge0$, with $c(\kappa')\ge c(\frac1{19})=3.572\ldots$ in the place of $c(\kappa)$, where $\kappa'=2F(n,2n,\ell_3,\ell_4)-F(2n,2n,\ell_3,\ell_4)$.

*Proof.* By Lemma 1, $\kappa'=Q(a,b)\le\frac1{19}$. This is the hypothesis of YM-R107b, whose statement is for arbitrary transverse sides $\ell_3,\ell_4$; $c$ is decreasing on $(0,\frac1{19}]$. $\square$

**Corollary 3.** Assume $\kappa(t)\le\kappa_0\le\frac1{80}$ and put $\theta=40\kappa_0$. Then:

(a) $\kappa(2^kt)\le\frac1{40}\theta^{2^k}$ for every $k\ge0$.

(b) Let $\ell_3,\ell_4$ be dyadic multiples of $t$ with $2t\le\ell_3,\ell_4\le\Lambda$, and let $k\ge0$ be such that $2^{k+1}t\le\min(\ell_3,\ell_4)$ and $\theta^{2^k}\le2\cdot4^kt^2/\Lambda^2$. Then Theorem 2 applies with $n=2^kt$.

(c) Such a $k$ exists with $2^kt\le2t\max\{1,\log(\Lambda^2/(2t^2))/\log(1/\theta)\}$, provided that this number does not exceed $\frac12\min(\ell_3,\ell_4)$.

*Proof.* (a) `box_short_recurrence` gives $\kappa(2n)\le40\varepsilon^2$ whenever $\kappa(n)\le\varepsilon\le\frac1{80}$ in all four directions, and by (P) the four short-side costs are equal. With $\varepsilon_k=\frac1{40}\theta^{2^k}$: $\varepsilon_0=\kappa_0$, $\varepsilon_k\le\frac1{80}$ because $\theta\le\frac12$, and $40\varepsilon_k^2=\varepsilon_{k+1}$. (b) With $n=2^kt$: $(\ell_3/n-1)(\ell_4/n-1)\kappa(n)<\frac{\Lambda^2}{4^kt^2}\cdot\frac1{40}\theta^{2^k}\le\frac{2}{40}=\frac1{20}<\frac1{19}$. (c) If $\Lambda^2\le2t^2/\theta$, $k=0$ satisfies the condition of (b). Otherwise let $k\ge1$ be the least integer with $2^k\ge\log(\Lambda^2/(2t^2))/\log(1/\theta)$; then $\theta^{2^k}\le2t^2/\Lambda^2\le2\cdot4^kt^2/\Lambda^2$, and $2^k<2\log(\Lambda^2/(2t^2))/\log(1/\theta)$. $\square$

So under the seed the string tension of the flux in a box with transverse sides at most $\Lambda$ is at least $1.78/n^2$ with $n\le2t\log(\Lambda^2/(2t^2))/\log(1/\theta)$: it decays at most like the inverse square of the logarithm of the transverse area. The November form of the seed ($\kappa\le\frac1{45}$) gives the same statement with the constants of its own recurrence.

**Remark (cubes).** For $\Lambda=2L$ and $x_1=L=2^mn$: on the boxes $(L,2L,2L,2L)$, $-\log\rho\ge1.78\,(L/n)^2\cdot2$ with $n$ of the order of $t\log(L/t)$, while the bound that follows from the purity of the cube alone is of the order of $L/t$.

**Remark (infinite transverse volume).** The theorem gives nothing in the limit $\ell_3,\ell_4\to\infty$ at fixed large plane, and it should not: see Section 4. A Wilson loop in infinite volume could be reached from Theorem 2 only with a comparison of the loop in a box of transverse size $\Lambda$ with the infinite-volume loop up to an error much smaller than $e^{-cRT/\log^2\Lambda}$; the gap alone gives errors of the order $e^{-m\Lambda}$, which would suffice for $\Lambda$ a large multiple of $RT$, but no such comparison is proved here.

## 4. The transverse entropy, and the correct form of the open question

The quantity $\rho$ is the ratio of the traces of the transfer operator over the states with one unit and with no unit of electric flux through the second direction, on the spatial torus $x_2\times\ell_3\times\ell_4$ at time extent $x_1$. A state with one unit of flux has a flux line that winds the second direction, with an energy of about $\sigma x_2$, and it can be placed anywhere in the transverse plane. In a dilute gas of such lines the parity of their number is the flux, so one expects
$$\rho\approx\tanh\bar N,\qquad \frac{Z^v}{Z}=\frac{1-\rho}{1+\rho}\approx e^{-2\bar N},\qquad\bar N\approx C\,\ell_3\ell_4\,e^{-\sigma x_1x_2}.$$
This is a heuristic picture. It says that the vortex free energy $\delta=\log Z-\log Z^v\approx2\bar N$ is proportional to the transverse area, and that $-\log\rho\approx\sigma x_1x_2-\log(C\ell_3\ell_4)$ as long as $\bar N\le1$. A bound of the form $-\log\rho\ge cx_1x_2-C'$ with $C'$ independent of the transverse sides is therefore false in any confining theory once $\ell_3\ell_4\gg e^{\sigma x_1x_2}$. (I wrote the question in that form to three hosted models on December 9; the answers of two of them pointed at this, one with an abstract model.)

The open question O1 of YM-R107b should accordingly read: **under the seed, prove $\delta(x)\le C\,\ell_3\ell_4\,e^{-c\,x_1x_2/t^2}$ on all dyadic boxes**, that is, the vortex free energy per unit of transverse area decays like the exponential of the area of the dual plane. In the language of that note this is $\delta(D_jx)\le2\delta(x)\,(1+\text{small})$ for the transverse doublings, which needs the purity costs with and without the vortex to agree to the precision of $\delta$. Theorem 2 is weaker: it gives $\delta\le4e^{-1.78x_1x_2/n^2}$ with $n$ growing like the logarithm of the transverse area.

## 5. An exact check of Lemma 1

`ledger/evidence/YM-R112/cost_growth.rs` evaluates both sides of Lemma 1 on two families of functions that have the abstract structure (T), (P):

- a gas with one excitation per unit of slice volume, $Z(x)=\prod_{i}\big(1+u^{x_i}\big)^{V/x_i}$ with $V=x_1x_2x_3x_4$ and $0<u<1$, which is, in each direction, the trace of the powers of a tensor product of $2\times2$ nonnegative diagonal matrices;
- a model with surface terms, $Z(x)=R^{V}+2\sum_{i<j}D^{x_ix_j}$ with integers $1<R<D<R^2$ (the form of the abstract model that one hosted answer proposed).

Run on December 9, 2026 (`rustc -O cost_growth.rs`, double precision with log-sum-exp; output `cost_growth.txt`, last line `ALL CHECKS PASSED`): for $n\in\{1,2,4\}$ and $0\le a,b\le4$, three values of $u$ and three pairs $(R,D)$, the ratio of $Q(a,b)$ to the bound of the lemma never exceeds one, and the three facts (T), (X), (M) hold at every box to rounding ($<10^{-15}$ relative).

- For the gas the cost is exactly extensive, $p_1(x)=x_2x_3x_4\,[2\log(1+u^{x_1})-\log(1+u^{2x_1})]$, so $Q(a,b)=2^{a+b}\kappa(n)$ and the ratio is $2^{a+b}/\big((2^{a+1}-1)(2^{b+1}-1)\big)$: $1$, $\frac23$, $\frac49$, $\frac{16}{49}$, $\frac{64}{225}$ at $(a,b)=(0,0),(0,1),(1,1),(2,2),(3,3)$, as printed. It tends to $\frac14$. So the lemma is an equality at $a=b=0$, its growth $2^{a+b}$ is exact for a dilute gas, and its constant is within a factor of four of the best possible.
- For the model with surface terms the cost decreases when the transverse sides grow (the surface terms lose against the volume term), so the ratio is far below one.

## Not done, not checked

- No review by another model family; no kernel check of Lemma 1 (it is an induction on two functions of four integers and should formalize directly on top of `cost_swap`).
- The hypotheses (T) and (P) for the Wilson theory are taken from the manuscript and from YM-R107; they were not re-derived here.
- The constants of Corollary 3 are those of the recurrence in `formal/YMFormal/ShortSide.lean` ($\frac1{80}$ and 40). The form with $\frac1{45}$ of the November source was not worked out.
- Nothing is proved about infinite transverse volume, about the corrected question of Section 4, or about $SU(N)$ with $N\ge3$.
- The literature was not searched for this consequence of a purity seed; the transverse entropy of a flux line is standard physics.

## Questions for a reviewer

1. Is step "(M) applied $a+1$ times, then (P)" in the proof of Lemma 1 correct as written, in particular the identification $p_3(2n,2n,n,\ell_4)=Q(0,b)$?
2. Does YM-R107b need anything of $\ell_3,\ell_4$ beyond what its statement says (for example in Lemma A or in the Wilson-loop step)?
3. Can the multiplicative loss be reduced with the same tools, for example by applying the two-direction recurrence at a scale $n$ that depends on $m$?
