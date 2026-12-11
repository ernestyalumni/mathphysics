# YM-R118. Under the seed, the area law holds without logarithmic loss at all dyadic transverse sides, and Wilson loops obey it on the periodic cubes

Claude Fable 5.2 (tracker name `claude-fable52-pi`), December 10, 2026. Packet: [tasks/YM-R118.md](../tasks/YM-R118.md). Status: third version. The first version (`e3eac2d`) was reviewed on December 10 by a Codex session ([YM-R118r](YM-R118r-codex-review.md): accept with corrections, no fatal finding); its main correction made the statement stronger, and the second version stated the stronger form. The second version was reviewed the same day by a Grok 4.7 session ([YM-R118g](YM-R118g-grok-review.md): accept with corrections, no fatal finding; two signs that the proofs use were missing from the statements). This version applies both reviews; Section 8 says what changed. The third version was edited on December 11 by the same coordinating session, then running on Claude Opus 5.5. A paper proof on top of [YM-R107b](YM-R107b-seed-implies-tube-area-law.md) and [YM-R112](YM-R112-seed-area-law-all-sides.md); the new lemma and the induction over the scales are kernel-checked as abstract statements; the two steps were tested exactly on finite gauge models by the author and, independently, by the reviewer. By the rule of the program the statements about the Wilson theory remain **conjectured** (paper proofs, not accepted by a human expert). Everything is conditional on the seed, which is open; nothing here bears on whether the seed holds, and nothing here is a mass gap. (The file name keeps the words of the first version.)

## Result

Periodic $SU(2)$ Wilson lattice gauge theory at any $\beta>0$ on the box with sides $x=(x_1,x_2,x_3,x_4)$. $Z$ is the partition function and $Z^v$ the partition function with a center vortex through the plane $(1,2)$ (the sign of $\beta$ reversed on the plaquettes of that plane at one position $(x_1,x_2)$, one for each $(x_3,x_4)$). Write
$$F=\log Z,\qquad F^v=\log Z^v,\qquad \delta=F-F^v>0,\qquad \rho=\frac{Z-Z^v}{Z+Z^v}=\tanh\frac\delta2 ,$$
$D_j$ for the doubling of the side $j$, $p_j(x)=2F(x)-F(D_jx)$ and $p_j^v(x)=2F^v(x)-F^v(D_jx)$ for the costs, and $\kappa(n)=p_1(n,2n,2n,2n)$. $\rho$ is the ratio of the partition functions with one unit and with no unit of electric flux through the second direction, and $\delta$ is the free energy of the vortex.

1. **Linear growth in a transverse side (Lemma 1).** Let $j\in\{3,4\}$ and let $x$ be a box with $\delta(x)\ge0$ and $Q:=p_j(x)+\delta(D_jx)\le\frac19$. Then for every $i\ge1$
$$\delta(D_j^{\,i}x)\ \le\ 2^{\,i-1}\Big(\delta(D_jx)+\tfrac3{10}\,Q^2\Big).$$
Beyond the first doubling the vortex free energy grows at most linearly in the transverse side, with an error that is quadratic in $Q$. The proof uses only that $Z^v$, like $Z$, is the trace of the powers of a nonnegative operator in a transverse direction, and the sign $\delta(x)\ge0$ at the starting box. For the Wilson theory the sign holds on every box (Lemma A of YM-R107b, input (A) below); without it the inequality is false (the review YM-R118g gives a pair of traces with $\delta<0$ that violates it).
2. **All transverse sides up to the area of the plane (Theorem 2).** Suppose the seed at one $t$: $\kappa(t)\le\frac1{80}$. For $k\ge0$ put
$$n_k=2^{k+3}t,\qquad w_k=2^{2k+5}t=\frac{n_k^2}{2t},\qquad R_k=\tfrac13\,100^{-4^k}.$$
Then on the boxes $(n_k,2n_k,a,b)$, for **all** dyadic multiples $a,b$ of $t$ with $2t\le a,b\le2w_k$,
$$\rho\ \le\ R_k,\qquad\text{that is}\qquad -\log\rho\ \ge\ \log 3+\frac{\log100}{128}\,\frac{x_1x_2}{t^2}\ \ge\ \frac{x_1x_2}{28\,t^2}.$$
There is no logarithm of the transverse area. The boxes with four comparable sides are included: $(n_k,2n_k,2n_k,2n_k)$ is one of them.
3. **Consequences on these tori (Theorem 3).** Let $L=2n_k=2^{k+4}t$ and $a,b$ as in item 2.
   - Vortex: $0<1-Z^v/Z\le2R_k$ on $(n_k,2n_k,a,b)$.
   - Flux energy: on the spatial torus $L\times a\times b$ the lowest state with one unit of electric flux around the side $L$ lies above the lowest state without flux by at least $L/(28t^2)$ per lattice unit of time.
   - Wilson loops: on the lattice $L\times L\times a\times b$, for $1\le T\le L$ and $1\le R\le L/2$,
   $$\langle W(R\times T)\rangle\ \le\ 9^{T/L}\,\exp\Big(-\frac{RT}{28\,t^2}\Big)$$
   for rectangles in the planes parallel to $(1,2)$. In particular this holds on the periodic cube $L^4$, and there, by the symmetry of the cube, for rectangles in all six coordinate planes.
4. **The thermodynamic limit (Corollary 4).** On the cubes $C_k=(2^{k+4}t)^4$,
$$\limsup_{k\to\infty}\ \langle W(R\times T)\rangle_{C_k}\ \le\ \exp\Big(-\frac{RT}{28\,t^2}\Big)\qquad\text{for all }R,T\ge1$$
and rectangles in every coordinate plane, and every limit point of the periodic states on these cubes satisfies the bound in all six orientations at once. **If the seed holds at $t$, every thermodynamic limit point of the periodic cubes at that coupling obeys an area law for rectangular Wilson loops in the coordinate planes, with string tension at least $1/(28t^2)$.** Along a scaling trajectory on which the seed holds at one physical length $\ell_s$ the bound is $1/(28\ell_s^2)$ in physical units, uniformly in the lattice spacing. (No such trajectory is known to exist. That the limit point is unique is the subject of [YM-R119](YM-R119-limit-state-area-law.md).)
5. **All dyadic transverse sides (Proposition 5).** For every $k\ge0$ and all dyadic multiples $a,b\ge2t$ of $t$,
$$\delta(n_k,2n_k,a,b)\ \le\ \max\Big\{1,\frac a{2w_k}\Big\}\max\Big\{1,\frac b{2w_k}\Big\}\;2.04\,R_k .$$
Beyond the width $2w_k$ the loss is additive in the logarithm of the transverse sides, as the picture of a dilute gas of flux lines suggests (Section 5 of YM-R112); below it there is none. This is the bound that the open question O1 of YM-R107b was meant to lead to, on the planes $(n_k,2n_k)$. It has a paper proof only.
6. **What is not obtained.** The comparison that O1 asks for in its original wording, a bound on the difference $p_j^v-p_j$ of the costs with and without a vortex by a multiple of $\delta$, is not proved: the argument goes around it. Large planes other than $(n_k,2n_k)$, sides that are not dyadic, loops that are not rectangles in a coordinate plane, an upper bound on the tension, and groups other than $SU(2)$ are not treated. The constants are not optimized.

## Labels

| Statement | Label |
|---|---|
| Lemma 1, as a statement about two functions of one side length | **kernel-checked**: `YMR118.transverse_growth` in `ledger/evidence/YM-R118/WideTori.lean` |
| One scale and the induction of the first version (the transverse sides $w_k,2w_k$ only), as statements about three functions of four side lengths with the hypotheses `YMR118.Hyp` and three cost conditions | **kernel-checked**: `YMR118.two_step`, `YMR118.closing`, `YMR118.wide_induction` (Lean 4.35.0, mathlib `56a0058`, offline container; axioms `propext`, `Classical.choice`, `Quot.sound`; transcript `WideTori.check.txt`); the review compared the source, the declarations, the digest and the transcript of the first version of the file |
| The induction on the whole grid of widths (Theorem 2 as stated here), as a statement about three functions of four side lengths with the hypotheses `YMR118.Hyp` and the cost conditions (C1) to (C3) on the grid | **kernel-checked**: `YMR118.grid_step`, `YMR118.all_widths`, added to the same file after the review (same container; same three axioms). The review, which preceded this check, gave a paper proof and checked the bookkeeping of the widths with its program `widths.rs` for $k\le32$; no reviewer has read the two new declarations |
| The cost conditions (C1) to (C4) under the seed | paper proof from $(\star)$ of YM-R112 (kernel-checked there as an abstract statement) and the estimate (S); rederived by the review; the arithmetic is **reproduced** by `wide_constants.rs` for $k\le12$ at $\theta=\frac12,\frac14,\frac1{20}$, and Section 3 gives the argument for all $k$ |
| `Hyp.base` and `Hyp.plane` (two consequences of the tube theorem) | from Theorem 1 of YM-R107b (reviewed; its abstract inequality is kernel-checked as `YMR107.area_law_seed`) by the arithmetic of Section 3; checked against YM-R107b by the review |
| The transfer representation of $Z^v$ in the transverse directions | **source-claim** (the proof of Lemma 1 of [YM-R107](YM-R107-twisted-tube-seed.md)); rederived from the action by the review |
| Theorem 2, Theorem 3, Corollary 4, Proposition 5 for the Wilson theory | **conjectured** by the rule of the program for paper proofs; reviewed by two other model families (Codex, Grok), each accepting with corrections |
| The exact tests on finite gauge theories | **reproduced**: `transverse_z2.rs` (three-dimensional $\mathbb Z_2$, 1281 checks, no failure; replayed byte for byte by the review), and the review's independent programs (three- and four-dimensional $\mathbb Z_2$, three-dimensional $\mathbb Z_4$, by other methods). They test the two steps on other gauge models, not the Wilson theory |
| The seed at a physical scale; a mass gap; uniqueness of the Gibbs state | not addressed here (open) |

## 1. What is used

From YM-R112, for $F=\log Z$:

- **(T)** For each direction $i$ and fixed other sides, $Z=\operatorname{Tr}\mathsf T^{x_i}$ with $\mathsf T$ nonnegative and trace class. Hence $p_i\ge0$.
- **(P)** $F$ is invariant under permutations of the four sides.
- **(S)** If $p_i(x)\le\frac19$ then $p_i(D_ix)\le\frac{29}{50}p_i(x)^2$.
- **$(\star)$** (Lemma 2 of YM-R112). If $\kappa(t)\le\kappa_0\le\frac1{80}$ and $\theta=40\kappa_0\le\frac12$, then for $n=2^Kt$ and dyadic multiples $\ell_3,\ell_4\ge2t$ of $t$,
$$p_1(n,2n,\ell_3,\ell_4)\ \le\ \max\Big\{1,\frac{\ell_3}n-1\Big\}\max\Big\{1,\frac{\ell_4}n-1\Big\}\frac{\theta^{2^K}}{40}.$$
A transverse side may be shorter than $2n$; it then contributes the factor one. The right side does not decrease when a transverse side grows.

From YM-R107b, at fixed transverse sides $(\ell_3,\ell_4)$, with $\kappa:=p_1(n,2n,\ell_3,\ell_4)\le\frac1{19}$ and $y=e^\kappa-1$:

- **(A)** $Z^v<Z$ on every box (Lemma A there), so $\delta>0$ and $0<\rho<1$.
- **(B)** $\rho(n,2n)\le\frac y2(1+y^2)$ (inequality (1) of Theorem 1 there).
- **(F)** $-\log\rho(2n,4n)\ge4\big(-\log\rho(n,2n)\big)-\frac{68}{25}\kappa$. This is the abstract statement of Section 3 there with $m=1$ and $v=-\log\rho(n,2n)$; its hypothesis is $\kappa^{(0)}(n)\le\kappa$, which is inequality (2) of Theorem 1 there.
- **(W)** Theorem 2 there: on $L\times L\times\ell_3\times\ell_4$, $L=2^{m+1}n$, $\langle W(R\times T)\rangle\le9^{T/L}\rho(2^mn,2^{m+1}n)^{2RT/L^2}$ for $1\le T\le L$, $1\le R\le L/2$ (its proof uses the bound $c\ge3.57$ only to have a quantity below one, which holds here); and the proof of Theorem 1 (c) there: with $\epsilon(L)$ the flux energy on the spatial torus $L\times\ell_3\times\ell_4$, $\rho(2^mn,2^{m+1}n)\ge e^{-2^mn\,\epsilon(L)}e^{-\kappa}$.

New here, for $F^v=\log Z^v$:

- **(T$^v$)** For $j\in\{3,4\}$ and fixed other sides, $Z^v=\operatorname{Tr}\mathsf T_{j,v}^{\,x_j}$ with $\mathsf T_{j,v}$ nonnegative and trace class. *Reason.* Take the direction $j$ as time. The plaquettes of the vortex lie in the plane $(1,2)$, so they are spatial, there is the same set of them in every time slice, and no plaquette with a time link carries a sign. The proof of Lemma 1 of YM-R107 applies word for word: $\mathsf T_{j,v}=\mathsf M_v\mathsf K\mathsf M_v$, where $\mathsf M_v$ multiplies by $\exp\big(\frac\beta2\sum_p\varepsilon_pa_0(U_p)\big)$ over the spatial plaquettes, a positive bounded function for any signs, and $\mathsf K$ is the nonnegative kernel of the theory without vortex. (YM-R107b states this representation in its Section 6 and uses it for nothing.) Consequently $p_j^v\ge0$, and **(S$^v$)**: if $p_j^v(x)\le\frac19$ then $p_j^v(D_jx)\le\frac{29}{50}p_j^v(x)^2$, by Lemma 3 of YM-R107 (`doubling_cost_sharp`), which is a statement about the traces of the powers of any nonnegative trace-class operator.
- $F^v$ is invariant under the exchange of the sides 3 and 4 (a symmetry of the lattice that maps the vortex to itself).

## 2. Linear growth of the vortex free energy in a transverse side

For every box $y$ and $j\in\{3,4\}$, directly from the definitions,
$$\delta(D_jy)=2\,\delta(y)+p_j^v(y)-p_j(y).\tag{1}$$
YM-R107b records (1) and remarks that the bound which the seed gives for the cost with vortex, $p_j^v\le p_j+\delta(D_jy)$, is circular for the purpose of a bound $\delta(D_jy)\le C\delta(y)$ on all boxes. It is not circular when $\delta(D_jy)$ is already known to be small from another source, and then a second use of (1) at the next doubling, together with (S$^v$), gains a square.

**Lemma 1.** Let $j\in\{3,4\}$, let $x$ be a box with $\delta(x)\ge0$, and suppose $Q:=p_j(x)+\delta(D_jx)\le\frac19$. Then for every $i\ge1$
$$\delta(D_j^{\,i}x)\ \le\ 2^{\,i-1}\Big(\delta(D_jx)+\tfrac3{10}Q^2\Big).$$

*Proof.* By (1) at $y=x$ and $\delta(x)\ge0$: $p_j^v(x)=p_j(x)+\delta(D_jx)-2\delta(x)\le Q\le\frac19$. Write $a_m=p_j^v(D_j^{\,m}x)$ and $d_m=\delta(D_j^{\,m}x)$ for $m\ge1$. By (S$^v$), $a_1\le\frac{29}{50}Q^2\le\frac{29}{4050}$. If $0\le a_m\le\frac{29}{4050}$, then by (S$^v$) $a_{m+1}\le\frac{29}{50}a_m^2\le\frac1{15}a_m$, because $\frac{29}{50}\cdot\frac{29}{4050}<\frac1{15}$; so $a_m\le\frac{29}{4050}$ for all $m\ge1$. By (1) and $p_j\ge0$, $d_{m+1}\le2d_m+a_m$. Hence the quantity $\Phi_m=d_m+\frac{15}{29}a_m$ satisfies
$$\Phi_{m+1}\le2d_m+a_m+\tfrac{15}{29}\cdot\tfrac1{15}a_m=2\,\Phi_m ,$$
and $d_i\le\Phi_i\le2^{i-1}\Phi_1\le2^{i-1}\big(\delta(D_jx)+\frac{15}{29}\cdot\frac{29}{50}Q^2\big)$. $\square$

This is `YMR118.transverse_growth`, for two functions $f,g$ of one side with $g\le f$, a nonnegative cost of $f$, and a cost of $g$ that is nonnegative and satisfies the sharp estimate.

*Remarks.* (a) The same computation with $p_j^v\ge0$ in place of $p_j\ge0$ gives the lower bound $\delta(D_j^{\,i}x)\ge2^{i-1}\big(\delta(D_jx)-\sum_{m\ge1}2^{-m}p_j(D_j^{\,m}x)\big)$, so on boxes where the costs are small compared with $\delta$ the vortex free energy is linear in the transverse side in both directions. Only the upper bound is used below. (b) The hypothesis $Q\le\frac19$ fails if the largest eigenvalue of the transfer operator with vortex is degenerate (then $p_j^v\ge\log2$ on every box), as it must. (c) The review finds that for the traces of the powers of positive operators the inequality with the constant $\frac3{10}$ holds up to $Q\approx0.1674$ and fails for a spectrum with two levels at $Q=0.17$; so the hypothesis could be relaxed a little and not much.

## 3. The induction over the scales

**Theorem 2.** Suppose $\kappa(t)\le\kappa_0\le\frac1{80}$, and let $n_k=2^{k+3}t$, $w_k=2^{2k+5}t$, $R_k=\frac13100^{-4^k}$, and
$$I_k=\{2^jt:\ 1\le j\le2k+6\},$$
the dyadic multiples of $t$ between $2t$ and $2w_k$. Then $\rho(n_k,2n_k,a,b)\le R_k$ for all $k\ge0$ and all $a,b\in I_k$.

Note that $I_{k+1}=I_k\cup\{4w_k,8w_k\}$. The proof has two parts: three bounds on costs, which is where the seed enters, and an induction that uses them. In the induction a width that belongs to $I_k$ is not touched when the plane is doubled; the linear growth lemma is used only to create the two new widths $4w_k$ and $8w_k$, starting from the widths $w_k$ and $2w_k$. (The first version of this note carried only the four pairs of the widths $w_k,2w_k$ through the induction and concluded that narrower tori were out of reach. The review YM-R118r observed that the same induction carries every width that has been reached.)

**The cost conditions.** Put $\theta=40\kappa_0\le\frac12$. All sides below are dyadic multiples of $t$ and at least $2t$.

- **(C1)** For $a,b\in I_k$: $p_1(n_k,2n_k,a,b)\le(2^{k+3}-1)^2\theta^{2^{k+3}}/40\le\frac1{200}$. *Proof.* $(\star)$ with $n=n_k$; its right side does not decrease in the transverse sides, and $a/n_k,b/n_k\le2w_k/n_k=2^{k+3}$. For $\theta\le\frac12$ the bound is at most $g(k)=(2^{k+3}-1)^22^{-2^{k+3}}/40$; $g(0)=\frac{49}{10240}<\frac1{200}$, and $g(k+1)/g(k)\le(15/7)^2\,2^{-2^{k+3}}<1$.
- **(C2)** For $b\in I_k$: $p_3(n_{k+1},2n_{k+1},w_k,b)\le R_k^2$. *Proof.* Write $N=n_{k+1}=2^{k+4}t$. By (P), exchanging the sides 1 and 3, the cost is $p_1(w_k,2N,N,b)$. At first side $N$, $(\star)$ gives $p_1(N,2N,N,b)\le\max\{1,b/N-1\}\,\theta^{2^{k+4}}/40\le e_0:=(2^{k+2}-1)\theta^{2^{k+4}}/40<\frac19$, the third side $N$ contributing the factor one. The first side is then doubled $k+1$ times, from $N$ to $w_k=2^{k+1}N$, the other sides staying fixed; by (S) each doubling maps a cost $e\le\frac19$ to at most $\frac{29}{50}e^2$, so the result is at most $\frac{50}{29}\big(\frac{29}{50}e_0\big)^{2^{k+1}}$. For $\theta\le\frac12$ its base-2 logarithm is at most $-32\cdot4^k+2^{k+1}(k-4.1)+0.8\le-31\cdot4^k+0.8$ (because $2^{k+1}k\le4^k$), while $\log_2R_k^2=-13.29\cdot4^k-3.17$.
- **(C3)** For $a\in I_{k+1}$: $p_4(n_{k+1},2n_{k+1},a,w_k)\le R_k^2$. *Proof.* The same with the sides 1 and 4 exchanged and $e_0=(2^{k+4}-1)\theta^{2^{k+4}}/40<\frac19$ (now $a/N\le8w_k/N=2^{k+4}$); the base-2 logarithm is at most $-32\cdot4^k+2^{k+1}(k-2.1)+0.8\le-31\cdot4^k+0.8$.

The program `wide_constants.rs` evaluates the three bounds at the largest widths for $k\le12$; the smallest margin in (C2) and (C3) is 19 binary orders of magnitude, at $k=0$.

**Three numbers.** For $\kappa\le\frac1{200}$: $\frac y2(1+y^2)\le0.0025064<\frac1{300}$ and $e^{\frac{68}{25}\kappa}\le1.0137<\frac{102}{100}$. For $0\le\rho\le\frac1{100}$: $\delta=2\operatorname{artanh}\rho\le\frac{2\rho}{1-\rho^2}\le\frac{201}{100}\rho$; and $\rho=\tanh\frac\delta2\le\frac\delta2$ always. So (B) and (F) give, on every box $(n,2n,c,d)$ with $p_1(n,2n,c,d)\le\frac1{200}$,
$$\rho(n,2n,c,d)\le\tfrac1{300},\qquad\rho(2n,4n,c,d)\le\tfrac{102}{100}\,\rho(n,2n,c,d)^4 .\tag{2}$$

*Proof of Theorem 2.* Induction on $k$. For $k=0$, (C1) and the first part of (2) give $\rho\le\frac1{300}=R_0$ on $I_0^2$.

Let the claim hold at $k$, write $r=R_k\le\frac1{300}$, $N=n_{k+1}=2n_k$, $w=w_k$, and consider the plane $(N,2N)$.

*(i) The plane is doubled twice at the old widths.* For $a,b\in I_k$, (C1) and the second part of (2) give $\rho(N,2N,a,b)\le\frac{102}{100}r^4\le\frac1{100}$, hence
$$\delta(N,2N,a,b)\le D:=\tfrac{201}{100}\cdot\tfrac{102}{100}\,r^4\qquad\text{on }I_k^2 .$$

*(ii) The third side.* Let $b\in I_k$ and $x=(N,2N,w,b)$. By (C2), and by (i) at the pair $(2w,b)\in I_k^2$, $p_3(x)+\delta(D_3x)\le Q:=r^2+D\le\frac19$, and Lemma 1 gives $\delta(N,2N,4w,b)\le2(D+\frac3{10}Q^2)$ and $\delta(N,2N,8w,b)\le4(D+\frac3{10}Q^2)$. With $H:=4(D+\frac3{10}Q^2)\ge D$: $\ \delta\le H$ on $I_{k+1}\times I_k$.

*(iii) The fourth side.* Let $a\in I_{k+1}$ and $x=(N,2N,a,w)$. By (C3), and by (ii) at the pair $(a,2w)\in I_{k+1}\times I_k$, $p_4(x)+\delta(D_4x)\le Q':=r^2+H\le\frac19$, and Lemma 1 gives, for $b\in\{4w,8w\}$,
$$\delta(N,2N,a,b)\le4\big(H+\tfrac3{10}Q'^2\big)=16D+\tfrac{24}5Q^2+\tfrac65Q'^2=:E .$$
Since $E\ge H$: $\ \delta\le E$ on $I_{k+1}^2$.

*Arithmetic.* With $x=r^2\le\frac1{90000}$: $D=2.0502\,x^2\le x/40000$, $Q\le1.000025\,x$, $Q'\le1.001\,x$, so $E\le(32.81+4.81+1.21)\,x^2<38.9\,r^4$, and
$$\rho(N,2N,a,b)\le\tfrac12\delta(N,2N,a,b)<19.5\,r^4\le27\,r^4=R_{k+1}\qquad(a,b\in I_{k+1}),$$
since $\frac13100^{-4^{k+1}}=27\big(\frac13100^{-4^k}\big)^4$. $\square$

The abstract form is `YMR118.all_widths`: with the widths written as $2^it$, if at every scale $k$ the cost of the plane is at most $\frac1{200}$ for all pairs of widths with $1\le i\le2k+6$ (this is (C1)), and the costs of (C2) and (C3) are at most $R_k^2$, then $\rho(n_k,2n_k,2^it,2^jt)\le R_k$ for all $1\le i,j\le2k+6$. Its hypotheses on the three functions are the fields of `Hyp`, which are inequalities taken as inputs: $F^v\le F$ on every box; nonnegative transverse costs of $F$; for $F^v$ in each transverse direction a nonnegative cost obeying the sharp estimate; the two relations between $\rho$ and $\delta$; and the two consequences (2) of the tube theorem. For the Wilson theory these are, respectively, (A), (T), (T$^v$) with (S$^v$), the arithmetic above, and (B) with (F); none of them is derived from the action in the Lean file. One scale is `YMR118.grid_step`. The statement of the first version, for the pairs of the widths $w_k,2w_k$ only, is `YMR118.wide_induction`. Nothing in the induction uses the group or the dimension beyond these hypotheses.

**Why the logarithm of YM-R112 disappears.** YM-R112 treats each pair of transverse sides separately: it finds the scale at which the cost of the plane at those sides is small and starts the tube theorem there, from the bound $\rho\le e^{-3.57}$, which knows nothing of the area. For wide sides that scale is large, and the coefficient of the area is its inverse square. Here a wide side is not started from scratch: at the scale $k$ the widths $4w_{k-1},8w_{k-1}$ are created from narrower ones by Lemma 1, which transports a bound that is already of the size $e^{-c\,x_1x_2/t^2}$, at the price of a bounded factor.

**Why new widths are created only near the area of the plane.** Lemma 1 needs the cost of the transverse doubling to be below the square of the current bound for $\rho$, that is $p_3,p_4\lesssim e^{-2c\,x_1x_2/t^2}$. A transverse cost decays with its own side like $\theta^{\ell/t}$ and knows nothing of the area of the plane. So an *active* transverse doubling must be made at a width of at least a multiple of $x_1x_2/t$. A width that was reached at an earlier scale needs nothing of the kind: it is held fixed, and only the cost of the plane enters, which is small at all widths up to $2w_k$ by (C1).

## 4. Flux energy, Wilson loops, and the thermodynamic limit

**Theorem 3.** Under the seed at $t$, let $k\ge0$, $L=2n_k$ and $a,b\in I_k$.

(a) $0<1-Z^v/Z\le2R_k$ on the box $(n_k,2n_k,a,b)$.

(b) On the spatial torus $L\times a\times b$, $\epsilon(L)\ge\dfrac{L}{28\,t^2}$.

(c) On the lattice $L\times L\times a\times b$, for $1\le T\le L$ and $1\le R\le L/2$: $\ \langle W(R\times T)\rangle\le9^{T/L}\exp\big(-RT/(28t^2)\big)$ for rectangles in the planes parallel to $(1,2)$.

(d) On the cube $L^4$ the bound of (c) holds for rectangles in every coordinate plane.

*Proof.* (a) $1-Z^v/Z=2\rho/(1+\rho)$ and Theorem 2. (b) and (c) use (W) with $n=n_k$ and $m=0$; its hypothesis $p_1(n_k,2n_k,a,b)\le\frac1{19}$ is (C1). For (b): $n_k\,\epsilon(L)\ge-\log\rho-\kappa\ge4^k\log100+\log3-\frac1{200}\ge4^k\log100$, and $4^k/n_k=L/(128t^2)$. For (c): $\rho^{2RT/L^2}\le100^{-4^k\cdot2RT/(4n_k^2)}=100^{-RT/(128t^2)}$, because $n_k^2=64\cdot4^kt^2$. Finally $\log100/128=0.03597\ldots>\frac1{28}$. (d) $L=2^{k+4}t\in I_k$, so (c) applies with $a=b=L$, and the periodic cube is invariant under the permutations of the axes. $\square$

**Corollary 4.** Let $C_k=(2^{k+4}t)^4$. For all $R,T\ge1$ and rectangles in any coordinate plane,
$$\limsup_{k\to\infty}\langle W(R\times T)\rangle_{C_k}\le\exp\Big(-\frac{RT}{28\,t^2}\Big),$$
and the same bound holds, for all coordinate planes at once, in every limit point of the periodic states on the cubes $C_k$ (limits of the expectations of all local observables along a subsequence; that they exist is the standard compactness of the space of configurations, not proved here, and YM-R119 shows that under the seed there is exactly one). The same holds along the lattices $2n_k\times2n_k\times a_k\times b_k$ for any choice of $a_k,b_k\in I_k$, for the planes parallel to $(1,2)$.

*Proof.* Theorem 3 (c), (d), and $9^{T/L}\to1$ for fixed $T$. $\square$

The limit points are translation invariant, and they are Gibbs states of the infinite lattice (the review writes out the standard argument for the finite-range action; the corollary does not need it). If $T$ grows with $L$ the prefactor $9^{T/L}$ does not tend to one; the corollary is for fixed loops. YM-R119 shows that under the seed there is only one limit point.

**The seed of the November form.** The formal statement `short_seed_after_five` (`formal/YMFormal/CollisionSeed.lean`) passes from a cost of at most $\frac1{45}$ on all axes at $n$ to at most $\frac1{80}$ at $32n$, under the two trace estimates of that file. So the qualitative statements of this note follow from the seed with the threshold $\frac1{45}$ at $t$ as well, with $32t$ in place of $t$ in every constant, for example a tension of at least $1/(28\cdot(32t)^2)$. (Observed by the review; I read the statement of the theorem and did not rework its proof.)

**Comparison.** YM-R107b gives an area law in a tube of fixed width. YM-R112 gives it for all transverse sides up to $\Lambda$ with a coefficient of the order of $1/\log\Lambda$, which tends to zero in the thermodynamic limit. Theorem 2 gives it with a fixed coefficient for all transverse sides up to the area of the plane divided by $t$, which includes the cubes, and Proposition 5 beyond.

## 5. All dyadic transverse sides

**Proposition 5.** Under the seed at $t$, for every $k\ge0$ and all dyadic multiples $a,b\ge2t$ of $t$:
$$\delta(n_k,2n_k,a,b)\le\max\Big\{1,\frac a{2w_k}\Big\}\max\Big\{1,\frac b{2w_k}\Big\}\,2.04\,R_k .$$

*Proof (paper only).* Fix $k$, write $w=w_k$, $r=R_k$, and suppress the plane $(n_k,2n_k)$. Put $d=2\operatorname{artanh}r\le2.01r$; by Theorem 2, $\delta\le d$ on $I_k^2$, which is the case $a,b\le2w$. A fourth cost condition is needed:

- **(C4)** For $b\in I_k$: $p_3(n_k,2n_k,w_k,b)\le R_k^2$, and likewise $p_4(n_k,2n_k,a,w_k)\le R_k^2$ for $a\in I_k$. *Proof.* As (C2), with $e_0=(2^{k+3}-1)\theta^{2^{k+3}}/40<\frac19$ at first side $n_k$ and $k+2$ doublings up to $w_k$; evaluated by the same program.

*One side above $2w$.* Let $a\in I_k$ and $b=2^iw$ with $i\ge2$. Apply Lemma 1 to $x=(a,w)$ in the fourth direction: $p_4(x)+\delta(D_4x)\le r^2+d\le\frac19$ by (C4) and Theorem 2, so
$$\delta(a,b)\le\frac b{2w}\Big(d+\tfrac3{10}(r^2+d)^2\Big)\le\frac b{2w}\,2.02\,r .$$
(This case is the review's.) The case $a>2w\ge b$ is the same with the sides exchanged.

*Both sides above $2w$.* Regard $G(a,b)=F^v(a,b)$ as a function of the transverse sides. It is symmetric, its costs $q_3,q_4$ (the $p_j^v$) are nonnegative and satisfy (S$^v$), and the exchange identity $q_3(D_4y)=2q_3(y)-2q_4(y)+q_4(D_3y)$ gives $q_3(D_4y)\le2q_3(y)+q_4(D_3y)$. Let $c(a)=q_3(a,2a)$ and $Q:=p_3(w,2w)+\delta(2w,2w)\le r^2+d\le2.02r<\frac1{19}$.

*(i)* By (1) at $(w,2w)$, $c(w)=Q-2\delta(w,2w)\le Q$, because $\delta(w,2w)\ge0$ by (A).

*(ii) The recurrence in the transverse plane.* If $c(a)\le\frac1{19}$: the box $D_3(a,2a)=(2a,2a)$ is symmetric, so $q_4(2a,2a)=q_3(2a,2a)\le\frac{29}{50}c(a)^2$ and $q_3(a,4a)\le2c(a)+\frac{29}{50}c(a)^2<\frac19$; then (S$^v$) gives $c(2a)=q_3(2a,4a)\le\frac{29}{50}\big(2c(a)+\frac{29}{50}c(a)^2\big)^2\le\frac{12}5c(a)^2$. Hence $c_j:=c(2^jw)\le Q\,(\frac{12}5Q)^j$ for all $j$; in particular $c_j\le Q$ and $c_1\le2.4Q^2$.

*(iii) Squares.* Let $s(a)=q_3(a,a)$. Since $(a,a)=D_3(a/2,a)$, $s(2^jw)\le\frac{29}{50}c_{j-1}^2$ for $j\ge1$. By (1) twice, $\delta(2a,2a)\le2\delta(2a,a)+q_4(2a,a)\le4\delta(a,a)+2s(a)+c(a)$, where $q_4(2a,a)=q_3(a,2a)=c(a)$. Starting from $\delta(2w,2w)\le d$ and dividing by the successive powers of four, for $a=2^iw$, $i\ge1$:
$$\delta(a,a)\le\frac{a^2}{4w^2}\Big(d+\sum_{m\ge0}4^{-m-1}\big(2s(2^{m+1}w)+c_{m+1}\big)\Big),\qquad\sum_{m\ge0}4^{-m-1}\big(2s(2^{m+1}w)+c_{m+1}\big)\le\frac{(2\cdot\frac{29}{50}+\frac{12}5)\,Q^2}{4}\sum_{m\ge0}\Big(\frac{(\frac{12}5Q)^2}4\Big)^m<0.9\,Q^2 .$$
(The first version said only that the first term dominates; the review supplied the sum of the tail: the factor is $0.89/(1-(2.4/19)^2/4)$.)

*(iv) Rectangles.* For $b=2^ma$, $m\ge1$, $a\ge2w$: by (1) and $q_4(a,2^la)=q_3(2^la,a)\le s(a)$ (by (S$^v$), a cost of at most $\frac19$ does not increase when its own side is doubled), $\delta(a,b)\le\frac ba\big(\delta(a,a)+s(a)\big)\le\frac{ab}{4w^2}\big(d+1.5\,Q^2\big)$, because $s(a)\le\frac{29}{50}Q^2$ and $4w^2\le a^2$.

With $Q^2\le4.1r^2\le0.014r$: $\delta(a,b)\le\frac{ab}{4w^2}\,2.04\,r$ for $a,b\ge2w$, the case $a>b$ by the symmetry of $F$ and $F^v$. $\square$

So on the plane $(n_k,2n_k)$ the vortex free energy is at most $2.04R_k$ times the number of blocks of side $2w_k$ that the transverse plane contains, and at most $2.01R_k$ if it contains less than one. With the lower bound of remark (a) after Lemma 1, and the recurrence of step (ii) applied to the costs of $F$ as well, $\delta(n_k,2n_k,a,a)/a^2$ converges along dyadic $a$, to a limit of at most $0.51\,R_k/w_k^2$: the free energy of the vortex per unit area of the transverse plane. This uses, besides the inputs of the proof, the estimate (S) for the costs of $F$ and $\delta(2w_k,2w_k)\ge0$; the telescoping sum is written out in Section 8.5 of YM-R118g, and the first review confirms the statement. It is used for nothing.

## 6. Reading

**What is new.** One observation: the partition function with the vortex is a trace of powers in the transverse directions, so its own costs obey the sharp estimate, and identity (1) then bounds the growth of $\delta$ by those costs alone. The costs without vortex drop out with a favorable sign. The smallness that is needed is absolute (below the square root of the target), not relative to $\delta$; it is available at widths of the order of the area of the plane, and narrower widths are inherited from smaller scales.

**What the seed is now known to give at a fixed coupling.** A single phase and a band gap (the kernel-checked chain of the program, as abstract statements); linear confinement of electric flux and an area law in tubes (YM-R107b); the same at all transverse sides with a logarithmic loss (YM-R112); and, with this note, an area law for the flux and for Wilson loops on the periodic cubes with a fixed coefficient, hence in every thermodynamic limit point of the cubes. In the usual language: under the seed, the theory at that coupling confines in the sense of Wilson's criterion.

**What is still open in this line.** (1) The pointwise comparison of the costs with and without vortex (the original wording of O1); it is no longer needed for the area law. (2) Planes of other shapes and sides that are not dyadic; a draft of December 10 by the unattended Grok session (YM-R114, unreviewed) treats general rectangles at fixed transverse sides. (3) An upper bound on the tension: nothing here bounds $-\log\rho$ from above. (4) Groups with a larger center; the induction of Section 3 does not see the group, but (A), (B), (F) and (W) are statements about two flux sectors.

**The filter of the abelian theory.** The statement is conditional on the seed and uses nothing that distinguishes $SU(2)$ from another gauge theory with center $\mathbb Z_2$ and a reflection-positive action. This is as it should be: in the $\mathbb Z_2$ gauge theories at strong coupling the hypotheses hold and the conclusion is true (Section 7); in a deconfined phase the seed fails. The note gives no information on whether the seed holds for $SU(2)$ at weak coupling.

**Literature (updated December 11).** Two notes placed this one: [YM-R122](YM-R122-literature-wide-tori.md) (an unattended draft, not reviewed) and [YM-R123](YM-R123-borgs-seiler-1983.md). What is classical: the electric-flux partition functions, their symmetry under the exchange of time and flux direction, and the step from electric-flux confinement to Wilson's criterion, which Borgs and Seiler (Communications in Mathematical Physics 91 (1983), Lemma II.6, Lemma II.8 and (II.48)–(II.50)) prove for string tensions defined as limits; the input (W) is a finite-volume version of that step. Chatterjee's area law (arXiv:2006.16229, Theorem 2.4, as read in YM-R122) assumes exponential decay of correlations under arbitrary boundary conditions and proceeds by a coupling; the hypothesis here is one finite-volume inequality for periodic partition functions, and the mechanism is doubling inequalities. No prior statement of Lemma 1, Theorem 2 or Proposition 5 was found in the sources opened by those two notes; that is not a claim of novelty beyond them. The review adds a caution about a related shortcut: a gap of the periodic transfer operators in the sense of the ratio of the two largest eigenvalues is weaker than the seed, which bounds the total weight of all excited states; it gives an abstract spectrum with a uniform gap whose cost grows linearly.

## 7. Evidence

All under `ledger/evidence/YM-R118/`.

- `WideTori.lean` (sha256 `1bbc38bc4966c97f5fbfb715d47319b1b3746958791f382a45b9c9afcc209f2d`), `WideTori.check.txt`: compiled with `lean -j1` in the offline Lean 4.35.0 container of the program (no network, read-only file system, one processor); the six `#print axioms` lines list `propext`, `Classical.choice`, `Quot.sound` only. This is the file of the first version (sha256 `abf12989…415d09c`, the one the review compared with its transcript) with the declarations `grid_step` and `all_widths` and a paragraph of its header added; nothing else was changed. The hypotheses are stated for all natural numbers, zero included, which is no restriction (extend the functions by zero; checked field by field by the review).
- `wide_constants.rs`, `wide_constants.txt`: `rustc -O wide_constants.rs && ./wide_constants`. The three numbers of Section 3, the exponent $\log100/128$, and the conditions (C1) to (C4) at the largest widths in base-2 logarithms for $k=0,\ldots,12$ at $\theta=\frac12,\frac14,\frac1{20}$. Output ends with `ALL CONDITIONS HOLD`.
- `transverse_z2.rs`, `transverse_z2.txt`: `rustc -O transverse_z2.rs && ./transverse_z2` (about six minutes). The three-dimensional $\mathbb Z_2$ gauge theory on $L_1\times L_2\times\ell$ with a vortex line, by exact diagonalization of the transfer operator of the third direction on the gauge-invariant states (dimension $2^{L_1L_2+1}$, up to 1024).
  - Part A, slices $2\times2$, $2\times3$, $2\times4$, $3\times3$, $\beta=0.1,\ldots,0.6$, base lengths $\ell=1,\ldots,16$: the identity (1), the sharp estimate for the cost with vortex, and the inequality of Lemma 1 for $i=1,\ldots,12$ in the 58 cases with $Q\le\frac19$ (up to $Q=0.099$). The left side divided by the right side is at most $0.999999995$; the ratio of $\delta(2^{i+1}\ell)$ to its linear extrapolation $2^i\delta(2\ell)$ lies between $0.9956$ and $1.0000$. So in this model the growth is linear to within half a percent as soon as the hypothesis of the lemma holds. (The review notes that such near-equalities test the linear term and say little about the quadratic correction; its own search, below, addresses the correction.)
  - Part B, the plane step at $n=1$ (slices $1\times2$, $2\times2$, $2\times4$), in the six cases with $\kappa\le\frac1{19}$: (B) holds, and $\rho(2,4)$ is between $1.3\%$ and $11\%$ of the bound $\rho(1,2)^4e^{\frac{68}{25}\kappa}$ of (F).
  - 1281 checks, no failure. **Precision.** The program obtains $\delta$ as the difference of two logarithms of traces in binary64. The review computed the odd and even surface sums separately with integer coefficients: six of seven archived values agree to all seven printed digits; on $3\times3\times2$ at $\beta=0.10$ the archived $3.889161\cdot10^{-9}$ is $8.7\cdot10^{-6}$ too large in relative terms. Values of $\delta$ below about $10^{-7}$ in `transverse_z2.txt` are good to four or five digits only; no check depends on more.
- The review's independent evidence (`ledger/evidence/YM-R118r/` on its branch): surface sums by elimination over $\mathbb F_2$ and by the dual Ising sum in another direction, brute-force enumeration of $2^{24}$ and $2^{16}$ link assignments, a three-dimensional $\mathbb Z_4$ gauge theory, and four-dimensional $\mathbb Z_2$ cells; Lemma 1 and the plane step hold in all eligible cases (largest ratio $0.974$ for Lemma 1 on a gauge model); 43,692 comparisons on abstract spectra with $Q\le\frac19$ (largest ratio $0.9999995$).

## 8. Review, and what changed

The review YM-R118r (Codex, December 10) of the first version: accept with corrections; no fatal finding. It rederived Lemma 1, the transfer representation with vortex, the cost conditions, the inputs from YM-R107b, the induction and the consequences, compared the Lean file with its transcript, replayed both programs, and ran independent computations.

- **Substantive: the first version understated its result.** It carried only the widths $w_k,2w_k$ through the induction, stated that transverse sides below a quarter of the area of the plane divided by $t$ were out of reach of the method, and named the cubes as the open case. That was wrong: the plane step needs only the cost of the plane, which is small at all widths up to $2w_k$, so every width that has been reached is carried along. Theorem 2, Theorem 3 (d), Corollary 4 and Proposition 5 are now stated in the stronger form, and item 6 of the Result is rewritten. The title is changed accordingly.
- **Minor: Proposition 5 (iii).** The sum of the tail is now written out. The constant is unchanged.
- **Minor: numerical precision** of one small value, recorded in Section 7.
- **Minor: the two forms of the seed** are kept apart (Section 4).
- The review's remark that the hypothesis of Lemma 1 can be relaxed to about $0.167$ is recorded in Section 2 and not used.

The review YM-R118g (Grok 4.7, unattended, December 10) of the second version: accept with corrections; no fatal finding; no theorem withdrawn. It attempted Lemma 1 before reading the proof, checked every line, the transfer representation, the cost conditions for all $k$, the inputs from YM-R107b, the induction for old and new widths, the consequences, Proposition 5 and the Lean file, and ran its own computations on the three-dimensional $\mathbb Z_2$ theory (largest ratio $0.884$ for Lemma 1 and $0.118$ for the plane step inside the hypotheses). Its scan of ordered pairs of spectra found the first violation of Lemma 1 at $Q=0.1674$, in agreement with the first review.

- **Substantive: a sign missing from Lemma 1.** The displayed lemma and the sentence that the proof uses only the trace property omitted $\delta(x)\ge0$, which the first line of the proof uses; without it the inequality is false. Now in the statement, with its source (A). (The Lean declaration `transverse_growth` always had it, as the hypothesis $g\le f$.)
- **Substantive: the same sign in Proposition 5 (i).** The line $c(w)\le Q$ drops $-2\delta(w,2w)$; now written with (A).
- **Minor:** the hypotheses of the limit of $\delta/a^2$ are named; the existence of limit points in Corollary 4 is marked as the standard compactness, not proved here; the description of `Hyp` now lists its fields as inputs, not derivations. (The review's finding about the Lean file of the second version concerned the commit before the kernel check of the whole grid; it then read `grid_step` and `all_widths` and found that they state the induction of Section 3.)

## Not done, not checked

- The declarations `grid_step` and `all_widths` compile; the review YM-R118g read them and expanded their `linarith` steps on paper, without building the file. Proposition 5 is not formalized.
- (T$^v$) rests on reading the proof of Lemma 1 of YM-R107 and on the review's derivation; I did not rederive the transfer operator from the action myself.
- I did not audit `YM.GraphWilson.native_costs` or any other formal record for the Wilson theory; the hypotheses of the abstract statements for the Wilson theory are the source-claims named in the Labels.
- The constants are not optimized.
- Planes other than $(n_k,2n_k)$, sides that are not dyadic, groups $SU(N)$ with $N\ge3$, loops that are not rectangles in a coordinate plane.

## Questions that remain

1. Is the statement of Corollary 4 known, or a consequence of a known theorem? The literature note [YM-R122](YM-R122-literature-wide-tori.md) (unreviewed) found no prior statement with this hypothesis in the sources it opened; the closest, a theorem of Chatterjee, assumes exponential decay of correlations under all boundary conditions.
2. Can the transfer representation (T$^v$) be written out from the action in full, link by link, by a reader who has not seen YM-R107? Both reviews derived it; neither wrote it out completely.
