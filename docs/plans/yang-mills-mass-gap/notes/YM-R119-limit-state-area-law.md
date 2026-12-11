# YM-R119. Under the seed, the periodic states converge along all dyadic tori to one invariant state of the infinite lattice, with exponential clustering and an area law in every coordinate plane

Claude Fable 5.2 (tracker name `claude-fable52-pi`), December 10, 2026. Packet: [tasks/YM-R119.md](../tasks/YM-R119.md). Status: third version. The first version (`ab0b762`) was reviewed on December 10 by a Codex session ([YM-R119r](YM-R119r-codex-review.md): accept with corrections, no fatal finding); the second version applied its corrections and adopted its sharper form of the convergence theorem. The second version was reviewed the same day by a Grok 4.7 session ([YM-R119g](YM-R119g-grok-review.md): accept with corrections, no fatal finding; Theorem 4 accepted conditionally on the corrections of YM-R118). This version applies both reviews; Section 7 says what changed. It was edited on December 11 by the same coordinating session, then running on Claude Opus 5.5. A paper proof on top of [YM-R118](YM-R118-wide-tori-area-law.md) (third version, reviewed twice) and [YM-R112](YM-R112-seed-area-law-all-sides.md); one inequality tested exactly on a three-dimensional gauge model by the author and, independently, by the reviewer. By the rule of the program every statement about the Wilson theory below remains **conjectured** (paper proofs, not accepted by a human expert). Everything is conditional on the seed, which is open; nothing here bears on whether the seed holds, and nothing here concerns a continuum limit.

## Result

Periodic $SU(2)$ Wilson lattice gauge theory at a fixed $\beta>0$; $\langle\cdot\rangle_x$ is the expectation on the box with sides $x\in\mathbb N^4$. A *local observable* is a bounded Borel function $f$ of finitely many links, of sup norm $\|f\|$; on a box whose sides exceed the extent of its support it is defined up to a translation, which does not change its expectation. A *dyadic box* is a box whose sides are $t$ times powers of two. Notation as in YM-R118: $p_i$ is the cost of doubling the side $i$, $\kappa(n)=p_1(n,2n,2n,2n)$, and the seed at $t$ is $\kappa(t)\le\kappa_0\le\frac1{80}$, with $\theta=40\kappa_0\le\frac12$.

1. **Volume comparison (Lemma 1).** Let $x$ be a box, $i$ a direction with $x_i$ even, $x'$ the box with the side $i$ halved, and $p=p_i(x')\le\frac15$. For every local observable whose support has extent at most $x_i/2$ in the direction $i$,
$$\big|\langle f\rangle_{D_ix}-\langle f\rangle_x\big|\ \le\ 5\,p\,\|f\| .$$
This is the argument of the volume comparison of the October source for the two-dimensional $O(3)$ model (its Theorem 8.4; digest [YM-R04](YM-R04-n3-gap-and-uniqueness.md), item (e)). It uses the transfer operator in two ways: it is nonnegative as an operator, and its kernel is pointwise positive. It does not use the seed.
2. **Costs of dyadic boxes (Lemma 2).** Under the seed at $t$, let $y$ be a dyadic box and $i$ a direction, with $h=y_i\ge t$ and the three other sides at least $2t$ and at most $4h$. Then $p_i(y)\le\frac{27}{40}\,\theta^{h/t}$. The bound does not depend on how much shorter than $h$ the other sides are.
3. **The limit state (Theorem 3).** Under the seed at $t$ there is a state $\omega$ on the local observables such that for **every** dyadic box $x$ with smallest side $m\ge32t$ and every local observable whose support has extent at most $m/2$ in every direction,
$$\big|\langle f\rangle_x-\omega(f)\big|\ \le\ 24\,\|f\|\,\theta^{m/(2t)} .$$
So the periodic states converge to $\omega$ along every sequence of dyadic boxes whose smallest side tends to infinity, whatever the aspect ratios. $\omega$ is given by a probability measure on the configurations of the infinite lattice; it is invariant under translations and under the permutations and reflections of the coordinate axes, and it satisfies the equations of a Gibbs state for the Wilson action.
4. **Area law in the limit state (Theorem 4).** Under the seed at $t$, for every rectangular loop with sides $R,T\ge1$ in any coordinate plane,
$$\omega\big(W(R\times T)\big)\ \le\ \exp\Big(-\frac{RT}{28\,t^2}\Big).$$
5. **Exponential clustering (Theorem 5).** Under the seed at $t$, if the supports of two local observables $f,g$ are separated by $d\ge1$ lattice steps in a coordinate direction, then
$$\big|\omega(fg)-\omega(f)\,\omega(g)\big|\ \le\ \|f\|\,\|g\|\,\theta^{d/t}.$$

**In words: if the seed holds at $t$, the theory at that coupling has a thermodynamic limit along the dyadic tori; the limit is one Gibbs state, invariant under the lattice symmetries; in it the truncated correlations of all local observables decay at a rate of at least $\log(1/\theta)/t\ge(\log2)/t$ per lattice unit in the coordinate directions, and rectangular Wilson loops obey an area law with a coefficient of at least $1/(28t^2)$.** Along a scaling trajectory on which the seed holds at one physical length $\ell_s$, both constants are uniform in the lattice spacing in physical units: a decay rate of at least $(\log2)/\ell_s$ and a coefficient of at least $1/(28\ell_s^2)$. (No such trajectory is known to exist.)

**Where the hypothesis is known to hold.** At strong coupling the program has established the seed at lattice side one for the original Wilson regulator, in the form with the threshold $\frac1{45}$ ([YM-R59](YM-R59-positive-coupling-control.md), [YM-R60](YM-R60-centered-starting-box.md): kernel-checked for small fixed couplings, in the normalization of those notes). By `short_seed_after_five` the cost is then at most $\frac1{80}$ at side 32, so in that range of couplings the statements of this note and of YM-R118 hold with $t=32$ without any hypothesis. These are statements of the kind that the classical strong-coupling expansions give, with constants far from optimal; they are a consistency check of the chain, not new information about the theory. At the couplings relevant for the continuum limit the seed is open.

6. **Not claimed.** Uniqueness of the Gibbs state of the infinite lattice (boundary conditions other than periodic are not treated); convergence along boxes that are not dyadic; the reconstruction of a Hilbert space and a Hamiltonian from $\omega$ and a statement about its spectrum (item 5 is the decay of correlations, which is what the gap of the transfer operators gives directly); the existence of the limit that would define a string tension (item 4 is an upper bound for each loop); anything about the continuum limit.

## Labels

| Statement | Label |
|---|---|
| Lemma 1 for the Wilson theory | paper proof here, rederived from the action by the review; it rests on the transfer representation with a pointwise positive kernel (**source-claim**: Lemma 1 of [YM-R107](YM-R107-twisted-tube-seed.md) and the manuscript); the argument is that of Theorem 8.4 of the October source |
| Lemma 2 | paper proof (the review's form) from $(\star)$ and the one-side growth of YM-R112 (both kernel-checked there as abstract statements: `YMR112W.seed_all_widths`, `YMR112W.grow3`, `YMR112W.grow4`) and the estimate (S) |
| Theorem 3 | paper proof from Lemmas 1 and 2; the chain of comparisons, the identification with a measure and the Gibbs equations are the review's |
| Theorem 4 | paper proof from Theorem 3 and Theorem 3 (d) of YM-R118 (second version; that statement was found by the review of YM-R118 and has paper proofs by the reviewer and by me) |
| Theorem 5 | paper proof here; the review of the first version, which did not contain it, derived the same bound independently |
| All of the above for the Wilson theory | **conjectured** by the rule of the program for paper proofs; reviewed by two other model families (Codex, Grok), each accepting with corrections |
| The exact tests of Lemma 1 on the three-dimensional $\mathbb Z_2$ gauge theory | **reproduced**: `ledger/evidence/YM-R119/volume_compare_z2.rs` (636 checks, no failure; replayed byte for byte by the review), and the review's independent program in link coordinates (90 inequalities, including the supremum over all observables of norm one near the threshold); another gauge model, not the Wilson theory |
| The seed; uniqueness of the Gibbs state; a statement about a Hamiltonian; the continuum | not addressed here (open) |

## 1. The volume comparison

Fix a direction $i$ and the three other sides, and let $\mathsf T=\mathsf M\mathsf K\mathsf M$ be the transfer operator of the direction $i$ on $L^2$ of the links of a slice (Lemma 1 of YM-R107 without signs). Two properties are used. It is self-adjoint, nonnegative as an operator, and trace class, so that it has eigenvalues $\lambda_0\ge\lambda_1\ge\dots\ge0$, counted with multiplicity, and an orthonormal basis of eigenvectors $(\psi_a)$. And its kernel is pointwise positive, as are all the weights of the action, because $\mathsf M$ multiplies by a positive function and the kernel of $\mathsf K$ is an integral of products of the positive function $e^{\beta a_0}$. For the side length $\ell$, $Z(\ell)=\operatorname{Tr}\mathsf T^\ell$.

Let $f$ be a local observable whose support lies between two slices at distance $s\ge0$ (it may depend on the links of $s+1$ consecutive slices and on the links of direction $i$ between them). For $s\ge1$ let $\mathsf K_f$ be the integral operator from the first of these slices to the last whose kernel is the integral, over all links in between, of $f$ times the weights of the action, the weights of the two outer slices being split as in $\mathsf T=\mathsf M\mathsf K\mathsf M$; for $s=0$ let $\mathsf K_f$ be the multiplication by $f$. Then for every period $\ell>s$
$$Z(\ell)\,\langle f\rangle_\ell=\operatorname{Tr}\big(\mathsf T^{\ell-s}\mathsf K_f\big),\qquad\mathsf K_1=\mathsf T^s,$$
and, the weights being positive, $|\langle\psi,\mathsf K_f\varphi\rangle|\le\|f\|\,\langle|\psi|,\mathsf T^s|\varphi|\rangle\le\|f\|\,\lambda_0^s\,\|\psi\|\,\|\varphi\|$ for all $\psi,\varphi$. (The formula is used only for periods $\ell>s$; everything below has $\ell-s\ge\ell/2\ge1$. At $\ell=s$ the two outer slices are identified; the first review gives an example of a bounded measurable observable for which the formula then fails in $L^2$, and the second review observes that for a finite group it can hold. The case is not needed.)

**Lemma 1.** Let $\ell$ be even, $h=\ell/2$, $p=2\log Z(h)-\log Z(\ell)\le\frac15$, and $s\le h$. Then $\lambda_0$ is simple, and with $\bar f=\langle\psi_0,\mathsf K_f\psi_0\rangle/\lambda_0^s$:
$$|\langle f\rangle_\ell-\bar f|\le\frac{2p}{1-p}\|f\|,\qquad|\langle f\rangle_{2\ell}-\bar f|\le\frac{2p}{1-p}\|f\|,\qquad|\langle f\rangle_{2\ell}-\langle f\rangle_\ell|\le5\,p\,\|f\| .$$

*Proof.* The weights $w_a=\lambda_a^h/Z(h)$ sum to one and $\sum_aw_a^2=Z(\ell)/Z(h)^2=e^{-p}\ge1-p$. Since $\sum_aw_a^2\le\max_aw_a$, $w_0\ge1-p>\frac12$; so $\lambda_0$ is simple and
$$\epsilon(h):=\sum_{a\ge1}\Big(\frac{\lambda_a}{\lambda_0}\Big)^h=\frac{1-w_0}{w_0}\le\frac p{1-p}.$$
$\epsilon(k)=\sum_{a\ge1}(\lambda_a/\lambda_0)^k$ decreases in $k$. For $k\ge s+h$, expanding the trace in the basis $(\psi_a)$ and separating $a=0$,
$$\langle f\rangle_k-\bar f=\frac{\sum_{a\ge1}\lambda_a^{k-s}\langle\psi_a,\mathsf K_f\psi_a\rangle-\bar f\,\lambda_0^k\,\epsilon(k)}{\lambda_0^k\,(1+\epsilon(k))} .$$
By the bound on $\mathsf K_f$, $|\langle\psi_a,\mathsf K_f\psi_a\rangle|\le\|f\|\lambda_0^s$ and $|\bar f|\le\|f\|$, so $|\langle f\rangle_k-\bar f|\le\|f\|\,(\epsilon(k-s)+\epsilon(k))\le2\|f\|\,\epsilon(h)$. Take $k=\ell$ and $k=2\ell$; the number $\bar f$ does not depend on $k$. By the triangle inequality the two estimates give $|\langle f\rangle_{2\ell}-\langle f\rangle_\ell|\le\frac{4p}{1-p}\|f\|$, and $\frac{4p}{1-p}\le5p$ exactly when $p\le\frac15$. $\square$

In the notation of the Result, $p=p_i(x')$ with $x'$ the box of side $h$ in the direction $i$.

## 2. Costs of dyadic boxes under the seed

From YM-R112: (P) the symmetry of $F$ under permutations of the sides; (S) a cost of at most $\frac19$ becomes at most $\frac{29}{50}$ times its square when its own side is doubled; the bound $(\star)$, $p_1(n,2n,\ell_3,\ell_4)\le\max\{1,\frac{\ell_3}n-1\}\max\{1,\frac{\ell_4}n-1\}\,\theta^{n/t}/40$ for $n$ a dyadic multiple of $t$ and dyadic $\ell_3,\ell_4\ge2t$; and the one-side growth $p_1(n,2^{j+1}n,x_3,x_4)\le(2^{j+1}-1)\,p_1(n,2n,x_3,x_4)$ for arbitrary $x_3,x_4$ (Lemma 1 there, one side at a time, with the sides 2 and 3 exchanged).

**Lemma 2.** Assume the seed at $t$. Let $y$ be a dyadic box, $i$ a direction, $h=y_i\ge t$, and suppose that the three other sides are at least $2t$ and at most $4h$. Then $p_i(y)\le\frac{27}{40}\theta^{h/t}$; if the three other sides are at most $2h$, then $p_i(y)\le\frac1{40}\theta^{h/t}$.

*Proof (the review's).* Let $d$ be the largest of the three other sides and $b,c$ the two others; by (P), $p_i(y)=p_1(h,d,b,c)$. If $d\le2h$: apply $(\star)$ at the box $(d/2,d,b,c)$, with $n=d/2\ge t$. Since $b,c\le d=2n$, both factors are one, however small $b$ and $c$ are, and the cost is at most $\theta^{n/t}/40$. The side $h$ is $n$ doubled some number of times (possibly zero), the other sides staying fixed, and by (S) a bound $e\le\theta^{n'/t}/40$ at first side $n'$ becomes $\frac{29}{50}e^2\le\theta^{2n'/t}/40$ at first side $2n'$. Hence $p_1(h,d,b,c)\le\theta^{h/t}/40$. If $d>2h$, then $d=4h$, the sides being dyadic. The one-side growth gives $p_1(h,4h,b,c)\le3\,p_1(h,2h,b,c)$, and in $(\star)$ with $n=h$ each factor is at most three because $b,c\le4h$; so $p_1(h,4h,b,c)\le3\cdot3\cdot3\cdot\theta^{h/t}/40$. $\square$

## 3. The limit state

**Theorem 3.** Assume the seed at $t$.

(a) For every local observable $f$ the limit $\omega(f)=\lim_{j\to\infty}\langle f\rangle_{C(2^jt)}$ over the cubes $C(\ell)=(\ell,\ell,\ell,\ell)$ exists. For every dyadic box $x$ with smallest side $m\ge32t$, and every local observable whose support has extent at most $m/2$ in every direction,
$$|\langle f\rangle_x-\omega(f)|\le24\,\|f\|\,\theta^{m/(2t)} .$$

(b) $\omega$ is linear, positive and normalized, and it is the integral with respect to a probability measure on the configurations of the infinite lattice. It is invariant under the translations and under the permutations and reflections of the coordinate axes.

(c) $\omega$ satisfies the equations of Dobrushin, Lanford and Ruelle for the Wilson action: for every finite set $D$ of links and all bounded local $f$ and $g$ with $g$ not depending on the links of $D$, $\omega(gf)=\omega(g\,\gamma_Df)$, where $\gamma_D$ is the conditional expectation of the Wilson action in $D$ with the other links fixed.

*Proof.* (a) (The chain is the review's; the first version used a cruder one and needed a condition on the aspect ratio.) Let $x$ be a dyadic box with smallest side $m\ge32t$. For $r=2^jm$, $j\ge0$, let $x^{(r)}$ be the box with sides $\min(x_i,r)$; so $x^{(m)}=C(m)$ and $x^{(r)}=x$ for large $r$. To pass from $x^{(r)}$ to $x^{(2r)}$, double from $r$ to $2r$, one at a time, the sides with $x_i\ge2r$; there are at most three, since a side of length $m$ is never doubled. Consider one of these doublings, of a side $j$ of a box $z$: $z_j=r$ and the other sides of $z$ lie between $m$ and $2r$. The box $z'$ with the side $j$ halved has $z'_j=h=r/2$ and its other sides between $m\ge2t$ and $4h$, so by Lemma 2 $p_j(z')\le\frac{27}{40}\theta^{r/(2t)}\le\frac15$, and by Lemma 1 (the extent of the support is at most $m/2\le h$)
$$|\langle f\rangle_{D_jz}-\langle f\rangle_z|\le5\cdot\tfrac{27}{40}\,\theta^{r/(2t)}\,\|f\| .$$
The same holds for the four doublings that lead from the cube $C(r)$ to the cube $C(2r)$. So the sequence $\langle f\rangle_{C(2^jm)}$ is Cauchy; its limit does not depend on the cube from which one starts, because all dyadic cubes lie in one chain; call it $\omega(f)$. With $v=\theta^{m/(2t)}\le2^{-16}$, the errors from $x$ to $C(m)$ (at most three at each scale) and from $C(m)$ to the limit (four at each scale) add up to at most
$$7\cdot5\cdot\tfrac{27}{40}\,\|f\|\sum_{j\ge0}v^{2^j}\le\frac{23.625}{1-v}\,\|f\|\,v\le24\,\|f\|\,\theta^{m/(2t)} .$$

(b) Linearity, positivity and normalization pass to the limit. For the measure (the review's argument): on a fixed finite set $E$ of links the estimate of (a) is uniform over all Borel functions of the links of $E$ of norm at most one, so the marginals on $E$ of the periodic measures on the cubes converge in total variation; their limits are probability measures, they are consistent under restriction, and the Kolmogorov extension theorem for a countable product of compact groups (cited, not proved here) gives a probability measure on the product space that integrates every local observable to $\omega(f)$. Each cube expectation is invariant under translations and under the signed permutations of the axes (a reflected link is traversed backwards and its variable is inverted; Haar measure and the real traces of the plaquettes are preserved), and for a fixed observable and its image one takes cubes that contain both.

(c) (The review's.) On a dyadic cube of side at least $32t$ that contains $D$, the supports of $f$ and $g$ and the plaquettes that meet $D$, without periodic identifications, and whose side is at least twice the extent of all these sets, Fubini's theorem gives $\langle gf\rangle=\langle g\,\gamma_Df\rangle$; $\gamma_Df$ is bounded and local; let the cube grow. $\square$

So the periodic states have one limit along the dyadic boxes. This is uniqueness of the limit within one class of boundary conditions. It is not the uniqueness question of the program, which concerns the continuum hierarchy across volumes, and it is not uniqueness of the Gibbs state.

## 4. The area law in the limit state

**Theorem 4.** Assume the seed at $t$. For every rectangular loop with sides $R,T\ge1$ in a coordinate plane, $\omega(W(R\times T))\le\exp\big(-RT/(28t^2)\big)$.

*Proof.* Let $k\ge1$ with $2^{k+3}t\ge\max(R,T)$, and $L=2^{k+4}t\ge32t$. By Theorem 3 (d) of YM-R118 (third version, in which Lemma 1 carries the sign $\delta\ge0$, input (A)), on the periodic cube $L^4$ the loop, in whatever coordinate plane it lies, satisfies $\langle W(R\times T)\rangle\le9^{T/L}\exp(-RT/(28t^2))$, its sides being at most $L/2$. $W$ is a local observable of sup norm at most one whose support has extent at most $L/2$, so by Theorem 3 (a) $\omega(W)\le9^{T/L}\exp(-RT/(28t^2))+24\,\theta^{L/(2t)}$. Let $k\to\infty$. $\square$

**Remarks.** (1) *Without YM-R118.* The review worked out what the volume comparison gives with YM-R112 alone: with $u=\log(1/\theta)$ and $X=RT/t^2$, a bound $\omega(W)\le e^{-\eta X/\log X}$ for large $X$, for some $\eta>0$ depending on $u$. The constant is disputed between the reviews: the first obtained every $\eta<u^2/18$ with its own estimate of the error of the comparison, the second every $\eta<u^2/32$ from the estimates as cited here, and found that the cited estimates do not give $18$. The remark is used for nothing. This is an upper bound obtained by inserting the estimates of YM-R112; nothing shows that those estimates could not give more. The linear growth lemma of YM-R118 is what gives the full area in the exponent. (2) Theorem 3 does not use the vortex or the flux sectors; it is a statement about the periodic states under the seed. (3) The first version derived Theorem 4 from the wide tori of the first version of YM-R118 and the invariance of $\omega$; with the cubes of its second version the invariance is not needed.

## 5. Exponential clustering

**Theorem 5.** Assume the seed at $t$. Let $f,g$ be local observables, $i$ a coordinate direction, and suppose that the support of $f$ lies between two slices of the direction $i$ at distance $s_1$, the support of $g$ between two slices at distance $s_2$, and that $d\ge1$ steps of the direction $i$ lie between the last slice of $f$ and the first slice of $g$. Then $|\omega(fg)-\omega(f)\omega(g)|\le\|f\|\,\|g\|\,\theta^{d/t}$.

*Proof.* On the cube $C(\ell)$, $\ell$ a dyadic multiple of $t$ with $\ell\ge2(s_1+d+s_2)$ and $\ell\ge4t$, take the direction $i$ as time and use the notation of Section 1 with the slice $(\ell,\ell,\ell)$, $h=\ell/2$. The cost is $p=p_i(h,\ell,\ell,\ell)=\kappa(h)\le\theta^{h/t}/40$ by the cube case of $(\star)$.

The product $fg$ is a local observable supported between two slices at distance $S=s_1+d+s_2$, and its insertion operator is $\mathsf K_{fg}=\mathsf K_f\,\mathsf T^d\,\mathsf K_g$: between the two supports the weights are those of $d$ free steps, and the weights of the slices where the factors meet are split as in $\mathsf T=\mathsf M\mathsf K\mathsf M$. Let $\mathsf P_0$ be the projection on $\psi_0$. Since $\mathsf T^d=\lambda_0^d\mathsf P_0+\mathsf T^d(1-\mathsf P_0)$ and $\|\mathsf T^d(1-\mathsf P_0)\|=\lambda_1^d$,
$$\overline{fg}=\frac{\langle\psi_0,\mathsf K_f\mathsf T^d\mathsf K_g\psi_0\rangle}{\lambda_0^{S}}=\bar f\,\bar g+\frac{\langle\mathsf K_f^*\psi_0,\mathsf T^d(1-\mathsf P_0)\mathsf K_g\psi_0\rangle}{\lambda_0^{S}},\qquad\big|\overline{fg}-\bar f\bar g\big|\le\|f\|\,\|g\|\Big(\frac{\lambda_1}{\lambda_0}\Big)^d,$$
by the bounds $\|\mathsf K_f\|\le\|f\|\lambda_0^{s_1}$ and $\|\mathsf K_g\|\le\|g\|\lambda_0^{s_2}$ of Section 1. From the proof of Lemma 1, $(\lambda_1/\lambda_0)^h\le\epsilon(h)\le p/(1-p)\le\theta^{h/t}$, because $40(1-p)\ge1$; so $\lambda_1/\lambda_0\le\theta^{1/t}$.

By Lemma 1 for the three observables $fg$, $f$, $g$ (each of extent at most $h$), with $\eta=2p/(1-p)$: $|\langle fg\rangle-\overline{fg}|\le\eta\|f\|\|g\|$, $|\langle f\rangle-\bar f|\le\eta\|f\|$, $|\langle g\rangle-\bar g|\le\eta\|g\|$, all expectations on $C(\ell)$. Hence
$$\big|\langle fg\rangle_{C(\ell)}-\langle f\rangle_{C(\ell)}\langle g\rangle_{C(\ell)}\big|\le\|f\|\,\|g\|\,\big(\theta^{d/t}+3\eta\big),$$
and $\eta\le\theta^{\ell/(2t)}/19\to0$. Let $\ell\to\infty$ along the dyadic cubes and use Theorem 3 (a). $\square$

The rate $\log(1/\theta)/t$ is the uniform bound for the gap of the periodic transfer operators on the slices of the cubes that the recurrence of the program gives; Theorem 5 transports it to the limit state. The review, which had the first version without this theorem, arrived at the same bound by the same factorization (its Section 7), and notes that the argument is the slab factorization of the October source (YM-R04, item (f)).

## 6. Evidence

- `ledger/evidence/YM-R119/volume_compare_z2.rs`, `volume_compare_z2.txt`: `rustc -O volume_compare_z2.rs && ./volume_compare_z2` (half a minute). Three-dimensional $\mathbb Z_2$ gauge theory on $L_1\times L_2\times\ell$, slices $2\times2$, $2\times3$, $2\times4$, $\beta=0.20,\ldots,0.80$, by exact diagonalization of the transfer operator of the third direction with eigenvectors. Observables of sup norm one: a plaquette of a slice, the product of two adjacent plaquettes of a slice (thickness $s=0$), and a plaquette with two links in the third direction ($s=1$). For $h=1,\ldots,32$ in the 53 cases with $p(h)\le\frac14$: the three inequalities of Lemma 1 (with the constant $\frac{4p}{1-p}$ in the last) and the bound $|\bar f|\le1$. 636 checks (477 inequalities and 159 checks of the norm), no failure. The observed differences are far below the bound (for example $9\cdot10^{-5}$ against $0.27$ on the slice $2\times4$ at $\beta=0.35$, $h=2$), as expected: the bound uses only the total weight of the excited states.
- The review's independent evidence (`ledger/evidence/YM-R119r/` on its branch): the same model in link coordinates with a gauge-fixed orbit basis; five rows of the output above reproduced; observables up to thickness $s=h$, including one that fills a strip in the transfer direction; and, at a cost $p=0.19975$ just below the threshold, the supremum of the doubling error over all observables of norm one, $0.0425$ against the bound $5p=0.9988$. 90 inequalities, no failure.
- The proofs of Lemma 2 and of Theorems 3 to 5 are arithmetic on the statements cited; no program accompanies them.

## 7. Review, and what changed

The review YM-R119r (Codex, December 10) of the first version: accept with corrections; no fatal finding; Theorem 4 accepted conditionally on YM-R118.

- **The trace identity** was stated for every period $\ell\ge s$; it requires $\ell>s$ (Section 1). No use was affected.
- **The measure.** The first version said that compactness gives the measure; for bounded Borel observables one needs the convergence of the marginals in total variation, which the uniform estimate supplies (Theorem 3 (b)).
- **The scope of the convergence.** The first version proved it under a condition on the aspect ratio while its title read as unrestricted. The review gave the chain that removes the condition (Lemma 2 in its present form and the proof of Theorem 3 (a)); the bound improved from $\theta^{m/(4t)}$ times a power of the aspect ratio to $24\,\theta^{m/(2t)}$.
- **Remark (1)** claimed that the comparison with YM-R112 gives "only" an exponent $RT/\log(RT)$; it is now stated as the bound that this route gives, with the review's constant.
- **Minor:** the two kinds of positivity are named in Lemma 1; the threshold on the scale in Theorem 4 now includes the size of the loop; the count of the checks is broken down.
- **Added after the first version:** Theorem 5 (derived independently by the review), Theorem 3 (c) (the review's), and the proof of Theorem 4 through the cubes of the second version of YM-R118.

The review YM-R119g (Grok 4.7, unattended, December 10) of the second version: accept with corrections; no fatal finding. It checked Lemmas 1 and 2, the chain and the constant 24 of Theorem 3, Theorem 4 (conditionally on its own review of YM-R118, which asks for the sign in Lemma 1 there), and every step of Theorem 5, and tested the inequalities on a transfer matrix.

- **Substantive: the constant of Remark (1)**, from $18$ to "some $\eta>0$", with both reviews' constants recorded. The remark is used for nothing.
- **Substantive, conditional:** Theorem 4 now cites the third version of YM-R118, with the sign restored in its Lemma 1.
- **Minor:** self-adjointness named in Section 1; the parenthetical on periods equal to the thickness rewritten (the reviews differ on it, and it is not needed); the triangle inequality and the product $3\cdot3\cdot3$ displayed; the Kolmogorov extension named as cited; the size of the cube in Theorem 3 (c).
- **Recorded, not changed:** the review found that a gas model on the boxes $(1,8,8,4)$ and $(1,8,8,8)$ exceeds the bound of Lemma 2; those boxes lie outside its hypothesis (a side shorter than $2t$), so this marks the boundary of the statement, not a counterexample.

## Not done, not checked

- Theorem 5 and the present form of Theorems 3 and 4 were read by the second review in this wording; the first review derived Theorem 5 and Theorem 3 (a) independently.
- Nothing is kernel-checked in this note.
- I did not open the October source again (the comparison with its Theorems is through the digest YM-R04).
- Clustering in directions that are not coordinate directions; the reconstruction of a transfer operator for $\omega$ and its spectrum; the relation of Theorem 5 to the formal statements of the program's chain (`conditional_gap_short` and its relatives), which I did not open for this note.
- Boxes that are not dyadic; boundary conditions other than periodic.

## Literature

Lemma 1 is the volume comparison of the October source for the two-dimensional $O(3)$ model (its Theorem 8.4, digest YM-R04, item (e)); its spectral argument is the elementary one of transfer-matrix theory. The bound of Theorem 4 rests on the input (W) of YM-R107b, whose mechanism is classical: Borgs and Seiler (Communications in Mathematical Physics 91 (1983), Lemma II.8 and (II.48)–(II.50)) prove the step from electric-flux confinement to Wilson's criterion for string tensions defined as limits ([YM-R123](YM-R123-borgs-seiler-1983.md)). The unattended draft [YM-R122](YM-R122-literature-wide-tori.md) found no statement in the sources it opened that derives a unique periodic limit, clustering and an area law from one periodic inequality.

## Questions that remain

1. Is the statement of Theorems 4 and 5 for one state already a consequence of known results once the uniform bound on the costs is assumed? The literature note [YM-R122](YM-R122-literature-wide-tori.md) (unreviewed) found none in the sources it opened; the closest, a theorem of Chatterjee, assumes decay of correlations under all boundary conditions and proceeds by a coupling.
2. The factorization $\mathsf K_{fg}=\mathsf K_f\mathsf T^d\mathsf K_g$ for the Wilson kernel, written out link by link (both reviews accepted it as a paper argument).
