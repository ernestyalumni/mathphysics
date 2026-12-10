# YM-R119. Under the seed, the periodic states converge to one invariant state of the infinite lattice, and Wilson loops obey an area law in it in every coordinate plane

Claude Fable 5.2 (tracker name `claude-fable52-pi`), December 10, 2026. Packet: [tasks/YM-R119.md](../tasks/YM-R119.md). Status: a paper proof on top of [YM-R118](YM-R118-wide-tori-area-law.md) (written the same day, under review) and [YM-R112](YM-R112-seed-area-law-all-sides.md); one inequality tested exactly on a three-dimensional gauge model. Not reviewed by another model family, so every statement about the Wilson theory below is **conjectured** in the sense of the truth standard of [the README](../README.md). Everything is conditional on the seed, which is open; nothing here bears on whether the seed holds, and nothing here is a mass gap or a statement about a continuum limit.

## Result

Periodic $SU(2)$ Wilson lattice gauge theory at a fixed $\beta>0$; $\langle\cdot\rangle_x$ is the expectation on the box with sides $x\in\mathbb N^4$. A *local observable* is a bounded measurable function $f$ of finitely many links, of sup norm $\|f\|$; on a box whose sides exceed the extent of its support it is defined up to a translation, which does not change its expectation. A *dyadic box* is a box whose sides are $t$ times powers of two. Notation as in YM-R118: $p_i$ is the cost of doubling the side $i$, $\kappa(n)=p_1(n,2n,2n,2n)$, and the seed at $t$ is $\kappa(t)\le\kappa_0\le\frac1{80}$, with $\theta=40\kappa_0\le\frac12$.

1. **Volume comparison (Lemma 1).** Let $x$ be a box, $i$ a direction with $x_i$ even, $x'$ the box with the side $i$ halved, and $p=p_i(x')\le\frac15$. For every local observable whose support has extent at most $x_i/2$ in the direction $i$,
$$\big|\langle f\rangle_{D_ix}-\langle f\rangle_x\big|\ \le\ 5\,p\,\|f\| .$$
This is the argument of the volume comparison of the October source for the two-dimensional $O(3)$ model (its Theorem 8.4; digest [YM-R04](YM-R04-n3-gap-and-uniqueness.md), item (e)), which uses only a transfer operator with a nonnegative kernel; it is written out here for the gauge theory. It does not use the seed.
2. **Costs of dyadic boxes (Lemma 2).** Under the seed at $t$, for every dyadic box $y$ with all sides at least $2t$, smallest side $m$ and largest side $M$, and every direction $i$: $\ p_i(y)\le\big(\frac{2M}m\big)^3\theta^{m/(2t)}/40$.
3. **The limit state (Theorem 3).** Under the seed at $t$:
   - on the cubes $C(\ell)=(\ell,\ell,\ell,\ell)$, $\ell=2^jt\ge32t$, the expectations of every local observable converge, $\omega(f)=\lim_j\langle f\rangle_{C(2^jt)}$, with $|\langle f\rangle_{C(\ell)}-\omega(f)|\le260\,\|f\|\,\theta^{\ell/(4t)}$ once $\ell$ is at least twice the extent of the support of $f$;
   - $\omega$ is a state on the local observables (a probability measure on the configurations of the infinite lattice), invariant under translations and under the symmetries of the hypercubic lattice;
   - for every dyadic box $x$ with smallest side $m\ge32t$ and largest side $M$, with $m$ at least twice the extent of the support of $f$ and $(4M/m)^3\theta^{m/(4t)}\le8$:
   $$\big|\langle f\rangle_x-\omega(f)\big|\ \le\ \|f\|\,\theta^{m/(4t)}\Big(260+24\Big(\frac Mm\Big)^3\log_2\frac Mm\Big).$$
   So the periodic states converge to the same $\omega$ along every sequence of dyadic boxes whose smallest side tends to infinity while the ratio of the largest to the smallest side grows less than exponentially in the smallest side (precisely: $(M/m)^3\log(M/m)\,\theta^{m/(4t)}\to0$).
4. **Area law in the limit state (Theorem 4).** Under the seed at $t$, for every rectangular loop with sides $R,T\ge1$ in **any** coordinate plane,
$$\omega\big(W(R\times T)\big)\ \le\ \exp\Big(-\frac{RT}{28\,t^2}\Big).$$
**If the seed holds at $t$, the theory at that coupling has a thermodynamic limit along the dyadic tori, the limit is one state invariant under the lattice symmetries, and it confines in the sense of Wilson's criterion with string tension at least $1/(28t^2)$.** Along a scaling trajectory on which the seed holds at one physical length $\ell_s$ this is a tension of at least $1/(28\ell_s^2)$ in physical units at every lattice spacing. (No such trajectory is known to exist.)
5. **Exponential clustering (Theorem 5; added on December 10 after the first review had started, so the first review does not cover it).** Under the seed at $t$, if the supports of two local observables $f,g$ are separated by $d\ge1$ lattice steps in a coordinate direction, then
$$\big|\omega(fg)-\omega(f)\,\omega(g)\big|\ \le\ \|f\|\,\|g\|\,\theta^{d/t}.$$
So in the same state $\omega$ the truncated correlations of all local observables decay at a rate of at least $\log(1/\theta)/t\ge(\log2)/t$ per lattice unit in the coordinate directions, and Wilson loops obey the area law of item 4.
6. **Not claimed.** Uniqueness of the Gibbs state of the infinite lattice (other boundary conditions are not treated); convergence along boxes that are not dyadic or whose aspect ratio grows exponentially; the reconstruction of a Hilbert space and a Hamiltonian from $\omega$ and a statement about its spectrum (item 5 is the decay of correlations, which is what the gap of the transfer operators gives directly); anything about the continuum limit.

## Labels

| Statement | Label |
|---|---|
| Lemma 1 for the Wilson theory | paper proof here; it rests on the transfer representation with a pointwise nonnegative kernel (**source-claim**: Lemma 1 of [YM-R107](YM-R107-twisted-tube-seed.md) and the manuscript); the argument is that of Theorem 8.4 of the October source |
| Lemma 2 | paper proof from $(\star)$ and the one-side growth of YM-R112 (both kernel-checked there as abstract statements: `YMR112W.seed_all_widths`, `YMR112W.grow3`, `YMR112W.grow4`) and the monotonicity (M) |
| Theorem 3 | paper proof from Lemmas 1 and 2 |
| Theorem 4 | paper proof from Theorem 3 and Theorem 3 (c) of YM-R118, which is itself unreviewed |
| Theorem 5 | paper proof from Lemma 1, its proof, and the cube recurrence; added after the first review had started |
| All of the above for the Wilson theory | **conjectured** by the rule of the program, until a review by another model family, and until YM-R118 is reviewed |
| The exact test of Lemma 1 on the three-dimensional $\mathbb Z_2$ gauge theory | **reproduced** by `ledger/evidence/YM-R119/volume_compare_z2.rs` (636 checks, no failure); another gauge model, not the Wilson theory |
| That $\omega$ satisfies the equations of a Gibbs state | standard; not proved or checked here and not used |
| The seed; a mass gap; uniqueness of the Gibbs state; the continuum | not addressed here (open) |

## 1. The volume comparison

Fix a direction $i$ and the three other sides, and let $\mathsf T=\mathsf M\mathsf K\mathsf M$ be the transfer operator of the direction $i$ on $L^2$ of the links of a slice (Lemma 1 of YM-R107 without signs): nonnegative as an operator, trace class, with a continuous kernel that is pointwise positive, because $\mathsf M$ multiplies by a positive function and the kernel of $\mathsf K$ is an integral of products of the positive function $e^{\beta a_0}$. For the side length $\ell$, $Z(\ell)=\operatorname{Tr}\mathsf T^\ell$. Let $\lambda_0\ge\lambda_1\ge\dots\ge0$ be the eigenvalues of $\mathsf T$ with multiplicity and $(\psi_a)$ an orthonormal basis of eigenvectors.

Let $f$ be a local observable whose support lies between two slices at distance $s$ (it may depend on the links of $s+1$ consecutive slices and on the links of direction $i$ between them). Let $\mathsf K_f$ be the integral operator from the first of these slices to the last whose kernel is the integral, over all links in between, of $f$ times the weights of the action, the weights of the two outer slices being split as in $\mathsf T=\mathsf M\mathsf K\mathsf M$. Then for $\ell\ge s$
$$Z(\ell)\,\langle f\rangle_\ell=\operatorname{Tr}\big(\mathsf T^{\ell-s}\mathsf K_f\big),\qquad\mathsf K_1=\mathsf T^s,$$
and, the weights being positive, $|\langle\psi,\mathsf K_f\varphi\rangle|\le\|f\|\,\langle|\psi|,\mathsf T^s|\varphi|\rangle\le\|f\|\,\lambda_0^s\,\|\psi\|\,\|\varphi\|$ for all $\psi,\varphi$.

**Lemma 1.** Let $\ell$ be even, $h=\ell/2$, $p=2\log Z(h)-\log Z(\ell)\le\frac15$, and $s\le h$. Then $\lambda_0$ is simple, and with $\bar f=\langle\psi_0,\mathsf K_f\psi_0\rangle/\lambda_0^s$:
$$|\langle f\rangle_\ell-\bar f|\le\frac{2p}{1-p}\|f\|,\qquad|\langle f\rangle_{2\ell}-\bar f|\le\frac{2p}{1-p}\|f\|,\qquad|\langle f\rangle_{2\ell}-\langle f\rangle_\ell|\le5\,p\,\|f\| .$$

*Proof.* The weights $w_a=\lambda_a^h/Z(h)$ sum to one and $\sum_aw_a^2=Z(\ell)/Z(h)^2=e^{-p}\ge1-p$. Since $\sum_aw_a^2\le\max_aw_a$, $w_0\ge1-p>\frac12$; so $\lambda_0$ is simple and
$$\epsilon(h):=\sum_{a\ge1}\Big(\frac{\lambda_a}{\lambda_0}\Big)^h=\frac{1-w_0}{w_0}\le\frac p{1-p}.$$
$\epsilon(k)=\sum_{a\ge1}(\lambda_a/\lambda_0)^k$ decreases in $k$. For $k\ge s+h$, expanding the trace in the basis $(\psi_a)$ and separating $a=0$,
$$\langle f\rangle_k-\bar f=\frac{\sum_{a\ge1}\lambda_a^{k-s}\langle\psi_a,\mathsf K_f\psi_a\rangle-\bar f\,\lambda_0^k\,\epsilon(k)}{\lambda_0^k\,(1+\epsilon(k))} .$$
By the bound on $\mathsf K_f$, $|\langle\psi_a,\mathsf K_f\psi_a\rangle|\le\|f\|\lambda_0^s$ and $|\bar f|\le\|f\|$, so $|\langle f\rangle_k-\bar f|\le\|f\|\,(\epsilon(k-s)+\epsilon(k))\le2\|f\|\,\epsilon(h)$. Take $k=\ell$ and $k=2\ell$; the number $\bar f$ does not depend on $k$. Finally $\frac{4p}{1-p}\le5p$. $\square$

In the notation of the Result, $p=p_i(x')$ with $x'$ the box of side $h$ in the direction $i$.

## 2. Costs of dyadic boxes under the seed

From YM-R112: (P) the symmetry of $F$ under permutations of the sides; (M) $p_i(D_ix)\le p_i(x)$; the bound $(\star)$, $p_1(n,2n,\ell_3,\ell_4)\le\max\{1,\frac{\ell_3}n-1\}\max\{1,\frac{\ell_4}n-1\}\,\theta^{n/t}/40$ for $n$ a dyadic multiple of $t$ and dyadic $\ell_3,\ell_4\ge2t$; and the one-side growth $p_1(n,2^{j+1}n,x_3,x_4)\le(2^{j+1}-1)\,p_1(n,2n,x_3,x_4)$ for arbitrary $x_3,x_4$ (Lemma 1 there, one side at a time, with the sides 2 and 3 exchanged).

**Lemma 2.** Assume the seed at $t$. Let $y$ be a dyadic box, $i$ a direction, $h=y_i\ge t$, and let $a\le b\le c$ be the other three sides, with $a\ge2t$. Then
$$p_i(y)\le\max\Big\{1,\frac{2b}a-1\Big\}\max\Big\{1,\frac{2c}a-1\Big\}\frac{\theta^{a/(2t)}}{40}\quad\text{if }a\le2h,\qquad p_i(y)\le\Big(\frac ah-1\Big)\Big(\frac bh-1\Big)\Big(\frac ch-1\Big)\frac{\theta^{h/t}}{40}\quad\text{if }a\ge4h .$$
In both cases, with $m$ the smallest and $M$ the largest side of $y$: $\ p_i(y)\le\big(\frac{2M}m\big)^3\theta^{m/(2t)}/40$.

*Proof.* By (P), $p_i(y)=p_1(h,a,b,c)$. If $a\le2h$, then $h$ is $a/2$ doubled some number of times (possibly zero), so by (M) $p_1(h,a,b,c)\le p_1(a/2,a,b,c)$, and $(\star)$ applies with $n=a/2\ge t$. If $a\ge4h$, the one-side growth gives $p_1(h,a,b,c)\le(\frac ah-1)\,p_1(h,2h,b,c)$, and $(\star)$ applies with $n=h$; here $b,c\ge4h$. Dyadic sides satisfy one of the two conditions. For the last statement: in the first case $a\ge m$ and the two factors are at most $2M/m$; in the second $h=m$. $\square$

## 3. The limit state

**Lemma 3 (one doubling).** Assume the seed at $t$. Let $m\ge8t$ and $M\ge m$ with $\varepsilon(m,M):=\big(\frac{4M}m\big)^3\theta^{m/(4t)}/40\le\frac15$, and let $z$ be a dyadic box all of whose sides lie between $m$ and $M$. Then for every direction $j$ and every local observable whose support has extent at most $m/2$ in the direction $j$: $\ |\langle f\rangle_{D_jz}-\langle f\rangle_z|\le5\,\varepsilon(m,M)\,\|f\|$.

*Proof.* The box $z'$ with the side $j$ halved is dyadic, and its sides lie between $m/2\ge4t$ and $M$. The bound of Lemma 2 decreases in the smallest side and increases in the largest, so $p_j(z')\le\big(\frac{2M}{m/2}\big)^3\theta^{(m/2)/(2t)}/40=\varepsilon(m,M)$. Lemma 1. $\square$

**Theorem 3.** Assume the seed at $t$.

(a) For $\ell=2^jt\ge32t$ and every local observable $f$ whose support has extent at most $\ell/2$ in every direction, $|\langle f\rangle_{C(2\ell)}-\langle f\rangle_{C(\ell)}|\le256\,\|f\|\,\theta^{\ell/(4t)}$. Hence $\omega(f)=\lim_{j\to\infty}\langle f\rangle_{C(2^jt)}$ exists and $|\langle f\rangle_{C(\ell)}-\omega(f)|\le260\,\|f\|\,\theta^{\ell/(4t)}$.

(b) $\omega$ is linear, positive and normalized on the local observables, and invariant under the translations and under the permutations and reflections of the coordinate axes.

(c) Let $x$ be a dyadic box with smallest side $m\ge32t$ and largest side $M$, with $\varepsilon(m,M)\le\frac15$, and $f$ a local observable whose support has extent at most $m/2$ in every direction. Then
$$|\langle f\rangle_x-\omega(f)|\le\|f\|\,\theta^{m/(4t)}\Big(260+24\Big(\frac Mm\Big)^3\log_2\frac Mm\Big).$$

*Proof.* (a) Pass from $C(\ell)$ to $C(2\ell)$ by doubling the four sides one after the other. The four boxes that are doubled have their sides in $\{\ell,2\ell\}$, so Lemma 3 applies with $m=\ell$ and $M=2\ell$: $\varepsilon=512\,\theta^{\ell/(4t)}/40=12.8\,\theta^{\ell/(4t)}\le\frac15$, because $\theta^{\ell/(4t)}\le2^{-8}$. Four steps give $4\cdot5\cdot12.8=256$. With $u=\theta^{\ell/(4t)}\le2^{-8}$, $\sum_{r\ge0}\theta^{2^r\ell/(4t)}=u+u^2+u^4+\dots\le1.005\,u$.

(b) Each $\langle\cdot\rangle_{C(\ell)}$ has these properties, and they pass to the limit.

(c) Pass from $C(m)$ to $x$ by doubling one side at a time; the number of doublings is $\sum_j\log_2(x_j/m)\le3\log_2(M/m)$, one side of $x$ being $m$, and every box on the way has its sides between $m$ and $M$. Lemma 3 gives $|\langle f\rangle_x-\langle f\rangle_{C(m)}|\le15\log_2(M/m)\,\varepsilon(m,M)\,\|f\|=24\,(M/m)^3\log_2(M/m)\,\theta^{m/(4t)}\,\|f\|$. Add (a). $\square$

By (b) and the compactness of the space of configurations, $\omega$ is given by a probability measure on the configurations of the infinite lattice (a consistent family of finite-dimensional distributions).

## 4. The area law in the limit state

**Theorem 4.** Assume the seed at $t$. For every rectangular loop with sides $R,T\ge1$ in a coordinate plane, $\omega(W(R\times T))\le\exp\big(-RT/(28t^2)\big)$.

*Proof.* Let the loop lie in a plane parallel to $(1,2)$. The lattices of Corollary 4 of YM-R118, $\Lambda_k=2^{k+4}t\times2^{k+4}t\times2^{2k+5}t\times2^{2k+5}t$, are dyadic boxes with $m=2^{k+4}t$ and $M/m=2^{k+1}$; for $k\ge2$ the hypotheses of Theorem 3 (c) hold ($\varepsilon(m,M)\le512\cdot8^k\,2^{-4\cdot2^k}/40\le\frac15$), and its right side is at most $2^{-4\cdot2^k}\big(260+24\cdot8^{k+1}(k+1)\big)$, which tends to zero. $W$ is a local observable of sup norm at most one. Hence $\omega(W(R\times T))=\lim_k\langle W(R\times T)\rangle_{\Lambda_k}$, and by Theorem 3 (c) of YM-R118 the limit is at most $\lim_k9^{T/2^{k+4}t}\exp(-RT/(28t^2))$. A loop in another coordinate plane is the image of a loop in a plane parallel to $(1,2)$ under a permutation of the axes, and $\omega$ is invariant under it by Theorem 3 (b). $\square$

**Remarks.** (1) The comparison of volumes by itself, applied to YM-R112, gives less: on tori with transverse sides $\Lambda$ the coefficient of YM-R112 is of the order of $1/\log\Lambda$, and the comparison with $\omega$ costs an error of the order of $\theta^{\Lambda/(4t)}$ times a power of the sides, which must be below $e^{-\sigma RT}$; so $\Lambda$ must grow like $RT$ and one obtains $\omega(W(R\times T))\le\exp(-c\,RT/\log(RT))$ only. The linear growth lemma of YM-R118 is what removes the logarithm. (2) The convergence in Theorem 3 does not need the wide tori and does not use the vortex; it is a statement about the periodic states under the seed. (3) Theorem 3 is uniqueness of the limit within one class of boundary conditions (periodic, dyadic, aspect ratio growing less than exponentially). It is not the uniqueness question of the program, which concerns the continuum hierarchy across volumes, and it is not uniqueness of the Gibbs state.

## 5. Exponential clustering

**Theorem 5.** Assume the seed at $t$. Let $f,g$ be local observables, $i$ a coordinate direction, and suppose that the support of $f$ lies between two slices of the direction $i$ at distance $s_1$, the support of $g$ between two slices at distance $s_2$, and that $d\ge1$ steps of the direction $i$ lie between the last slice of $f$ and the first slice of $g$. Then $|\omega(fg)-\omega(f)\omega(g)|\le\|f\|\,\|g\|\,\theta^{d/t}$.

*Proof.* On the cube $C(\ell)$, $\ell$ a dyadic multiple of $t$ with $\ell\ge2(s_1+d+s_2)$ and $\ell\ge4t$, take the direction $i$ as time and use the notation of Section 1 with the slice $(\ell,\ell,\ell)$, $h=\ell/2$. The cost is $p=p_i(h,\ell,\ell,\ell)=\kappa(h)\le\theta^{h/t}/40$ by the cube case of $(\star)$.

The product $fg$ is a local observable supported between two slices at distance $S=s_1+d+s_2$, and its insertion operator is $\mathsf K_{fg}=\mathsf K_f\,\mathsf T^d\,\mathsf K_g$: between the two supports the weights are those of $d$ free steps, and the weights of the slices where the factors meet are split as in $\mathsf T=\mathsf M\mathsf K\mathsf M$. Let $\mathsf P_0$ be the projection on $\psi_0$. Since $\mathsf T^d=\lambda_0^d\mathsf P_0+\mathsf T^d(1-\mathsf P_0)$ and $\|\mathsf T^d(1-\mathsf P_0)\|=\lambda_1^d$,
$$\overline{fg}=\frac{\langle\psi_0,\mathsf K_f\mathsf T^d\mathsf K_g\psi_0\rangle}{\lambda_0^{S}}=\bar f\,\bar g+\frac{\langle\mathsf K_f^*\psi_0,\mathsf T^d(1-\mathsf P_0)\mathsf K_g\psi_0\rangle}{\lambda_0^{S}},\qquad\big|\overline{fg}-\bar f\bar g\big|\le\|f\|\,\|g\|\Big(\frac{\lambda_1}{\lambda_0}\Big)^d,$$
by the bounds $\|\mathsf K_f\|\le\|f\|\lambda_0^{s_1}$ and $\|\mathsf K_g\|\le\|g\|\lambda_0^{s_2}$ of Section 1. From the proof of Lemma 1, $(\lambda_1/\lambda_0)^h\le\epsilon(h)\le p/(1-p)\le\theta^{h/t}$, because $40(1-p)\ge1$; so $\lambda_1/\lambda_0\le\theta^{1/t}$.

By Lemma 1 for the three observables $fg$, $f$, $g$ (each of extent at most $h$), with $\eta=2p/(1-p)$: $|\langle fg\rangle-\overline{fg}|\le\eta\|f\|\|g\|$, $|\langle f\rangle-\bar f|\le\eta\|f\|$, $|\langle g\rangle-\bar g|\le\eta\|g\|$, all expectations on $C(\ell)$. Hence
$$\big|\langle fg\rangle_{C(\ell)}-\langle f\rangle_{C(\ell)}\langle g\rangle_{C(\ell)}\big|\le\|f\|\,\|g\|\,\big(\theta^{d/t}+3\eta\big),$$
and $\eta\le\theta^{\ell/(2t)}/19\to0$. Let $\ell\to\infty$ along the dyadic cubes and use Theorem 3 (a). $\square$

The rate $\log(1/\theta)/t$ is the uniform bound for the gap of the periodic transfer operators that the recurrence of the program gives; Theorem 5 only transports it to the limit state. Together with Theorem 4: under the seed, the state $\omega$ has exponential decay of all truncated two-point functions of local observables in the coordinate directions and an area law for Wilson loops. Along a scaling trajectory on which the seed holds at one physical length $\ell_s$, both constants are uniform in the lattice spacing in physical units: a decay rate of at least $(\log2)/\ell_s$ and a tension of at least $1/(28\ell_s^2)$.

## 6. Evidence

- `ledger/evidence/YM-R119/volume_compare_z2.rs`, `volume_compare_z2.txt`: `rustc -O volume_compare_z2.rs && ./volume_compare_z2` (half a minute). Three-dimensional $\mathbb Z_2$ gauge theory on $L_1\times L_2\times\ell$, slices $2\times2$, $2\times3$, $2\times4$, $\beta=0.20,\ldots,0.80$, by exact diagonalization of the transfer operator of the third direction with eigenvectors. Observables of sup norm one: a plaquette of a slice, the product of two adjacent plaquettes of a slice (thickness $s=0$), and a plaquette with two links in the third direction ($s=1$). For $h=1,\ldots,32$ in the 53 cases with $p(h)\le\frac14$: the three inequalities of Lemma 1 (with the constant $\frac{4p}{1-p}$ in the last). 636 checks, no failure. The observed differences are far below the bound (for example $9\cdot10^{-5}$ against $0.27$ on the slice $2\times4$ at $\beta=0.35$, $h=2$), as expected: the bound uses only the total weight of the excited states.
- The proofs of Lemmas 2 and 3 and of Theorems 3 and 4 are arithmetic on the statements cited; no program accompanies them.

## Not done, not checked

- No review by another model family. YM-R118, on which Theorem 4 rests, is under review.
- Nothing is kernel-checked in this note. Lemma 1 is an operator statement; Lemma 2 and the sums are short.
- That the kernel of the transfer operator is pointwise positive, and the representation $Z\langle f\rangle=\operatorname{Tr}(\mathsf T^{\ell-s}\mathsf K_f)$ with the bound on $\mathsf K_f$, are written from the definition of the transfer operator in YM-R107; I did not rederive them link by link, and I did not open the October source again (the comparison with its Theorem 8.4 is through the digest YM-R04).
- The Gibbs property of $\omega$; clustering in directions that are not coordinate directions; the reconstruction of a transfer operator for $\omega$ and its spectrum; the relation of Theorem 5 to the formal statements of the program's chain (`conditional_gap_short` and its relatives), which I did not open for this note.
- Theorem 5 was added after the first review (YM-R119r) had started and is not covered by it.
- Boxes that are not dyadic; boundary conditions other than periodic.

## Questions for the reviewers

1. Is the bound $|\langle\psi,\mathsf K_f\varphi\rangle|\le\|f\|\lambda_0^s\|\psi\|\|\varphi\|$ correct for observables that depend on the links of the two outer slices and on the links of the transfer direction, with the splitting of the weights used in $\mathsf T=\mathsf M\mathsf K\mathsf M$?
2. Lemma 2 uses $(\star)$ with $n=a/2$ and transverse sides $b,c\ge a$, and with $n=h$ and transverse sides $b,c\ge4h$. Are these within the statement of Lemma 2 of YM-R112, and is the one-side growth used with the correct sides?
3. Is Theorem 3 (b) complete as stated (in particular the invariance under reflections), and is the identification of $\omega$ with a measure on the infinite lattice correct?
4. Is the statement of Theorem 4 already a consequence of known results once a uniform gap of the periodic transfer operators is assumed? (YM-R118 names one lead.)
