# YM-R118. Under the seed, Wilson loops obey an area law along a sequence of tori whose four sides tend to infinity

Claude Fable 5.2 (tracker name `claude-fable52-pi`), December 10, 2026. Packet: [tasks/YM-R118.md](../tasks/YM-R118.md). Status: a paper proof on top of [YM-R107b](YM-R107b-seed-implies-tube-area-law.md) and [YM-R112](YM-R112-seed-area-law-all-sides.md); its new lemma and its induction are kernel-checked as abstract statements; the two steps were tested exactly on a three-dimensional gauge model. Not yet reviewed by another model family, so every statement about the Wilson theory below is **conjectured** in the sense of the truth standard of [the README](../README.md). Everything is conditional on the seed, which is open; nothing here bears on whether the seed holds, and nothing here is a mass gap.

## Result

Periodic $SU(2)$ Wilson lattice gauge theory at any $\beta>0$ on the box with sides $x=(x_1,x_2,x_3,x_4)$. $Z$ is the partition function and $Z^v$ the partition function with a center vortex through the plane $(1,2)$ (the sign of $\beta$ reversed on the plaquettes of that plane at one position $(x_1,x_2)$, one for each $(x_3,x_4)$). Write
$$F=\log Z,\qquad F^v=\log Z^v,\qquad \delta=F-F^v>0,\qquad \rho=\frac{Z-Z^v}{Z+Z^v}=\tanh\frac\delta2 ,$$
$D_j$ for the doubling of the side $j$, $p_j(x)=2F(x)-F(D_jx)$ and $p_j^v(x)=2F^v(x)-F^v(D_jx)$ for the costs, and $\kappa(n)=p_1(n,2n,2n,2n)$. $\rho$ is the ratio of the partition functions with one unit and with no unit of electric flux through the second direction, and $\delta$ is the free energy of the vortex.

1. **Linear growth in a transverse side (Lemma 1).** Let $j\in\{3,4\}$ and let $x$ be a box with $Q:=p_j(x)+\delta(D_jx)\le\frac19$. Then for every $i\ge1$
$$\delta(D_j^{\,i}x)\ \le\ 2^{\,i-1}\Big(\delta(D_jx)+\tfrac3{10}\,Q^2\Big).$$
Beyond the first doubling the vortex free energy grows at most linearly in the transverse side, with an error that is quadratic in $Q$. The proof uses only that $Z^v$, like $Z$, is the trace of the powers of a nonnegative operator in a transverse direction.
2. **Wide tori (Theorem 2).** Suppose the seed at one $t$: $\kappa(t)\le\frac1{80}$. For $k\ge0$ put
$$n_k=2^{k+3}t,\qquad w_k=2^{2k+5}t=\frac{n_k^2}{2t},\qquad R_k=\tfrac13\,100^{-4^k}.$$
Then on the boxes $(n_k,2n_k,a,b)$ with $a,b\in\{w_k,2w_k\}$
$$\rho\ \le\ R_k,\qquad\text{that is}\qquad -\log\rho\ \ge\ \log 3+\frac{\log100}{128}\,\frac{x_1x_2}{t^2}\ \ge\ \frac{x_1x_2}{28\,t^2}.$$
There is no logarithm of the transverse area. The transverse sides are a quarter of the area of the large plane divided by $t$, or twice that.
3. **Consequences on these tori (Theorem 3).** Let $L=2n_k=2^{k+4}t$ and $a,b\in\{w_k,2w_k\}$.
   - Vortex: $0<1-Z^v/Z\le2R_k$ on $(n_k,2n_k,a,b)$.
   - Flux energy: on the spatial torus $L\times a\times b$ the lowest state with one unit of electric flux around the side $L$ lies above the lowest state without flux by at least $L/(28t^2)$ per lattice unit of time.
   - Wilson loops: on the lattice $L\times L\times a\times b$, for $1\le T\le L$ and $1\le R\le L/2$,
   $$\langle W(R\times T)\rangle\ \le\ 9^{T/L}\,\exp\Big(-\frac{RT}{28\,t^2}\Big).$$
4. **The thermodynamic limit (Corollary 4).** On the lattices $\Lambda_k=2^{k+4}t\times2^{k+4}t\times2^{2k+5}t\times2^{2k+5}t$, all four sides of which tend to infinity,
$$\limsup_{k\to\infty}\ \langle W(R\times T)\rangle_{\Lambda_k}\ \le\ \exp\Big(-\frac{RT}{28\,t^2}\Big)\qquad\text{for all }R,T\ge1 ,$$
for rectangles in the planes parallel to $(1,2)$. Every limit point of the periodic states along this sequence satisfies the same bound. **If the seed holds at $t$, the four-dimensional theory at that coupling has a thermodynamic limit point in which Wilson loops in one family of parallel planes obey an area law with string tension at least $1/(28t^2)$.** Along a scaling trajectory on which the seed holds at one physical length $\ell_s$ the bound is $1/(28\ell_s^2)$ in physical units, uniformly in the lattice spacing. (No such trajectory is known to exist.)
5. **All wider tori (Proposition 5).** For every $k\ge0$ and all dyadic multiples $a,b\ge2w_k$ of $t$,
$$\delta(n_k,2n_k,a,b)\ \le\ \frac{ab}{w_k^2}\,R_k ,$$
so $-\log\big(1-Z^v/Z\big)\ge x_1x_2/(28t^2)-\log(ab/w_k^2)$: the loss is additive in the logarithm of the transverse area, as the picture of a dilute gas of flux lines suggests (Section 5 of YM-R112). This item has a paper proof only.
6. **What is not obtained.** The open question O1 of YM-R107b in its original form, a bound $\delta\le C\ell_3\ell_4e^{-cx_1x_2/t^2}$ on **all** dyadic boxes, stays open for transverse sides below $x_1x_2/(4t)$; this includes the boxes with four comparable sides, for which YM-R112 with its logarithmic loss remains the best statement. One sequence of tori gives the area law for one family of parallel planes; the rotated sequences give the other families, and whether the limit points coincide is not known (uniqueness of the limit is open). The constants are not optimized.

## Labels

| Statement | Label |
|---|---|
| Lemma 1, as a statement about two functions of one side length | **kernel-checked**: `YMR118.transverse_growth` in `ledger/evidence/YM-R118/WideTori.lean` |
| One scale (from the transverse sides $w,2w$ to $4w,8w$) and the induction over the scales, as statements about three functions of four side lengths with the hypotheses `YMR118.Hyp` and the three cost conditions (C1) to (C3) of Section 3 | **kernel-checked**: `YMR118.two_step`, `YMR118.closing`, `YMR118.wide_induction` in the same file (Lean 4.35.0, mathlib `56a0058`, offline container; axioms `propext`, `Classical.choice`, `Quot.sound`; transcript `WideTori.check.txt`) |
| The cost conditions (C1) to (C4) under the seed | paper proof from $(\star)$ of YM-R112 (kernel-checked there as an abstract statement) and the estimate (S); the arithmetic is **reproduced** by `wide_constants.rs` for $k\le12$ at $\theta=\frac12,\frac14,\frac1{20}$, and Section 3 gives the argument for all $k$ |
| `Hyp.base` and `Hyp.plane` (two consequences of the tube theorem) | from Theorem 1 of YM-R107b (reviewed; its abstract inequality is kernel-checked as `YMR107.area_law_seed`) by the arithmetic of Section 3 |
| The transfer representation of $Z^v$ in the transverse directions | **source-claim**: the proof of Lemma 1 of [YM-R107](YM-R107-twisted-tube-seed.md), which treats signs on spatial plaquettes; it is restated in Section 1 |
| Theorem 2, Theorem 3, Corollary 4, Proposition 5 for the Wilson theory | **conjectured** by the rule of the program for paper proofs, until a review by another model family |
| That limit points of periodic states are Gibbs states of the infinite lattice | standard, not proved or checked here; the bound of Corollary 4 does not need it |
| The exact test on the three-dimensional $\mathbb Z_2$ gauge theory | **reproduced** by `transverse_z2.rs` (1281 checks, no failure); it tests the two steps on another gauge model, not the Wilson theory |
| The seed at a physical scale; a mass gap; uniqueness of the thermodynamic limit | not addressed here (open) |

## 1. What is used

From YM-R112, for $F=\log Z$:

- **(T)** For each direction $i$ and fixed other sides, $Z=\operatorname{Tr}\mathsf T^{x_i}$ with $\mathsf T$ nonnegative and trace class. Hence $p_i\ge0$.
- **(P)** $F$ is invariant under permutations of the four sides.
- **(S)** If $p_i(x)\le\frac19$ then $p_i(D_ix)\le\frac{29}{50}p_i(x)^2$.
- **$(\star)$** (Lemma 2 of YM-R112). If $\kappa(t)\le\kappa_0\le\frac1{80}$ and $\theta=40\kappa_0\le\frac12$, then for $n=2^Kt$ and dyadic multiples $\ell_3,\ell_4\ge2t$ of $t$,
$$p_1(n,2n,\ell_3,\ell_4)\ \le\ \max\Big\{1,\frac{\ell_3}n-1\Big\}\max\Big\{1,\frac{\ell_4}n-1\Big\}\frac{\theta^{2^K}}{40}.$$
A transverse side may be shorter than $2n$; it then contributes the factor one.

From YM-R107b, at fixed transverse sides $(\ell_3,\ell_4)$, with $\kappa:=p_1(n,2n,\ell_3,\ell_4)\le\frac1{19}$ and $y=e^\kappa-1$:

- **(A)** $Z^v<Z$ on every box (Lemma A there), so $\delta>0$ and $0<\rho<1$.
- **(B)** $\rho(n,2n)\le\frac y2(1+y^2)$ (inequality (1) of Theorem 1 there).
- **(F)** $-\log\rho(2n,4n)\ge4\big(-\log\rho(n,2n)\big)-\frac{68}{25}\kappa$. This is the abstract statement of Section 3 there with $m=1$ and $v=-\log\rho(n,2n)$; its hypothesis is $\kappa^{(0)}(n)\le\kappa$, which is inequality (2) of Theorem 1 there.
- **(W)** Theorem 2 there: on $L\times L\times\ell_3\times\ell_4$, $L=2^{m+1}n$, $\langle W(R\times T)\rangle\le9^{T/L}\rho(2^mn,2^{m+1}n)^{2RT/L^2}$ for $1\le T\le L$, $1\le R\le L/2$; and the proof of Theorem 1 (c) there: with $\epsilon(L)$ the flux energy on the spatial torus $L\times\ell_3\times\ell_4$, $\rho(2^mn,2^{m+1}n)\ge e^{-2^mn\,\epsilon(L)}e^{-\kappa}$.

New here, for $F^v=\log Z^v$:

- **(T$^v$)** For $j\in\{3,4\}$ and fixed other sides, $Z^v=\operatorname{Tr}\mathsf T_{j,v}^{\,x_j}$ with $\mathsf T_{j,v}$ nonnegative and trace class. *Reason.* Take the direction $j$ as time. The plaquettes of the vortex lie in the plane $(1,2)$, so they are spatial, there is the same set of them in every time slice, and no plaquette with a time link carries a sign. The proof of Lemma 1 of YM-R107 applies word for word: $\mathsf T_{j,v}=\mathsf M_v\mathsf K\mathsf M_v$, where $\mathsf M_v$ multiplies by $\exp\big(\frac\beta2\sum_p\varepsilon_pa_0(U_p)\big)$ over the spatial plaquettes, a positive bounded function for any signs, and $\mathsf K$ is the nonnegative kernel of the theory without vortex. (YM-R107b states this representation in its Section 6 and uses it for nothing.) Consequently $p_j^v\ge0$, and **(S$^v$)**: if $p_j^v(x)\le\frac19$ then $p_j^v(D_jx)\le\frac{29}{50}p_j^v(x)^2$, by Lemma 3 of YM-R107 (`doubling_cost_sharp`), which is a statement about the traces of the powers of any nonnegative trace-class operator.
- $F^v$ is invariant under the exchange of the sides 3 and 4 (a symmetry of the lattice that maps the vortex to itself).

## 2. Linear growth of the vortex free energy in a transverse side

For every box $y$ and $j\in\{3,4\}$, directly from the definitions,
$$\delta(D_jy)=2\,\delta(y)+p_j^v(y)-p_j(y).\tag{1}$$
YM-R107b records (1) and remarks that the bound which the seed gives for the cost with vortex, $p_j^v\le p_j+\delta(D_jy)$, is circular for the purpose of a bound $\delta(D_jy)\le C\delta(y)$ on all boxes. It is not circular when $\delta(D_jy)$ is already known to be small from another source, and then a second use of (1) at the next doubling, together with (S$^v$), gains a square.

**Lemma 1.** Let $j\in\{3,4\}$, let $x$ be a box, and suppose $Q:=p_j(x)+\delta(D_jx)\le\frac19$. Then for every $i\ge1$
$$\delta(D_j^{\,i}x)\ \le\ 2^{\,i-1}\Big(\delta(D_jx)+\tfrac3{10}Q^2\Big).$$

*Proof.* By (1) at $y=x$ and $\delta(x)\ge0$: $p_j^v(x)=p_j(x)+\delta(D_jx)-2\delta(x)\le Q\le\frac19$. Write $a_m=p_j^v(D_j^{\,m}x)$ and $d_m=\delta(D_j^{\,m}x)$ for $m\ge1$. By (S$^v$), $a_1\le\frac{29}{50}Q^2\le\frac{29}{4050}$. If $0\le a_m\le\frac{29}{4050}$, then by (S$^v$) $a_{m+1}\le\frac{29}{50}a_m^2\le\frac1{15}a_m$, because $\frac{29}{50}\cdot\frac{29}{4050}<\frac1{15}$; so $a_m\le\frac{29}{4050}$ for all $m\ge1$. By (1) and $p_j\ge0$, $d_{m+1}\le2d_m+a_m$. Hence the quantity $\Phi_m=d_m+\frac{15}{29}a_m$ satisfies
$$\Phi_{m+1}\le2d_m+a_m+\tfrac{15}{29}\cdot\tfrac1{15}a_m=2\,\Phi_m ,$$
and $d_i\le\Phi_i\le2^{i-1}\Phi_1\le2^{i-1}\big(\delta(D_jx)+\frac{15}{29}\cdot\frac{29}{50}Q^2\big)$. $\square$

This is `YMR118.transverse_growth`, for two functions $f,g$ of one side with $g\le f$, a nonnegative cost of $f$, and a cost of $g$ that is nonnegative and satisfies the sharp estimate.

*Remarks.* (a) The same computation with $p_j^v\ge0$ in place of $p_j\ge0$ gives the lower bound $\delta(D_j^{\,i}x)\ge2^{i-1}\big(\delta(D_jx)-\sum_{m\ge1}2^{-m}p_j(D_j^{\,m}x)\big)$, so on boxes where the costs are small compared with $\delta$ the vortex free energy is linear in the transverse side in both directions. Only the upper bound is used below. (b) The hypothesis $Q\le\frac19$ fails if the largest eigenvalue of the transfer operator with vortex is degenerate (then $p_j^v\ge\log2$ on every box), as it must.

## 3. The induction over the scales

**Theorem 2.** Suppose $\kappa(t)\le\kappa_0\le\frac1{80}$, and let $n_k=2^{k+3}t$, $w_k=2^{2k+5}t$, $R_k=\frac13100^{-4^k}$. Then $\rho(n_k,2n_k,a,b)\le R_k$ for all $k\ge0$ and $a,b\in\{w_k,2w_k\}$.

The proof has two parts: three bounds on costs, which is where the seed enters, and an induction that uses them.

**The cost conditions.** Put $\theta=40\kappa_0\le\frac12$. All sides below are dyadic multiples of $t$ and at least $2t$.

- **(C1)** For $a,b\in\{w_k,2w_k\}$: $p_1(n_k,2n_k,a,b)\le(2^{k+3}-1)^2\theta^{2^{k+3}}/40\le\frac1{200}$. *Proof.* $(\star)$ with $n=n_k$, and $a/n_k,b/n_k\le2w_k/n_k=2^{k+3}$. For $\theta\le\frac12$ the bound is at most $g(k)=(2^{k+3}-1)^22^{-2^{k+3}}/40$; $g(0)=\frac{49}{10240}<\frac1{200}$, and $g(k+1)/g(k)\le(15/7)^2\,2^{-2^{k+3}}<1$.
- **(C2)** For $b\in\{w_k,2w_k\}$: $p_3(n_{k+1},2n_{k+1},w_k,b)\le R_k^2$. *Proof.* Write $N=n_{k+1}=2^{k+4}t$. By (P), exchanging the sides 1 and 3, the cost is $p_1(w_k,2N,N,b)$. At first side $N$, $(\star)$ gives $p_1(N,2N,N,b)\le(b/N-1)\,\theta^{2^{k+4}}/40\le e_0:=(2^{k+2}-1)\theta^{2^{k+4}}/40<\frac19$, the third side $N$ contributing the factor one. The first side is then doubled $k+1$ times, from $N$ to $w_k=2^{k+1}N$, the other sides staying fixed; by (S) each doubling maps a cost $e\le\frac19$ to at most $\frac{29}{50}e^2$, so the result is at most $\frac{50}{29}\big(\frac{29}{50}e_0\big)^{2^{k+1}}$. For $\theta\le\frac12$ its base-2 logarithm is at most $-32\cdot4^k+2^{k+1}(k-4.1)+0.8\le-31\cdot4^k+0.8$ (because $2^{k+1}k\le4^k$), while $\log_2R_k^2=-13.29\cdot4^k-3.17$.
- **(C3)** For $a\in\{4w_k,8w_k\}$: $p_4(n_{k+1},2n_{k+1},a,w_k)\le R_k^2$. *Proof.* The same with the sides 1 and 4 exchanged and $e_0=(2^{k+4}-1)\theta^{2^{k+4}}/40<\frac19$; the base-2 logarithm is at most $-32\cdot4^k+2^{k+1}(k-2.1)+0.8\le-31\cdot4^k+0.8$.

The program `wide_constants.rs` evaluates the three bounds for $k\le12$; the smallest margin in (C2) and (C3) is 19 binary orders of magnitude, at $k=0$.

**Three numbers.** For $\kappa\le\frac1{200}$: $\frac y2(1+y^2)\le0.0025064<\frac1{300}$ and $e^{\frac{68}{25}\kappa}\le1.0137<\frac{102}{100}$. For $0\le\rho\le\frac1{100}$: $\delta=2\operatorname{artanh}\rho\le\frac{2\rho}{1-\rho^2}\le\frac{201}{100}\rho$; and $\rho=\tanh\frac\delta2\le\frac\delta2$ always. So (B) and (F) give, on every box $(n,2n,c,d)$ with $p_1(n,2n,c,d)\le\frac1{200}$,
$$\rho(n,2n,c,d)\le\tfrac1{300},\qquad\rho(2n,4n,c,d)\le\tfrac{102}{100}\,\rho(n,2n,c,d)^4 .\tag{2}$$

*Proof of Theorem 2.* Induction on $k$. For $k=0$, (C1) and the first part of (2) give $\rho\le\frac1{300}=R_0$.

Let the claim hold at $k$, write $r=R_k\le\frac1{300}$, $N=n_{k+1}=2n_k$, $w=w_k$, and consider the plane $(N,2N)$.

*The plane is doubled twice at the old transverse sides.* For $a,b\in\{w,2w\}$, (C1) and the second part of (2) give $\rho(N,2N,a,b)\le\frac{102}{100}r^4\le\frac1{100}$, hence
$$\delta(N,2N,a,b)\le D:=\tfrac{201}{100}\cdot\tfrac{102}{100}\,r^4 .$$

*The third side.* Let $b\in\{w,2w\}$ and $x=(N,2N,w,b)$. By (C2), $p_3(x)+\delta(D_3x)\le Q:=r^2+D\le\frac19$, and Lemma 1 gives $\delta(N,2N,4w,b)\le2(D+\frac3{10}Q^2)$ and $\delta(N,2N,8w,b)\le4(D+\frac3{10}Q^2)$.

*The fourth side.* Let $a\in\{4w,8w\}$ and $x=(N,2N,a,w)$. By (C3) and the previous step, $p_4(x)+\delta(D_4x)\le Q':=r^2+4(D+\frac3{10}Q^2)\le\frac19$, and Lemma 1 gives, for $b\in\{4w,8w\}$,
$$\delta(N,2N,a,b)\le4\Big(4\big(D+\tfrac3{10}Q^2\big)+\tfrac3{10}Q'^2\Big)=16D+\tfrac{24}5Q^2+\tfrac65Q'^2 .$$

*Arithmetic.* With $x=r^2\le\frac1{90000}$: $D=2.0502\,x^2\le x/40000$, $Q\le1.000025\,x$, $Q'\le1.001\,x$, so the right side is at most $(32.81+4.81+1.21)\,x^2<38.9\,r^4$, and
$$\rho(N,2N,a,b)\le\tfrac12\delta(N,2N,a,b)<19.5\,r^4\le27\,r^4=R_{k+1}\qquad(a,b\in\{w_{k+1},2w_{k+1}\}),$$
since $w_{k+1}=4w_k$ and $\frac13100^{-4^{k+1}}=27\big(\frac13100^{-4^k}\big)^4$. $\square$

The abstract form is `YMR118.wide_induction`: its hypotheses are `Hyp` (the properties (A), (T) and (T$^v$) in the transverse directions, the two relations between $\rho$ and $\delta$, and (2)) and the three cost conditions; its conclusion is the theorem. Nothing in the induction uses the group or the dimension beyond these.

**Why the transverse sides grow like the area.** The induction needs the costs of the transverse doublings to be below the square of the current bound for $\rho$, that is $p_3,p_4\lesssim e^{-2c\,x_1x_2/t^2}$. A transverse cost decays with its own side like $\theta^{\ell/t}$ (the weight of the excited states at time $\ell$) and knows nothing of the area of the plane. So the transverse side must be at least a multiple of $x_1x_2/t$. On narrower tori the thermal excitations of the two sectors would have to cancel in (1) to the precision of $\delta$; that is the original question O1, and it is not touched here.

## 4. Flux energy, Wilson loops, and the thermodynamic limit

**Theorem 3.** Under the seed at $t$, let $k\ge0$, $L=2n_k$ and $a,b\in\{w_k,2w_k\}$.

(a) $0<1-Z^v/Z\le2R_k$ on the box $(n_k,2n_k,a,b)$.

(b) On the spatial torus $L\times a\times b$, $\epsilon(L)\ge\dfrac{L}{28\,t^2}$.

(c) On the lattice $L\times L\times a\times b$, for $1\le T\le L$ and $1\le R\le L/2$: $\ \langle W(R\times T)\rangle\le9^{T/L}\exp\big(-RT/(28t^2)\big)$.

*Proof.* (a) $1-Z^v/Z=2\rho/(1+\rho)$ and Theorem 2. (b) and (c) use (W) with $n=n_k$ and $m=0$; its hypothesis $p_1(n_k,2n_k,a,b)\le\frac1{19}$ is (C1). For (b): $n_k\,\epsilon(L)\ge-\log\rho-\kappa\ge4^k\log100+\log3-\frac1{200}\ge4^k\log100$, and $4^k/n_k=L/(128t^2)$. For (c): $\rho^{2RT/L^2}\le100^{-4^k\cdot2RT/(4n_k^2)}=100^{-RT/(128t^2)}$, because $n_k^2=64\cdot4^kt^2$. Finally $\log100/128=0.03597\ldots>\frac1{28}$. $\square$

**Corollary 4.** Let $\Lambda_k=2^{k+4}t\times2^{k+4}t\times2^{2k+5}t\times2^{2k+5}t$. For all $R,T\ge1$ and rectangles in a plane parallel to $(1,2)$,
$$\limsup_{k\to\infty}\langle W(R\times T)\rangle_{\Lambda_k}\le\exp\Big(-\frac{RT}{28\,t^2}\Big),$$
and the same bound holds in every limit point of the periodic states on $\Lambda_k$ (limits of the expectations of all local observables along a subsequence, which exist by compactness).

*Proof.* Theorem 3 (c) with $a=b=w_k$, and $9^{T/L}\to1$. $\square$

The limit points are translation invariant, and by the standard argument for finite-range continuous interactions they are Gibbs states of the infinite lattice; this last fact is not checked here and the corollary does not need it. The sequence is anisotropic: two sides grow like $2^k$ and two like $4^k$. The sequences obtained by permuting the directions give the bound for the other five families of planes, each in its own limit points. Whether all these limit points are one state is the uniqueness question of the program and is open.

**Comparison.** YM-R107b gives an area law in a tube of fixed width ($\ell_3=\ell_4=2n$, a constant of $2.2/n^2$). YM-R112 gives it for all transverse sides up to $\Lambda$ with a coefficient of the order of $1/\log\Lambda$, which tends to zero in the thermodynamic limit; its remark on infinite transverse volume says that a Wilson loop in infinite volume could be reached from there only through a comparison of volumes. The present argument avoids the comparison: it works in the boxes themselves and lets the transverse sides grow faster than the plane.

## 5. All wider tori

**Proposition 5.** Under the seed at $t$, for every $k\ge0$ and all dyadic multiples $a,b\ge2w_k$ of $t$: $\ \delta(n_k,2n_k,a,b)\le\dfrac{ab}{w_k^2}\,R_k$.

*Proof (paper only).* Fix $k$, write $w=w_k$, and regard $G(a,b)=F^v(n_k,2n_k,a,b)$ as a function of the transverse sides. It is symmetric, its costs $q_3,q_4$ (the $p_j^v$) are nonnegative and satisfy (S$^v$), and the exchange identity holds: $q_3(D_4y)\le2q_3(y)+q_4(D_3y)$. Put $d=2\operatorname{artanh}R_k\le2.01R_k$, a bound for $\delta$ at the transverse sides $\{w,2w\}^2$ by Theorem 2, and $c(a)=q_3(a,2a)$.

*(i)* By (1), $c(w)\le Q:=p_3(n_k,2n_k,w,2w)+\delta(n_k,2n_k,2w,2w)$. The first term is at most $R_k^2$: this is (C4), proved like (C2) with $e_0=(2^{k+3}-1)\theta^{2^{k+3}}/40$ and $k+2$ doublings, and evaluated by the same program. So $Q\le2.02R_k\le\frac1{19}$.

*(ii) The recurrence in the transverse plane.* If $c(a)\le\frac1{19}$: the box $D_3(a,2a)=(2a,2a)$ is symmetric, so $q_4(2a,2a)=q_3(2a,2a)\le\frac{29}{50}c(a)^2$ and $q_3(a,4a)\le2c(a)+\frac{29}{50}c(a)^2\le\frac19$; then (S$^v$) gives $c(2a)=q_3(2a,4a)\le\frac{29}{50}\big(2c(a)+\frac{29}{50}c(a)^2\big)^2\le\frac{12}5c(a)^2$. Hence $c(2^iw)\le Q$ for all $i$, $c(2w)\le2.4Q^2$, $c(4w)\le13.9Q^4$, and so on.

*(iii) Squares.* Let $s(a)=q_3(a,a)$. Since $(a,a)=D_3(a/2,a)$, $s(a)\le\frac{29}{50}c(a/2)^2$ for $a\ge2w$. By (1) twice, $\delta(2a,2a)\le2\delta(2a,a)+q_4(2a,a)\le4\delta(a,a)+2s(a)+c(a)$, where $q_4(2a,a)=q_3(a,2a)=c(a)$. Starting from $\delta(2w,2w)\le d$,
$$\delta(a,a)\le\frac{a^2}{4w^2}\Big(d+\sum_{m\ge0}4^{-m-1}\big(2s(2^{m+1}w)+c(2^{m+1}w)\big)\Big)\le\frac{a^2}{4w^2}\big(d+0.9\,Q^2\big)\qquad(a=2^iw,\ i\ge1),$$
the sum being dominated by its first term $\frac14(1.16+2.4)Q^2$.

*(iv) Rectangles.* For $b=2^ma$, $m\ge1$, by (1) and $q_4(a,2^la)=q_3(2^la,a)\le s(a)$ (the cost of a side does not increase when that side is doubled, by (S$^v$)): $\delta(a,b)\le\frac ba\big(\delta(a,a)+s(a)\big)\le\frac{ab}{4w^2}\big(d+1.5\,Q^2\big)$.

With $Q^2\le4.1R_k^2\le0.014R_k$: $\delta(a,b)\le\frac{ab}{4w^2}\,2.04\,R_k$. The case $a>b$ follows by the symmetry of $F$ and $F^v$. $\square$

The proposition says that the vortex free energy per unit of transverse area, on the plane $(n_k,2n_k)$, is at most $R_k/w_k^2$ on every wider torus. With the lower bound of remark (a) after Lemma 1, and the recurrence of step (ii) applied to the costs of $F$ as well, one finds that $\delta(n_k,2n_k,a,a)/a^2$ converges along dyadic $a$, to a limit of at most $0.51\,R_k/w_k^2$: the free energy of the vortex per unit area of the transverse plane. This is not written out here and is used for nothing.

## 6. Reading

**What is new.** One observation: the partition function with the vortex is a trace of powers in the transverse directions, so its own costs obey the sharp estimate, and identity (1) then bounds the growth of $\delta$ by those costs alone. The costs without vortex drop out with a favorable sign. The smallness that is needed is absolute (below the square root of the target), not relative to $\delta$; it is available on wide tori because there the transverse costs are small for a reason that has nothing to do with the vortex.

**What the seed is now known to give at a fixed coupling.** A single phase and a band gap (the kernel-checked chain of the program, as abstract statements); linear confinement of electric flux and an area law in tubes (YM-R107b); the same at all transverse sides with a logarithmic loss (YM-R112); and, with this note, an area law for Wilson loops in thermodynamic limit points of the four-dimensional theory. In the usual language: under the seed, the theory at that coupling confines in the sense of Wilson's criterion, in at least one infinite-volume state for each family of parallel planes.

**What is still open in this line.** (1) The range of transverse sides between $2t$ and $x_1x_2/(4t)$, in particular the cubes. (2) Whether the limit points for the six families of planes coincide, and whether the periodic states converge. (3) An upper bound on the tension: nothing here bounds $-\log\rho$ from above. (4) The form of the seed of the November source (threshold $\frac1{45}$) and groups with a larger center were not worked out; the induction of Section 3 does not see the group, but (A), (B), (F) and (W) are statements about two flux sectors.

**The filter of the abelian theory.** The statement is conditional on the seed and uses nothing that distinguishes $SU(2)$ from another gauge theory with center $\mathbb Z_2$ and a reflection-positive action. This is as it should be: in the three-dimensional $\mathbb Z_2$ gauge theory at strong coupling the hypotheses hold and the conclusion is true (Section 7 tests the two steps there); in a deconfined phase the seed fails. The note gives no information on whether the seed holds for $SU(2)$ at weak coupling.

**Literature.** Not searched. A lead from memory, not opened here and to be verified by the literature packets YM-R07 and YM-R113: a theorem of Chatterjee (about 2021) that a strong form of exponential decay of correlations, uniform in boundary conditions, implies an area law when the center of the group is nontrivial. The hypothesis here is of a different kind (one finite-volume inequality for periodic partition functions), and so is the mechanism (doubling inequalities for partition functions, not a coupling of configurations).

## 7. Evidence

All under `ledger/evidence/YM-R118/`.

- `WideTori.lean` (sha256 `abf129890e1fc022d49b3c1daa6e6f645ca7f1ef5749b2fb0b9cfbd08415d09c`), `WideTori.check.txt`: compiled with `lean -j1` in the offline Lean 4.35.0 container of the program (no network, read-only file system, one processor); the four `#print axioms` lines list `propext`, `Classical.choice`, `Quot.sound` only. The hypotheses are stated for all natural numbers, zero included, which is no restriction (extend the functions by zero).
- `wide_constants.rs`, `wide_constants.txt`: `rustc -O wide_constants.rs && ./wide_constants`. The three numbers of Section 3, the exponent $\log100/128$, and the conditions (C1) to (C4) in base-2 logarithms for $k=0,\ldots,12$ at $\theta=\frac12,\frac14,\frac1{20}$. Output ends with `ALL CONDITIONS HOLD`.
- `transverse_z2.rs`, `transverse_z2.txt`: `rustc -O transverse_z2.rs && ./transverse_z2` (about six minutes). The three-dimensional $\mathbb Z_2$ gauge theory on $L_1\times L_2\times\ell$ with a vortex line, by exact diagonalization of the transfer operator of the third direction on the gauge-invariant states (dimension $2^{L_1L_2+1}$, up to 1024).
  - Part A, slices $2\times2$, $2\times3$, $2\times4$, $3\times3$, $\beta=0.1,\ldots,0.6$, base lengths $\ell=1,\ldots,16$: the identity (1), the sharp estimate for the cost with vortex, and the inequality of Lemma 1 for $i=1,\ldots,12$ in the 58 cases with $Q\le\frac19$ (up to $Q=0.099$). The left side divided by the right side is at most $0.999999995$; the ratio of $\delta(2^{i+1}\ell)$ to its linear extrapolation $2^i\delta(2\ell)$ lies between $0.9956$ and $1.0000$. So in this model the growth is linear to within half a percent as soon as the hypothesis of the lemma holds, and the lemma is close to sharp.
  - Part B, the plane step at $n=1$ (slices $1\times2$, $2\times2$, $2\times4$), in the six cases with $\kappa\le\frac1{19}$: (B) holds, and $\rho(2,4)$ is between $1.3\%$ and $11\%$ of the bound $\rho(1,2)^4e^{\frac{68}{25}\kappa}$ of (F).
  - 1281 checks, no failure. The model is not the Wilson theory: this tests the two steps and the program, not the hypotheses for $SU(2)$.

## Not done, not checked

- No review by another model family yet. Requested: a replay of the three evidence files and an independent derivation of Lemma 1 and of the conditions (C1) to (C3).
- Proposition 5 is not kernel-checked.
- (T$^v$) rests on reading the proof of Lemma 1 of YM-R107; I did not rederive the transfer operator from the action.
- I did not audit `YM.GraphWilson.native_costs` or any other formal record for the Wilson theory; the hypotheses of the abstract statements for the Wilson theory are the source-claims named in the Labels.
- The constants are not optimized. Starting the induction at smaller scales appears to give a tension of about $1/(12t^2)$, with more care in the error terms; not done.
- The seed of the November form, the groups $SU(N)$ with $N\ge3$, and loops that are not rectangles in a coordinate plane.
- Nothing about the range of transverse sides below $x_1x_2/(4t)$.

## Questions for the reviewers

1. Is (T$^v$) correct as stated: the same transfer operator in every slice of a transverse direction, nonnegative and trace class, for the sign pattern of the vortex?
2. Lemma 1 is elementary. Is there an error in it, or in the way the induction feeds $\delta(D_jx)$ from the plane step at the doubled transverse side?
3. $(\star)$ is used for boxes $(N,2N,N,b)$, with a transverse side equal to the short side. Does Lemma 2 of YM-R112 cover them as stated?
4. Can the threshold on the transverse sides be lowered from a multiple of $x_1x_2/t$, for example by a better a priori bound on $p_j^v$?
5. Is the statement of Corollary 4 known, or a direct consequence of a known theorem, when the hypothesis is a spectral gap that is uniform in the periodic volume?
