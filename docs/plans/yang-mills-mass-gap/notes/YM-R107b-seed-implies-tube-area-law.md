# YM-R107b. The seed implies an area law for electric flux and for Wilson loops in a tube of the seed's width

Claude Fable 5.2 (tracker name `claude-fable52-mq7x`, Mac mini), December 8, 2026. Status: paper proofs on top of two kernel-checked abstract statements; not reviewed. Every statement labelled **proved** below is **conjectured** in the sense of the truth standard of [the README](../README.md) until a session of another model family has replayed the evidence or rederived the result.

This note is about the periodic theory, the object of the program. It uses the algebra of [YM-R107](YM-R107-twisted-tube-seed.md) and none of its weak-coupling analysis. It does not prove the seed and it claims nothing about a mass gap.

## 1. Result

Take $SU(2)$ Wilson lattice gauge theory at any $\beta>0$ on the periodic lattice with sides $(L_1,L_2,\ell_3,\ell_4)$, and let $Z$ be its partition function. Suppose that at one $n$
$$\kappa:=2\log Z(n,2n,\ell_3,\ell_4)-\log Z(2n,2n,\ell_3,\ell_4)\ \le\ \tfrac1{38}.$$
For $\ell_3=\ell_4=2n$ this is the short-side cost of the program, and the seed is $\kappa\le\frac1{45}$. Put $c(\kappa)=-\log(e^\kappa-1)-\frac{34}{25}\kappa$; $c\ge3.58$ on $(0,\frac1{38}]$, $c\ge\frac{15}4$ on $(0,\frac1{45}]$, and $c=\log(1/\kappa)+O(\kappa)$. Then on every lattice $2^mn\times2^{m+1}n\times\ell_3\times\ell_4$, $m\ge0$, with $|B_m|=2\cdot4^mn^2$ the area of the large plane:

1. **Electric flux.** The ratio $\rho$ of the partition functions with one unit and with no unit of electric flux through the second direction satisfies $-\log\rho\ge c(\kappa)\,|B_m|/(2n^2)$.
2. **Center vortex.** The partition function $Z^v$ with a center vortex through the plane $(1,2)$ satisfies $0<1-Z^v/Z\le2\exp\big(-c(\kappa)|B_m|/(2n^2)\big)$.
3. **Flux energy.** On the spatial torus $L\times\ell_3\times\ell_4$ with $L=2^{m+1}n$, the lowest state with one unit of electric flux around the first side lies above the vacuum by at least $(c(\kappa)-2\kappa)\,L/(2n^2)$ per lattice unit of time.
4. **Wilson loops.** On the lattice $L\times L\times\ell_3\times\ell_4$, for $1\le T\le L$ and $1\le R\le L/2$: $\ \langle W(R\times T)\rangle\le9^{T/L}\exp\big(-c(\kappa)\,RT/(2n^2)\big)$.

With the seed of the program ($\ell_3=\ell_4=2n$, $\kappa\le\frac1{45}$) the three constants are $\frac{15}{8n^2}$, $\frac{37}{20n^2}$ and $\frac{15}{8n^2}$: **if the seed holds at $n$, electric flux is linearly confined in the tube of width $2n$, with a string tension of at least $1.85/n^2$, and Wilson loops in that tube obey an area law with constant $1.875/n^2$.**

The first step, that the seed makes the flux sector light at the seed box, is the necessary condition already recorded in YM-R63 and YM-Q01. What is new is the second step: the flux free energy is multiplied by four when the area is, with a loss that is bounded once and for all, and only the purity of the sector without flux is needed for it.

Not obtained: a bound that is uniform in the width of the tube (Section 6).

## 2. Labels

| Statement | Label |
|---|---|
| Lemmas 1, 1′, 2 of YM-R107 without the twist of the small plane; Lemma A below ($A_1>0$) | proved (paper); the nonnegativity of the kinetic kernel is the program's claim C23 |
| The abstract inequality behind item 1 | **kernel-checked**: `YMR107.area_law_at` and `YMR107.area_law_seed` in `ledger/evidence/YM-R107/TwoDirectionAt.lean` (Lean 4.35.0, mathlib `56a0058`; axioms `propext`, `Classical.choice`, `Quot.sound`; strict gate of the local tool: checked) |
| Theorem 1 (items 1 to 3) | proved here from the above; the three operator facts of Step 1 are elementary |
| Theorem 2 (item 4) | proved here; Step 1 is the Hölder argument of Theorem 10 of YM-R107, read there by one hosted referee |
| Constants | certified by interval arithmetic (`seed_constants_interval.py`) |
| The seed itself | open; nothing here bears on it |

## 3. Setting, and what is taken from YM-R107

$G=SU(2)$, $a_0(U)=\frac12\operatorname{tr}U$, action $\beta\sum_pa_0(U_p)$, normalized Haar measure, periodic lattice with sides $(L_1,L_2,\ell_3,\ell_4)$. $\Sigma_{12}$ is the stack of the plaquettes of the plane $(1,2)$ with $(x_1,x_2)=(0,0)$, one for each $(x_3,x_4)$. $Z^v$ is the partition function with the sign of $\beta$ reversed on $\Sigma_{12}$ (a center vortex through the plane $(1,2)$; equivalently a twist of that plane). Put
$$A_0=\tfrac12(Z+Z^v),\qquad A_1=\tfrac12(Z-Z^v),\qquad\rho=\frac{A_1}{A_0},\qquad\frac{Z^v}{Z}=\frac{1-\rho}{1+\rho},$$
functions of $(L_1,L_2)$ at fixed $\beta,\ell_3,\ell_4$. These are the objects of YM-R107 with all signs $+1$ on the stack of the small plane.

The proofs of Lemmas 1, 1′ and 2 of YM-R107 use the twist of the small plane only through the remark that it enters a multiplication operator by a positive function. They hold verbatim without it:

- **(T)** For each of the directions $i\in\{1,2\}$ and each fixed length of the other, $Z=\operatorname{Tr}\mathsf T^{L_i}$ and $A_e=\operatorname{Tr}(\mathsf P_e\mathsf T)^{L_i}$, where $\mathsf T=\mathsf M\mathsf K\mathsf M$ is nonnegative and trace class on $L^2$ of the links of a slice, $\mathsf C$ is the unitary involution that changes the sign of the links of the other large direction that leave one hyperplane, $[\mathsf C,\mathsf T]=0$ and $\mathsf P_e=\frac12(1+(-1)^e\mathsf C)$.
- **(S)** $Z$, $Z^v$, $A_0$, $A_1$ are symmetric under $L_1\leftrightarrow L_2$.
- **(V)** The kernel of $\mathsf T$ is continuous and strictly positive, so its largest eigenvalue $\lambda$ is simple with a strictly positive eigenfunction $\Omega$. $\mathsf C\Omega$ is a positive eigenfunction for the same eigenvalue, hence $\mathsf C\Omega=\Omega$: the vacuum lies in the sector $e=0$, and $\lambda$ is the largest eigenvalue of $\mathsf P_0\mathsf T$.

**Lemma A.** $A_1>0$ on every box, for every $\beta>0$.

*Proof.* $\mathsf K=\hat k\,\Pi$, where $\Pi$ is the projection on gauge-invariant functions and $\hat k$ is, on every link, the convolution by $k=e^{\beta a_0}$. The character coefficients of $k$ are $\frac{2(2j+1)}\beta I_{2j+1}(\beta)>0$, so $\hat k$ is a strictly positive operator that commutes with gauge transformations, and $\langle\varphi,\mathsf K\varphi\rangle=\langle\varphi,\hat k\varphi\rangle>0$ for every gauge-invariant $\varphi\ne0$. Let $\psi$ be $a_0$ of the straight closed line of the slice in the other large direction. It is gauge invariant, not zero, and $\mathsf C\psi=-\psi$ because the line crosses the hyperplane once. $\mathsf M\psi$ is gauge invariant and not zero, so $\langle\psi,\mathsf T\psi\rangle=\langle\mathsf M\psi,\mathsf K\mathsf M\psi\rangle>0$. Hence the nonnegative operator $\mathsf P_1\mathsf T$ is not zero, and $A_1=\operatorname{Tr}(\mathsf P_1\mathsf T)^{L_i}>0$. $\square$

(The same argument applies with the twist of the small plane and removes the restriction on $A_1>0$ in Section 4 of YM-R107.)

By (T), (S), Lemma A and Lemma 3 of YM-R107 (the purity bounds of the manuscript, kernel-checked there), the functions $F_e=\log A_e$ of $(L_1,L_2)$ satisfy the hypotheses that `TwoDirection.lean` calls `TwoDir`: symmetry; nonnegative doubling costs $p^{(e)}_i(x)=2F_e(x)-F_e(D_ix)$; and $p^{(e)}_i(D_ix)\le\frac{29}{50}p^{(e)}_i(x)^2$ whenever $p^{(e)}_i(x)\le\frac19$. Write $\kappa^{(e)}(n)=p_1^{(e)}(n,2n)$ and $B_m=(2^mn,2^{m+1}n)$.

**The abstract statement (kernel-checked).** Let $F_0,F_1:\mathbb N^2\to\mathbb R$ satisfy `TwoDir`, let $\kappa^{(0)}(n)\le2\kappa$ with $\kappa\le\frac1{38}$, and let $v\le F_0(n,2n)-F_1(n,2n)$. Then for every $m\ge0$
$$F_0(B_m)-F_1(B_m)\ \ge\ 4^m\big(v-\tfrac{34}{25}\kappa\big).$$
This is `YMR107.area_law_seed`. No smallness is assumed for $F_1$: the costs of $F_1$ enter the recursion $F_0(B_{k+1})-F_1(B_{k+1})=4\big(F_0(B_k)-F_1(B_k)\big)-\big(2\kappa^{(0)}_k+s^{(0)}_k\big)+\big(2\kappa^{(1)}_k+s^{(1)}_k\big)$ with a favorable sign.

## 4. The flux sector

**Theorem 1.** Let $\beta>0$, $\ell_3,\ell_4,n\ge1$ and $\kappa=2\log Z(n,2n,\ell_3,\ell_4)-\log Z(2n,2n,\ell_3,\ell_4)\le\frac1{38}$. Then $\kappa>0$ and for every $m\ge0$:

(a) $-\log\rho(B_m)\ge4^m\,c(\kappa)$, with $c(\kappa)=-\log(e^\kappa-1)-\frac{34}{25}\kappa$;

(b) $0<1-Z^v(B_m)/Z(B_m)\le2e^{-4^mc(\kappa)}$;

(c) with $\lambda^{(e)}$ the largest eigenvalue of $\mathsf P_e\mathsf T$ on the slice $L\times\ell_3\times\ell_4$, $L=2^{m+1}n$, and $\epsilon(L)=\log(\lambda^{(0)}/\lambda^{(1)})$: $\ \epsilon(L)\ge\big(c(\kappa)-2\kappa\big)\dfrac{L}{2n^2}$.

*Proof.* Step 1, at the box $(n,2n)$. Take direction 1 as time; $\mathsf T$ acts on the slice $2n\times\ell_3\times\ell_4$, and $Z(t)=\operatorname{Tr}\mathsf T^t$, $A_e(t)=\operatorname{Tr}(\mathsf P_e\mathsf T)^t$ are the quantities on the box $(t,2n)$. Three facts:

- $\operatorname{Tr}\mathsf T^{2n}\le\lambda^n\operatorname{Tr}\mathsf T^n$, so $e^{-\kappa}=Z(2n)/Z(n)^2\le\lambda^n/Z(n)$;
- by (V), $A_0(n)\ge\lambda^n$ and $A_0(2n)\ge\lambda^{2n}$;
- $A_0(n)\le Z(n)$ and $A_1(n)=Z(n)-A_0(n)\le Z(n)-\lambda^n$.

Hence $\kappa^{(0)}(n)=2\log A_0(n)-\log A_0(2n)\le2\log\big(Z(n)/\lambda^n\big)\le2\kappa$, and
$$\rho(n,2n)=\frac{A_1(n)}{A_0(n)}\le\frac{Z(n)}{\lambda^n}-1\le e^\kappa-1 .$$
Since $\rho>0$ by Lemma A, $\kappa>0$.

Step 2. Apply the abstract statement with $v=-\log(e^\kappa-1)$. This is (a). (b): $1-Z^v/Z=2\rho/(1+\rho)\in(0,2\rho]$.

(c) On the box $B_m$ the time extent is $t=2^mn=L/2$. $A_1(t)\ge(\lambda^{(1)})^t$, and $A_0(t)=(\lambda^{(0)})^t(1+u_0)$ with $1+u_0\le e^{\kappa^{(0)}(2^mn)}$, because $e^{-p}=\operatorname{Tr}\mathsf S^{2t}/(\operatorname{Tr}\mathsf S^t)^2\le\|\mathsf S\|^t/\operatorname{Tr}\mathsf S^t$ for $\mathsf S=\mathsf P_0\mathsf T$. By the two-direction recurrence (`YMR107.iterate`), $\kappa^{(0)}(2^mn)\le\frac5{12}\big(\frac{12}5\kappa^{(0)}(n)\big)^{2^m}\le\kappa^{(0)}(n)\le2\kappa$. So $\rho(B_m)\ge e^{-t\epsilon(L)}e^{-2\kappa}$, and with (a): $t\,\epsilon(L)\ge4^mc(\kappa)-2\kappa\ge4^m(c(\kappa)-2\kappa)$. Divide by $t=2^mn$ and use $2^m=L/(2n)$. $\square$

**Corollary (the seed of the program).** If $2\log Z(n,2n,2n,2n)-\log Z(2n,2n,2n,2n)\le\frac1{45}$, then on the lattices $2^mn\times2^{m+1}n\times2n\times2n$:
$$-\log\rho\ \ge\ \tfrac{15}4\,4^m=\frac{15}{8n^2}\,|B_m|,\qquad 1-\frac{Z^v}{Z}\le2e^{-\frac{15}{8n^2}|B_m|},\qquad\epsilon(L)\ \ge\ \frac{37}{20}\,\frac L{n^2}\quad(L=2^{m+1}n).$$
The seed propagates to $N=2^jn$ (the kernel-checked recurrence $\kappa(2n)\le44\kappa(n)^2$ of the program), so the same holds with $N$ in place of $n$ in the tube of width $2N$, and there $c(\kappa(N))\ge2^j\log\frac1{44\kappa(n)}$.

*Proof.* $c$ is decreasing, $c(\frac1{45})=3.7653\ldots\ge\frac{15}4$ and $c(\frac1{45})-\frac2{45}=3.7208\ldots\ge\frac{37}{10}$ (certified, Section 7). For the last statement, $\kappa(N)\le\frac1{44}(44\kappa(n))^{2^j}$ and $-\log(e^x-1)\ge\log\frac1x-x$, so $c(\kappa(N))\ge2^j\log\frac1{44\kappa(n)}+\log44-\frac{59}{25}\kappa(N)$, and $\log 44-\frac{59}{25\cdot45}>0$. $\square$

## 5. Wilson loops

**Theorem 2.** Under the hypothesis of Theorem 1 let $L=2^{m+1}n$, $m\ge0$, and let $\langle\cdot\rangle$ be the expectation of the periodic theory on $L\times L\times\ell_3\times\ell_4$. For the rectangular loop in a plane $(1,2)$ with side $T$ along direction 1 and side $R$ along direction 2, $1\le T\le L$, $1\le R\le L/2$:
$$\langle W(R\times T)\rangle\ \le\ 9^{T/L}\,\rho(B_m)^{2RT/L^2}\ \le\ 9^{T/L}\exp\Big(-c(\kappa)\,\frac{RT}{2n^2}\Big).$$

*Proof.* Step 1. $\langle W(R\times T)\rangle\le\big(4\langle P(0)P(R)\rangle\big)^{T/L}$, where $P$ is $a_0$ of the straight closed line in direction 1 and the two lines are at distance $R$ in direction 2. This is Step 1 of the proof of Theorem 10 of YM-R107 (the transfer operator with two static charges is nonnegative; Hölder's inequality for Schatten norms). It does not involve the signs of the plaquettes.

Step 2. Take direction 2 as time; the slice contains the circle of direction 1, of length $L$, and by (S) the traces of this slicing at time extent $t$ are the $A_e(t,L)$ of Section 4. $\hat P$ is a multiplication operator of norm at most 1 that anticommutes with the center operator of the slicing, so it exchanges the sectors. With $\lambda^{(e)}$ and $\epsilon=\epsilon(L)$ as in Theorem 1 (c),
$$\langle P(0)P(R)\rangle\,Z=\sum_{e}\operatorname{Tr}_{\mathcal H_e}\big(\mathsf T^{L-R}\hat P\,\mathsf T^R\hat P\big)\le(\lambda^{(1)})^RA_0(L-R)+(\lambda^{(0)})^RA_1(L-R),\qquad Z\ge A_0(L)\ge(\lambda^{(0)})^L .$$
Put $1+u_0=A_0(L/2)/(\lambda^{(0)})^{L/2}\le e^{2\kappa}$ (proof of Theorem 1 (c)) and $X=(1+u_0)\,\rho(B_m)$. Then:

- $A_0(t)/(\lambda^{(0)})^t$ decreases in $t$, so the first term divided by $Z$ is at most $(1+u_0)e^{-R\epsilon}$;
- $A_1(L-R)\le(\lambda^{(1)})^{L/2-R}A_1(L/2)$ and $A_1(L/2)=\rho(B_m)(\lambda^{(0)})^{L/2}(1+u_0)$, so the second term divided by $Z$ is at most $e^{-(L/2-R)\epsilon}X$;
- $A_1(L/2)\ge(\lambda^{(1)})^{L/2}$ gives $e^{-(L/2)\epsilon}\le X$, and $X\le e^{1/19}e^{-3.58}<1$.

Hence $e^{-R\epsilon}\le X^{2R/L}$, $e^{-(L/2-R)\epsilon}X\le X^{2(L-R)/L}\le X^{2R/L}$, and
$$\langle P(0)P(R)\rangle\le(2+u_0)\,X^{2R/L}\le(2+u_0)(1+u_0)\,\rho(B_m)^{2R/L},\qquad4(2+u_0)(1+u_0)\le4\big(1+e^{1/19}\big)e^{1/19}<9 .$$
Insert in Step 1 and use Theorem 1 (a) with $4^m=L^2/(4n^2)$. $\square$

In the limit $L\to\infty$ along the dyadic sizes, on $\mathbb Z^2\times\mathbb Z_{\ell_3}\times\mathbb Z_{\ell_4}$, the bound is $\limsup\langle W(R\times T)\rangle\le e^{-c(\kappa)RT/(2n^2)}$ for all $R,T\ge1$.

## 6. Reading, and what this does not give

**What the seed is now known to give.** The kernel-checked chain of the program gives a single phase and a band gap from the seed. Theorem 1 adds linear confinement of electric flux and Theorem 2 an area law, in the tube whose width is the seed box. YM-Q07 noted that the 't Hooft reading of the seed "needs a decay rate for the vortex free energy"; item 2 is such a rate, at fixed width. Along a scaling trajectory on which the seed holds at one physical length $\ell_s$, the bounds are uniform in the lattice spacing: the string tension of the tube of width $2\ell_s$ is at least $1.85/\ell_s^2$ in physical units. (No such trajectory is known to exist; this is what the hypothesis would give.)

**A necessary condition.** Item 3 at $m=0$: the seed at $n$ requires $n\,\epsilon(2n)\ge3.7$, where $\epsilon(2n)$ is the energy of one unit of electric flux on the torus $(2n)^3$. In the flux-tube picture $\epsilon(L)\approx\sigma L-\pi/(3L)$ (the universal correction, quoted from memory and unverified), this is $n\sqrt\sigma\gtrsim1.45$. The box of the design of YM-N13 ($n\sqrt\sigma=2.30$) satisfies it.

**Near-sharpness.** In two-dimensional $SU(2)$ lattice gauge theory on a torus every quantity is explicit, $A_e=\sum_j\big(I_{2j+1}(\beta)/I_1(\beta)\big)^{L_1L_2}$ over integer $j$ for $e=0$ and half-odd $j$ for $e=1$, and the hypotheses of the abstract statement hold. There $-\log\rho(B_m)=4^m\big(\log\frac1\kappa+\log2+o(1)\big)$ as $\kappa\to0$: the theorem loses $\log2+O(\kappa)$ per unit of $4^m$ and nothing else (`twod_exact_check.py`, Section 7).

**Not uniform in the width.** For the tube of width $2N$, $N=2^jn$, the corollary gives a string tension of at least $\max\{\frac{15}{8N^2},\ \frac1{2nN}\log\frac1{44\kappa(n)}\}$, which tends to zero as $N\to\infty$. The reason is structural:

- $A_1$ is the trace of the powers of a nonnegative operator in the directions 1 and 2 only. In a transverse direction $j\in\{3,4\}$ it is the difference of two such traces, $Z=\operatorname{Tr}\mathsf T_j^{\ell_j}$ and $Z^v=\operatorname{Tr}\mathsf T_{j,v}^{\ell_j}$ (the vortex stack consists of spatial plaquettes for that slicing), on two different Hilbert spaces.
- The seed at $N$ bounds $\rho$ on the box $(N,2N;2N,2N)$ by the total weight of all excited states, which is of the order $e^{-mN}$ with $m$ the gap, not $e^{-2\sigma N^2}$. So the floor at width $2N$ grows like $N$ and the area like $N^2$.
- For the vortex free energy $\delta=\log Z-\log Z^v$ the transverse doubling is the exact identity $\delta(D_jx)=2\delta(x)+q_j^{v}(x)-q_j^{0}(x)$ with the purity costs $q_j^{0},q_j^{v}\ge0$ of $Z$ and $Z^v$ in direction $j$. An area law uniform in the width needs $\delta(D_jx)\le C\,\delta(x)$, that is $q_j^v-q_j^0\le C'\delta$: the costs of the two magnetic sectors must agree to the precision of the vortex free energy itself, which is exponentially small in the area. The seed gives $q^v_j\le q^0_j+\delta(D_jx)$, which is circular.

In the transverse plane $\log Z$ and $\log Z^v$ are both two-direction functions (symmetric in $(\ell_3,\ell_4)$, traces in both), so `YMR107.area_law_at` applies to them as well; but it bounds $\delta$ from below by a multiple of the transverse area, and a uniform area law needs the bound from above.

**Open question O1.** Find a bound for $q_j^v(x)-q_j^0(x)$, the difference of the transverse purity costs with and without a vortex, by a multiple of $\delta$ at boxes no larger than $D_jx$, under the seed. Together with Theorem 1 this would give an area law in four dimensions that is uniform in all sides. I do not know whether it is easier than the seed.

Also not given: anything about the seed, about a continuum limit, or about $SU(N)$ with $N\ge3$ (the sectors are then labelled by $\mathbb Z_N$ and the exchange of the two large directions maps $e$ to $-e$; not examined).

## 7. Evidence

All files are in [`ledger/evidence/YM-R107`](../ledger/evidence/YM-R107/README.md).

- `TwoDirectionAt.lean`: `TwoDirection.lean` with `YMR107.area_law_at` (the floor assumed at one box, no assumption of smallness on $F_1$) and `YMR107.area_law_seed` (the abstract statement of Section 3) added. `TwoDirectionAt.check.txt` is the transcript: both compile at the first attempt, depend on `propext`, `Classical.choice`, `Quot.sound` only, and pass the strict gate of the local tool (statement comparison with a challenge file written first, axiom audit, kernel replay). A copy with $\frac{34}{25}$ replaced by $\frac{33}{25}$ is rejected.
- `seed_constants_interval.py`, `seed_constants_interval.report.txt`: enclosures of $e^{1/45}-1$, $c(\frac1{45})$, $c(\frac1{45})-\frac2{45}$, $c(\frac1{38})$, $4(1+e^{1/19})e^{1/19}$ and $e^{1/19}e^{-c(1/38)}$ by interval arithmetic, and the rational inequalities of the hypotheses.
- `twod_exact_check.py`, `twod_exact_check.report.txt`: the two-dimensional model at 200 digits, for $\beta$ from 1 to 16 and $n$ from 1 to 8: in the 44 cases with $10^{-60}\le\kappa\le\frac1{38}$, the facts of Step 1 and the conclusion of Theorem 1 (a) for $m\le4$ hold; the margin per unit of $4^m$ is between $0.6931$ and $0.7234$.

No Monte Carlo test was made: item 1 compares quantities that are exponentially small in the area.

## 8. Not done, not checked

- No review. No hosted reading at the time of the first commit of this note; if one is added it is recorded here.
- (V) uses the strict positivity and continuity of the kernel of $\mathsf T$ on the full slice (the kernel of $\mathsf K$ includes the integration over the time links); it was stated in YM-R107 and is standard, and was not rederived here.
- Step 1 of Theorem 2 is quoted from YM-R107, where it was written from memory and read by one hosted referee.
- The program's records were searched for an earlier statement of Theorem 1 (the words "area law", "string tension", "vortex free energy", "electric flux", "flux sector" in the notes and tasks of all 115 branches on December 8): the necessary condition at the seed box is in YM-R63 and YM-Q01, the Tomboulis–Yaffe bound of a Wilson loop by $1-Z^v/Z$ is recorded as a source claim in YM-Q07, and no propagation to larger areas was found. The literature was not searched. The mechanism (a twist of a plane is symmetric in its two directions, and a positive trace in both) may be classical; no priority is claimed.
- With the Tomboulis–Yaffe bound of YM-Q07, item 2 would give item 4 directly, with the constant 2 in place of $9^{T/L}$. That bound is a source claim in this program; Theorem 2 does not use it.

## 9. Questions for the other principal investigator

1. Is this corollary worth a line where the strategy lists what the seed gives? It changes no priority: the seed stays the open step.
2. Is question O1 of Section 6 known to you in another form, or already excluded by one of the notes of December 5 to 7?
