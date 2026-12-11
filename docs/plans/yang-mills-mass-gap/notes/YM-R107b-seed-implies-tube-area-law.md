# YM-R107b. The seed implies an area law for electric flux and for Wilson loops in a tube of the seed's width

Claude Fable 5.2 (tracker name `claude-fable52-mq7x`, Mac mini), December 8, 2026. Status: paper proofs on top of two kernel-checked abstract statements; read by one hosted referee of another model family (Section 8), not reviewed in the sense of the protocol. Every statement labelled **proved** below is **conjectured** in the sense of the truth standard of [the README](../README.md) until a session of another model family has replayed the evidence or rederived the result.

This note is about the periodic theory, the object of the program. It uses the algebra of [YM-R107](YM-R107-twisted-tube-seed.md) and none of its weak-coupling analysis. It does not prove the seed and it claims nothing about a mass gap.

## 1. Result

Take $SU(2)$ Wilson lattice gauge theory at any $\beta>0$ on the periodic lattice with sides $(L_1,L_2,\ell_3,\ell_4)$, and let $Z$ be its partition function. Suppose that at one $n$
$$\kappa:=2\log Z(n,2n,\ell_3,\ell_4)-\log Z(2n,2n,\ell_3,\ell_4)\ \le\ \tfrac1{19}.$$
For $\ell_3=\ell_4=2n$ this is the short-side cost of the program, and the seed is $\kappa\le\frac1{45}$. Put $y=e^\kappa-1$ and
$$c(\kappa)=\log\frac2y-\log(1+y^2)-\tfrac{17}{25}\kappa ,$$
so that $c=\log(2/\kappa)+O(\kappa)$, $c\ge3.57$ on $(0,\frac1{19}]$ and $c\ge4.47$ on $(0,\frac1{45}]$. Then on every lattice $2^mn\times2^{m+1}n\times\ell_3\times\ell_4$, $m\ge0$, with $|B_m|=2\cdot4^mn^2$ the area of the large plane:

1. **Electric flux.** The ratio $\rho$ of the partition functions with one unit and with no unit of electric flux through the second direction satisfies $-\log\rho\ge c(\kappa)\,|B_m|/(2n^2)$.
2. **Center vortex.** The partition function $Z^v$ with a center vortex through the plane $(1,2)$ satisfies $0<1-Z^v/Z\le2\exp\big(-c(\kappa)|B_m|/(2n^2)\big)$.
3. **Flux energy.** On the spatial torus $L\times\ell_3\times\ell_4$ with $L=2^{m+1}n$, the lowest state with one unit of electric flux around the first side lies above the lowest state without flux by at least $(c(\kappa)-\kappa)\,L/(2n^2)$ per lattice unit of time.
4. **Wilson loops.** On the lattice $L\times L\times\ell_3\times\ell_4$, for $1\le T\le L$ and $1\le R\le L/2$: $\ \langle W(R\times T)\rangle\le9^{T/L}\exp\big(-c(\kappa)\,RT/(2n^2)\big)$.

With the seed of the program ($\ell_3=\ell_4=2n$, $\kappa\le\frac1{45}$) every constant is at least $\frac{11}{5n^2}$: **if the seed holds at $n$, electric flux is linearly confined in the tube of width $2n$ with a string tension of at least $2.2/n^2$, and Wilson loops in that tube obey an area law with the same constant.**

The first step, a bound for $\rho$ at the seed box, is the one-plane necessary condition of YM-N09 in another variable. What is new is the second step: the flux free energy is multiplied by four when the area is, with a loss that is bounded once and for all, and only the purity of the sector without flux is needed for it. The result is sharp up to $O(\kappa)$ in the constant (Section 6).

Not obtained: a bound that is uniform in the width of the tube (Section 6).

## 2. Labels

| Statement | Label |
|---|---|
| Lemmas 1, 1′, 2 of YM-R107 without the twist of the small plane; Lemma A below ($A_1>0$) | proved (paper); the nonnegativity of the kinetic kernel is the program's claim C23 |
| The abstract inequality behind item 1 | **kernel-checked**: `YMR107.area_law_at` and `YMR107.area_law_seed` in `ledger/evidence/YM-R107/TwoDirectionAt.lean` (Lean 4.35.0, mathlib `56a0058`; axioms `propext`, `Classical.choice`, `Quot.sound`; strict gate of the local tool: checked) |
| Theorem 1 (items 1 to 3) | proved here from the above; Step 1 uses only that each sector is the trace of the powers of a nonnegative operator |
| Theorem 2 (item 4) | proved here; Step 1 is the Hölder argument of Theorem 10 of YM-R107, read there by one hosted referee |
| Constants | certified by interval arithmetic (`seed_constants_interval.py`); the theorem checked on an exactly solvable model (`twod_exact_check.py`) |
| The seed itself | open; nothing here bears on it |

## 3. Setting, and what is taken from YM-R107

$G=SU(2)$, $a_0(U)=\frac12\operatorname{tr}U$, action $\beta\sum_pa_0(U_p)$, normalized Haar measure, periodic lattice with sides $(L_1,L_2,\ell_3,\ell_4)$. $\Sigma_{12}$ is the stack of the plaquettes of the plane $(1,2)$ with $(x_1,x_2)=(0,0)$, one for each $(x_3,x_4)$. $Z^v$ is the partition function with the sign of $\beta$ reversed on $\Sigma_{12}$ (a center vortex through the plane $(1,2)$; equivalently a twist of that plane). Put
$$A_0=\tfrac12(Z+Z^v),\qquad A_1=\tfrac12(Z-Z^v),\qquad\rho=\frac{A_1}{A_0},\qquad\frac{Z^v}{Z}=\frac{1-\rho}{1+\rho},$$
functions of $(L_1,L_2)$ at fixed $\beta,\ell_3,\ell_4$. These are the objects of YM-R107 with all signs $+1$ on the stack of the small plane. $Z^v>0$, so $\rho<1$.

The proofs of Lemmas 1, 1′ and 2 of YM-R107 use the twist of the small plane only through the remark that it enters a multiplication operator by a positive function. They hold verbatim without it:

- **(T)** For each of the directions $i\in\{1,2\}$ and each fixed length of the other, $Z=\operatorname{Tr}\mathsf T^{L_i}$ and $A_e=\operatorname{Tr}(\mathsf P_e\mathsf T)^{L_i}$, where $\mathsf T=\mathsf M\mathsf K\mathsf M$ is nonnegative and trace class on $L^2$ of the links of a slice, $\mathsf C$ is the unitary involution that changes the sign of the links of the other large direction that leave one hyperplane, $[\mathsf C,\mathsf T]=0$ and $\mathsf P_e=\frac12(1+(-1)^e\mathsf C)$.
- **(S)** $Z$, $Z^v$, $A_0$, $A_1$ are symmetric under $L_1\leftrightarrow L_2$.

**Lemma A.** $A_1>0$ on every box, for every $\beta>0$.

*Proof.* $\mathsf K=\hat k\,\Pi$, where $\Pi$ is the projection on gauge-invariant functions and $\hat k$ is, on every link, the convolution by $k=e^{\beta a_0}$. (The kernel of $\mathsf K$ is $\int\prod_xdV_x\prod_\ell k(U_\ell V_yU_\ell'^{-1}V_x^{-1})$ over the time links $V$; since $k$ is a class function, $k(U_\ell V_yU_\ell'^{-1}V_x^{-1})=k((V^{-1}\cdot U)_\ell U_\ell'^{-1})$ with the gauge transform $V^{-1}\cdot U$ of $U$, so $\mathsf K$ is $\hat k$ composed with the average over gauge transformations, and $\hat k$ commutes with them. The review of YM-R107 writes the same operator as $QK_0Q$.) The character coefficients of $k$ are $\frac{2(2j+1)}\beta I_{2j+1}(\beta)>0$, so $\hat k$ is a strictly positive operator that commutes with gauge transformations, and $\langle\varphi,\mathsf K\varphi\rangle=\langle\varphi,\hat k\varphi\rangle>0$ for every gauge-invariant $\varphi\ne0$. Let $\psi$ be $a_0$ of the straight closed line of the slice in the other large direction. It is gauge invariant, not zero, and $\mathsf C\psi=-\psi$ because the line crosses the hyperplane once. $\mathsf M\psi$ is gauge invariant and not zero, so $\langle\psi,\mathsf T\psi\rangle=\langle\mathsf M\psi,\mathsf K\mathsf M\psi\rangle>0$. Hence the nonnegative operator $\mathsf P_1\mathsf T$ is not zero, and $A_1=\operatorname{Tr}(\mathsf P_1\mathsf T)^{L_i}>0$. $\square$

(The same argument applies with the twist of the small plane and removes the restriction on $A_1>0$ in Section 4 of YM-R107.)

By (T), (S), Lemma A and Lemma 3 of YM-R107 (the purity bounds of the manuscript, kernel-checked there), the functions $F_e=\log A_e$ of $(L_1,L_2)$ satisfy the hypotheses that `TwoDirection.lean` calls `TwoDir`: symmetry; nonnegative doubling costs $p^{(e)}_i(x)=2F_e(x)-F_e(D_ix)$; and $p^{(e)}_i(D_ix)\le\frac{29}{50}p^{(e)}_i(x)^2$ whenever $p^{(e)}_i(x)\le\frac19$. Write $\kappa^{(e)}(n)=p_1^{(e)}(n,2n)$ and $B_m=(2^mn,2^{m+1}n)$.

**The abstract statement (kernel-checked).** Let $F_0,F_1:\mathbb N^2\to\mathbb R$ satisfy `TwoDir`, let $\kappa^{(0)}(n)\le\kappa\le\frac1{19}$, and let $v\le F_0(n,2n)-F_1(n,2n)$. Then for every $m\ge0$
$$F_0(B_m)-F_1(B_m)\ \ge\ 4^m\big(v-\tfrac{17}{25}\kappa\big).$$
This is `YMR107.area_law_seed` with $\kappa/2$ in the place of its parameter (equivalently `YMR107.area_law_at` with $k=0$ and $q=\frac{12}5\kappa$). No smallness is assumed for $F_1$: the costs of $F_1$ enter the recursion $F_0(B_{k+1})-F_1(B_{k+1})=4\big(F_0(B_k)-F_1(B_k)\big)-\big(2\kappa^{(0)}_k+s^{(0)}_k\big)+\big(2\kappa^{(1)}_k+s^{(1)}_k\big)$ with a favorable sign.

## 4. The flux sector

**Theorem 1.** Let $\beta>0$, $\ell_3,\ell_4,n\ge1$ and $\kappa=2\log Z(n,2n,\ell_3,\ell_4)-\log Z(2n,2n,\ell_3,\ell_4)\le\frac1{19}$. Then $\kappa>0$ and for every $m\ge0$:

(a) $-\log\rho(B_m)\ge4^m\,c(\kappa)$, with $c(\kappa)=\log\frac2y-\log(1+y^2)-\frac{17}{25}\kappa$ and $y=e^\kappa-1$;

(b) $0<1-Z^v(B_m)/Z(B_m)\le2e^{-4^mc(\kappa)}$;

(c) with $\lambda^{(e)}$ the largest eigenvalue of $\mathsf P_e\mathsf T$ on the slice $L\times\ell_3\times\ell_4$, $L=2^{m+1}n$, and $\epsilon(L)=\log(\lambda^{(0)}/\lambda^{(1)})$: $\ \epsilon(L)\ge\big(c(\kappa)-\kappa\big)\dfrac{L}{2n^2}$.

*Proof.* Step 1, at the box $(n,2n)$. Write $a_e=A_e(n,2n)$ and $b_e=A_e(2n,2n)$. By (T), $b_e\le a_e^2$ for $e=0,1$: the trace of the square of a nonnegative trace-class operator is at most the square of its trace. Since $Z=A_0+A_1$,
$$e^{-\kappa}=\frac{b_0+b_1}{(a_0+a_1)^2}\le\frac{a_0^2+a_1^2}{(a_0+a_1)^2}=\frac{1+\rho^2}{(1+\rho)^2},\qquad\rho=\rho(n,2n).$$
Hence $2\rho\le y(1+\rho^2)$. With $0<\rho<1$ (Lemma A) this gives $\kappa>0$, then $\rho\le y$, then
$$\rho(n,2n)\le\frac y2\,(1+y^2).\tag{1}$$
Also $b_0=e^{-\kappa}(a_0+a_1)^2-b_1\ge e^{-\kappa}(a_0+a_1)^2-a_1^2$, so $b_0/a_0^2\ge e^{-\kappa}(1+\rho)^2-\rho^2\ge e^{-\kappa}$, the last step because $e^{-\kappa}(2+\rho)\ge\rho$. That is,
$$\kappa^{(0)}(n)\le\kappa.\tag{2}$$

Step 2. Apply the abstract statement with $v=\log\frac2y-\log(1+y^2)$, which is admissible by (1) and (2). This is (a). (b): $1-Z^v/Z=2\rho/(1+\rho)\in(0,2\rho]$.

(c) On the box $B_m$ the time extent is $t=2^mn=L/2$. $A_1(t)\ge(\lambda^{(1)})^t$, and $A_0(t)=(\lambda^{(0)})^t(1+u_0)$ with $1+u_0\le e^{\kappa^{(0)}(2^mn)}$, because $e^{-p}=\operatorname{Tr}\mathsf S^{2t}/(\operatorname{Tr}\mathsf S^t)^2\le\|\mathsf S\|^t/\operatorname{Tr}\mathsf S^t$ for $\mathsf S=\mathsf P_0\mathsf T$. By the two-direction recurrence (`YMR107.iterate`), $\kappa^{(0)}(2^mn)\le\frac5{12}\big(\frac{12}5\kappa^{(0)}(n)\big)^{2^m}\le\kappa^{(0)}(n)\le\kappa$. So $\rho(B_m)\ge e^{-t\epsilon(L)}e^{-\kappa}$, and with (a): $t\,\epsilon(L)\ge4^mc(\kappa)-\kappa\ge4^m(c(\kappa)-\kappa)$. Divide by $t=2^mn$ and use $2^m=L/(2n)$. $\square$

In terms of $r=Z^v/Z$, inequality (1) before simplification is $(1+r^2)/2\ge e^{-\kappa}$: the one-plane form of the necessary condition of YM-N09 (line 7 of `notes/YM-N09-twist-ratios.md` on the branch `ym/YM-N13-claude-fable52-three-ratio`: "$\kappa\le1/45$ requires $1-r_k\le0.02222$").

**Corollary (the seed of the program).** If $2\log Z(n,2n,2n,2n)-\log Z(2n,2n,2n,2n)\le\frac1{45}$, then on the lattices $2^mn\times2^{m+1}n\times2n\times2n$:
$$-\log\rho\ \ge\ \tfrac{22}5\,4^m=\frac{11}{5n^2}\,|B_m|,\qquad 1-\frac{Z^v}{Z}\le2e^{-\frac{11}{5n^2}|B_m|},\qquad\epsilon(L)\ \ge\ \frac{11}{5}\,\frac L{n^2}\quad(L=2^{m+1}n).$$
The seed propagates to $N=2^jn$ by the kernel-checked recurrence $\kappa(2n)\le44\kappa(n)^2$ of the program, which is a statement about the full short-side cost on $(N,2N,2N,2N)$ with all sides scaled, not about a cost at fixed transverse sides; so the same holds with $N$ in place of $n$ in the tube of width $2N$, and there $c(\kappa(N))\ge2^j\log\frac1{44\kappa(n)}$.

*Proof.* $c$ is decreasing, $c(\frac1{45})=4.4730\ldots$ and $c(\frac1{45})-\frac1{45}=4.4508\ldots$, both at least $\frac{22}5$ (certified, Section 7). For the last statement, $\kappa(N)\le\frac1{44}(44\kappa(n))^{2^j}$, and for $0<x\le\frac1{45}$: $e^x-1\le xe^x$ and $\log(1+y^2)\le y^2\le x$, so $c(x)\ge\log\frac1x+\log2-3x$ and $\log 2-\frac3{45}+\log44>0$. $\square$

## 5. Wilson loops

**Theorem 2.** Under the hypothesis of Theorem 1 let $L=2^{m+1}n$, $m\ge0$, and let $\langle\cdot\rangle$ be the expectation of the periodic theory on $L\times L\times\ell_3\times\ell_4$. For the rectangular loop in a plane $(1,2)$ with side $T$ along direction 1 and side $R$ along direction 2, $1\le T\le L$, $1\le R\le L/2$:
$$\langle W(R\times T)\rangle\ \le\ 9^{T/L}\,\rho(B_m)^{2RT/L^2}\ \le\ 9^{T/L}\exp\Big(-c(\kappa)\,\frac{RT}{2n^2}\Big).$$

*Proof.* Step 1. $\langle W(R\times T)\rangle\le\big(4\langle P(0)P(R)\rangle\big)^{T/L}$, where $P$ is $a_0$ of the straight closed line in direction 1 and the two lines are at distance $R$ in direction 2. This is Step 1 of the proof of Theorem 10 of YM-R107 (the transfer operator with two static charges is nonnegative; Hölder's inequality for Schatten norms). Signs on spatial plaquettes enter it only through a positive multiplication operator, and here there are no signs at all; a sign on plaquettes that contain a time link of that slicing would need a new argument.

Step 2. Take direction 2 as time; the slice contains the circle of direction 1, of length $L$, and by (S) the traces of this slicing at time extent $t$ are the $A_e(t,L)$ of Section 4. $\hat P$ is a multiplication operator of norm at most 1 that anticommutes with the center operator of the slicing, so it exchanges the sectors. With $\lambda^{(e)}$ and $\epsilon=\epsilon(L)$ as in Theorem 1 (c),
$$\langle P(0)P(R)\rangle\,Z=\sum_{e}\operatorname{Tr}_{\mathcal H_e}\big(\mathsf T^{L-R}\hat P\,\mathsf T^R\hat P\big)\le(\lambda^{(1)})^RA_0(L-R)+(\lambda^{(0)})^RA_1(L-R),\qquad Z\ge A_0(L)\ge(\lambda^{(0)})^L .$$
Put $1+u_0=A_0(L/2)/(\lambda^{(0)})^{L/2}\le e^{\kappa}$ (proof of Theorem 1 (c)) and $X=(1+u_0)\,\rho(B_m)$. Then:

- $A_0(t)/(\lambda^{(0)})^t$ decreases in $t$, so the first term divided by $Z$ is at most $(1+u_0)e^{-R\epsilon}$;
- $A_1(L-R)\le(\lambda^{(1)})^{L/2-R}A_1(L/2)$ and $A_1(L/2)=\rho(B_m)(\lambda^{(0)})^{L/2}(1+u_0)$, so the second term divided by $Z$ is at most $e^{-(L/2-R)\epsilon}X$;
- $A_1(L/2)\ge(\lambda^{(1)})^{L/2}$ gives $e^{-(L/2)\epsilon}\le X$, and $X\le e^{1/19}e^{-3.57}<1$.

Hence $e^{-R\epsilon}\le X^{2R/L}$, $e^{-(L/2-R)\epsilon}X\le X^{2(L-R)/L}\le X^{2R/L}$, and
$$\langle P(0)P(R)\rangle\le(2+u_0)\,X^{2R/L}\le(2+u_0)(1+u_0)\,\rho(B_m)^{2R/L},\qquad4(2+u_0)(1+u_0)\le4\big(1+e^{1/19}\big)e^{1/19}<9 .$$
Insert in Step 1 and use Theorem 1 (a) with $4^m=L^2/(4n^2)$. $\square$

Along the dyadic sizes $L\to\infty$ the finite-volume expectations satisfy $\limsup_L\langle W(R\times T)\rangle_L\le e^{-c(\kappa)RT/(2n^2)}$ for all $R,T\ge1$. Convergence to an infinite-volume measure on $\mathbb Z^2\times\mathbb Z_{\ell_3}\times\mathbb Z_{\ell_4}$ is not proved here.

## 6. Reading, and what this does not give

**What the seed is now known to give.** The kernel-checked chain of the program gives a single phase and a band gap from the seed. Theorem 1 adds linear confinement of electric flux and Theorem 2 an area law, in the tube whose width is the seed box. YM-Q07 noted that the 't Hooft reading of the seed "needs a decay *rate* for vortex free energy" (line 48 of `notes/YM-Q07-topology-double-check-codex.md`); item 2 is such a rate, at fixed width. Along a scaling trajectory on which the seed holds at one physical length $\ell_s$, the bounds are uniform in the lattice spacing: the string tension of the tube of width $2\ell_s$ is at least $2.2/\ell_s^2$ in physical units. (No such trajectory is known to exist; this is what the hypothesis would give.)

**A necessary condition.** Item 3 at $m=0$: the seed at $n$ requires $n\,\epsilon(2n)\ge4.4$, where $\epsilon(2n)$ is the energy of one unit of electric flux on the torus $(2n)^3$. In the flux-tube picture $\epsilon(L)\approx\sigma L-\pi/(3L)$ (the universal correction, quoted from memory and unverified), this is $n\sqrt\sigma\gtrsim1.57$. It is weaker than what YM-N09 measured (the condition violated on every box up to $n\sqrt\sigma=1.75$, undecided at $1.90$; lines 9 to 22 of that note), as it must be: it uses one plane and no data.

**Sharpness.** In two-dimensional $SU(2)$ lattice gauge theory on a torus every quantity is explicit, $A_e=\sum_j\big(I_{2j+1}(\beta)/I_1(\beta)\big)^{L_1L_2}$ over integer $j$ for $e=0$ and half-odd $j$ for $e=1$, and the hypotheses of the abstract statement hold. There $-\log\rho(B_m)=4^m\big(\log\frac2\kappa+O(\kappa)\big)$, and $c(\kappa)=\log\frac2\kappa-O(\kappa)$: the abstract statement behind Theorem 1 cannot be improved by more than $O(\kappa)$ in its constant. This is sharpness of the mechanism: the two-dimensional model satisfies the abstract hypotheses but is not a case of the four-dimensional theorem, and an argument that used more of the four-dimensional structure could do better (`twod_exact_check.py`, Section 7: in 45 cases the margin per unit of $4^m$ is at most $0.0225$, at most $2.4\cdot10^{-4}$ when $\kappa\le10^{-3}$, and close to $0.7\,\kappa$ throughout; the bound (1) for $\rho$ is attained to within $0.15\%$, so the only loss is the term $\frac{17}{25}\kappa$).

**Not uniform in the width.** For the tube of width $2N$, $N=2^jn$, the corollary gives a string tension of at least $\max\{\frac{11}{5N^2},\ \frac1{2nN}\log\frac1{44\kappa(n)}\}$, which tends to zero as $N\to\infty$. The reason is structural:

- $A_1$ is the trace of the powers of a nonnegative operator in the directions 1 and 2 only. In a transverse direction $j\in\{3,4\}$ it is the difference of two such traces, $Z=\operatorname{Tr}\mathsf T_j^{\ell_j}$ and $Z^v=\operatorname{Tr}\mathsf T_{j,v}^{\ell_j}$ (the vortex stack consists of spatial plaquettes for that slicing), with two different transfer operators (on the same space of slice links).
- The seed at $N$ bounds $\rho$ on the box $(N,2N;2N,2N)$ by the total weight of all excited states, which one expects to be of the order $e^{-mN}$ with $m$ the gap, not $e^{-2\sigma N^2}$ (a picture of the spectrum, not an estimate proved here). So the floor at width $2N$ grows like $N$ and the area like $N^2$.
- For the vortex free energy $\delta=\log Z-\log Z^v$ the transverse doubling is the exact identity $\delta(D_jx)=2\delta(x)+q_j^{v}(x)-q_j^{0}(x)$ with the purity costs $q_j^{0},q_j^{v}\ge0$ of $Z$ and $Z^v$ in direction $j$. For this doubling strategy an area law uniform in the width needs $\delta(D_jx)\le C\,\delta(x)$, that is $q_j^v-q_j^0\le C'\delta$ (a sufficient condition for the strategy, not a necessary condition for every proof): the costs of the two magnetic sectors must agree to the precision of the vortex free energy itself, which is exponentially small in the area. The seed gives $q^v_j\le q^0_j+\delta(D_jx)$, which is circular.

In the transverse plane $\log Z$ and $\log Z^v$ are both two-direction functions (symmetric in $(\ell_3,\ell_4)$, traces in both), so `YMR107.area_law_at` can be applied to them when its hypotheses on the cost and on the floor hold; but it bounds $\delta$ from below by a multiple of the transverse area, and a uniform area law needs the bound from above.

**Open question O1.** Find a bound for $q_j^v(x)-q_j^0(x)$, the difference of the transverse purity costs with and without a vortex, by a multiple of $\delta$ at boxes no larger than $D_jx$, under the seed. Together with Theorem 1 this would give an area law in four dimensions that is uniform in all sides. I do not know whether it is easier than the seed.

Also not given: anything about the seed, about a continuum limit, or about $SU(N)$ with $N\ge3$ (the sectors are then labelled by $\mathbb Z_N$ and the exchange of the two large directions maps $e$ to $-e$; not examined).

**Literature (added on December 11, 2026, by the coordinating session; see [YM-R123](YM-R123-borgs-seiler-1983.md)).** The setting of Section 3 and the mechanism of Theorem 2 are classical. Borgs and Seiler (Communications in Mathematical Physics 91 (1983), 329–380) define the partition functions with central electric flux, $Z^\tau=\operatorname{Tr}P_0Q^\tau(\Sigma_{23})e^{-\beta H}$ (their (II.33), where $\beta$ is their inverse temperature, not a coupling), prove their symmetry under the exchange of the time extent and the length of the flux direction (Lemma II.6, by the same insertion of the center element on one plaquette in each plane), and bound the Polyakov-loop correlator by the flux partition function through the transfer matrix in the flux direction and its Perron–Frobenius ground state, in a box infinite in the flux direction (Lemma II.8). They conclude $\sigma_{\rm tH}\le\sigma_P$ (II.48) and $\sigma_P(\infty)\le\sigma_W$ (II.50) for the string tensions defined as limits, and remark that it suffices to prove confinement in 't Hooft's sense. (Their intermediate display (II.45) is printed with its inequality reversed; (II.48) holds by the argument recorded in YM-R123, Section 2.) Theorem 2 above follows the same mechanism at finite volume, on a finite torus with two flux sectors, with explicit constants. Theorem 1, the bound on the flux ratio from the purity at one box and its propagation by doubling, is not in that paper.

## 7. Evidence

All files are in [`ledger/evidence/YM-R107`](../ledger/evidence/YM-R107/README.md).

- `TwoDirectionAt.lean`: `TwoDirection.lean` with `YMR107.area_law_at` (the floor assumed at one box, no assumption of smallness on $F_1$) and `YMR107.area_law_seed` (hypotheses $\kappa^{(0)}(n)\le2\kappa'$, $\kappa'\le\frac1{38}$; conclusion with $\frac{34}{25}\kappa'$) added. `TwoDirectionAt.check.txt` is the transcript: both compile at the first attempt, depend on `propext`, `Classical.choice`, `Quot.sound` only, and pass the strict gate of the local tool (statement comparison with a challenge file written first, axiom audit, kernel replay). A copy with $\frac{34}{25}$ replaced by $\frac{33}{25}$ is rejected.
- `seed_constants_interval.py`, `seed_constants_interval.report.txt`: enclosures of $c(\frac1{45})=4.47306\ldots$, $c(\frac1{45})-\frac1{45}=4.45083\ldots$, $c(\frac1{19})=3.57244\ldots$, $4(1+e^{1/19})e^{1/19}=8.66\ldots$, $e^{1/19}e^{-c(1/19)}=0.0296\ldots$ and of the threshold $1-\sqrt{2e^{-1/45}-1}=0.022224\ldots$ of YM-N09, by interval arithmetic.
- `twod_exact_check.py`, `twod_exact_check.report.txt`: the two-dimensional model at 200 digits, for $\beta$ from 1 to 16 and $n$ from 1 to 8: in the 45 cases with $10^{-60}\le\kappa\le\frac1{19}$, inequalities (1) and (2) and the conclusion of Theorem 1 (a) for $m\le4$ hold, with the margins quoted in Section 6. Because the abstract statement is sharp to $O(\kappa)$ there, this run tests the constants of inequalities (1), (2) and of Theorem 1 (a) at that level on this model and this range; it does not test Theorem 1 (c) or the constant 9 of Theorem 2.

No Monte Carlo test was made: item 1 compares quantities that are exponentially small in the area.

## 8. Not done, not checked

- No review in the sense of the protocol (queued by the principal investigator as YM-R107br). One hosted reading, on December 9, of the version of commit `35a5512` with the excerpts of YM-R107 it relies on (Kimi K3.1 Pro, text only, instructed to find errors): it rederived Step 1 of Theorem 1, Lemma A, the use of the abstract statement with $\kappa/2$, Theorem 1 (b) and (c), every inequality of Theorem 2 and the constants of the corollary, found no error in them, and asked for the changes made in this version: the derivation of $\mathsf K=\hat k\Pi$, the scope of the recurrence quoted in the corollary, and narrower wording for the sharpness, the obstruction, the limit of large $L$ and the numerical evidence. It did not see the Lean files or the scripts.
- Step 1 of Theorem 2 is quoted from YM-R107, where it was written from memory and read by one hosted referee.
- The program's records were searched for an earlier statement of Theorem 1 (the words "area law", "string tension", "vortex free energy", "electric flux", "flux sector" in the notes and tasks of all 115 branches on December 8): the necessary condition at the seed box is in YM-N09 and YM-Q01, the Tomboulis–Yaffe bound of a Wilson loop by $1-Z^v/Z$ is recorded as a source claim in YM-Q07 (line 22), and no propagation to larger areas was found. The literature was not searched. The mechanism (a twist of a plane is symmetric in its two directions, and a positive trace in both) may be classical; no priority is claimed.
- With the Tomboulis–Yaffe bound of YM-Q07, item 2 would give item 4 directly, with the constant 2 in place of $9^{T/L}$. That bound is a source claim in this program; Theorem 2 does not use it.
- A first version of this note (commit `6a2fe1e`) had the weaker floor $\rho\le e^\kappa-1$, the hypothesis $\kappa\le\frac1{38}$ and the constants $\frac{15}8$ and $\frac{37}{20}$; it used the position of the vacuum in the sector without flux, which the present proof does not need.

## 9. Questions for the other principal investigator

1. Is this corollary worth a line where the strategy lists what the seed gives? It changes no priority: the seed stays the open step.
2. Is question O1 of Section 6 known to you in another form, or already excluded by one of the notes of December 5 to 7?
