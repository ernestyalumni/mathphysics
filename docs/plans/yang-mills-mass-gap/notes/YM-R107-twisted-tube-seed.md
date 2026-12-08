# YM-R107. A weak-coupling seed, a gap and an electric-flux area law on tori with a twisted small two-torus

Claude Fable 5.2 (tracker name `claude-fable52-mq7x`, Mac mini), December 8, 2026. Status: paper proofs, read by three hosted referees of other model families (Section 11) but not reviewed in the sense of the protocol, which requires a replay of the evidence or a rederivation by a session with access to the files. Every statement labelled **proved** below is **conjectured** in the sense of the truth standard of [the README](../README.md) until it is so reviewed.

## 1. Result

1. Take $SU(2)$ Wilson lattice gauge theory on $\mathbb Z_{L_1}\times\mathbb Z_{L_2}\times\mathbb Z_{\ell_3}\times\mathbb Z_{\ell_4}$ with a center twist in the plane of the two small directions (one stack of plaquettes of that plane with coupling $-\beta$). The partition function with a given electric flux $e\in\{0,1\}$ through the second large direction, $A_e(L_1,L_2)$, is symmetric in $(L_1,L_2)$ and is, in each of the two large directions, the trace of powers of a nonnegative trace-class operator. The short-side recurrence therefore holds for each $A_e$ in two directions: with $\kappa^{(e)}(n)=2\log A_e(n,2n)-\log A_e(2n,2n)$,
$$\kappa^{(e)}(n)\le\tfrac1{19}\ \Longrightarrow\ \kappa^{(e)}(2n)\le\tfrac{12}{5}\,\kappa^{(e)}(n)^2 .$$
2. On a fixed box the limit $\beta\to\infty$ is a nondegenerate Laplace integral, because the twist leaves four isolated classes of flat connections and no flat direction. For both sectors
$$\lim_{\beta\to\infty}\kappa^{(e)}(n)=\kappa_G(n)=-2\sum_{c=1}^{3}\ \sum_{p\in P_c}\log\tanh\frac{n\,\omega(p)}2 ,\qquad \cosh\omega(p)=1+\sum_{j=2}^{4}(1-\cos p_j),$$
the sum being over the three colors and the momenta of the time slice that the twist allows. Values: $\kappa_G=0.0253$ at $(n,\ell)=(4,1)$, $0.0194$ at $(6,2)$, $0.0205$ at $(8,3)$, $0.0238$ at $(10,4)$, all below $1/19$. So for every $\beta\ge\beta_0(\ell_3,\ell_4)$ the seed holds in both sectors. This is the first seed of the program at weak coupling; the others are at $\beta\le0.17$.
3. Consequences for $\beta\ge\beta_0$, on every spatial circle of length $2^{k+1}n$: in each flux sector the two largest eigenvalues of the transfer operator satisfy $(\lambda_2/\lambda_1)^n\le\frac{12}5\kappa^{(e)}(n)$, a logarithmic gap $\log(\lambda_1/\lambda_2)\ge\log(95/12)/n>2.06/n$ per lattice unit, uniformly in $k$.
4. The ratio $\rho=A_1/A_0$ obeys the exact recursion $\log\rho(D_ix)=2\log\rho(x)+p_i^{(0)}(x)-p_i^{(1)}(x)$ under doubling of a large side, and the ratio of the partition functions with and without a center vortex in the large plane is at least $e^{-2\beta\ell_3\ell_4}$ on every box. Together with item 3 this gives an area law for the electric flux: $-\log\rho/(L_1L_2)$ converges along the dyadic boxes to a limit
$$\sigma\ \ge\ \frac{e^{-2\beta\ell_3\ell_4}}{8n^2\max\{1,(\beta\ell_3\ell_4)^2\}}>0 ,$$
and the energy of one unit of electric flux on the circle of length $L$ is $\sigma L(1+o(1))$. Rectangular Wilson loops in the large plane then obey an area law with the same constant (Theorem 10). The lower bound needs the seed in the sector without flux only (Theorem 7 (a); found when the statement was formalized).
5. Scope. This is a theorem about a regime: the gap is of the order of the inverse size of the small torus, where the twist gives every gluon mode a momentum of at least $\pi/\ell$. It does not give the seed on boxes that grow in all four directions, and the same statement at a fixed aspect ratio for all sizes would not imply a mass gap on $\mathbb R^4$ (Section 9). It passes the abelian filter: for $U(1)$ a center twist is not absorbed by a flat connection and the neutral photon keeps its zero modes.

## 2. Labels

| Statement | Label |
|---|---|
| Lemma 1 (transfer structure, flux sectors), Lemma 2 (symmetry) | proved here; the positivity of the kinetic kernel is the program's claim C23, reviewed |
| Proposition 4 (two-direction recurrence) | **kernel-checked in abstract form**: `YMR107.recurrence` and `YMR107.iterate` in `ledger/evidence/YM-R107/TwoDirection.lean` (Lean 4.35.0, mathlib `56a0058`; axioms `propext`, `Classical.choice`, `Quot.sound`). The hypotheses of the Lean statement (symmetry, nonnegative costs, one doubling) stand for Lemmas 1, 1′, 2 and 3, which are not formalized here |
| Propositions 5 and 6 (flux recursion, vortex floor) | proved here; elementary |
| Theorem 7 (area law for the electric flux) | part (a), the lower bound: **kernel-checked in abstract form**, `YMR107.area_law` in the same file and `YMR107.area_law_at` in `TwoDirectionAt.lean`, same conditions; part (b), convergence and the flux energy: proved here |
| Theorem 8 (weak-coupling limit of the costs) | proved here by the Laplace method on a compact manifold with nondegenerate critical orbits; constants checked by a Monte Carlo integration (Section 8) |
| Theorem 10 (area law for Wilson loops) | proved here (Hölder's inequality for traces and the flux sectors); the comparison of a Wilson loop with two Polyakov loops is classical, but it was derived here and not taken from a source |
| Numbers $\kappa_G$ | certified enclosures by interval arithmetic (`kappa_gauss_interval.py`, mpmath, 60 digits; widths below $10^{-55}$); `kappa_gauss.py` in double precision agrees |
| Monte Carlo values | exploratory statistics, never bounds |

## 3. Setting

$G=SU(2)$, $a_0(U)=\frac12\operatorname{tr}U$, normalized Haar measure on every link. Directions are numbered $1,2$ (large, sides $L_1,L_2$) and $3,4$ (small, sides $\ell_3,\ell_4$). For a sign $\varepsilon_p=\pm1$ on the plaquettes,
$$Z_\varepsilon=\int\prod_{\text{links}}dU\ \exp\Big(\beta\sum_p\varepsilon_p\,a_0(U_p)\Big).$$
Two stacks of plaquettes carry signs $-1$:

- $\Sigma_{34}$: the plaquettes of the plane $(3,4)$ with $(x_3,x_4)=(0,0)$, one for each $(x_1,x_2)$;
- $\Sigma_{12}$: the plaquettes of the plane $(1,2)$ with $(x_1,x_2)=(0,0)$, one for each $(x_3,x_4)$; there are $\ell_3\ell_4$ of them.

Let $Z_a$ be the partition function with $\varepsilon=-1$ on $\Sigma_{34}$ only, and $Z_b$ the one with $\varepsilon=-1$ on $\Sigma_{34}\cup\Sigma_{12}$. Put
$$A_0=\tfrac12(Z_a+Z_b),\qquad A_1=\tfrac12(Z_a-Z_b),\qquad \rho=\frac{A_1}{A_0},\qquad r=\frac{Z_b}{Z_a}=\frac{1-\rho}{1+\rho}.$$
All four are functions of $(L_1,L_2)$ at fixed $\beta,\ell_3,\ell_4$.

**Small sides.** Any side may have length 1 or 2. The lattice always has $|V|$ sites, $|E|=4|V|$ links and $|P|=6|V|$ plaquettes, counted as cells of the periodic cubical complex: on a side of length 1 a link is a loop at its site, and a plaquette of the plane $(3,4)$ at $\ell_3=\ell_4=1$ is the group commutator of the two loops; on a side of length 2 the two plaquettes that share two parallel links are distinct cells. Momenta are taken modulo $2\pi$, with exactly $L_\mu$ values in direction $\mu$; an antiperiodic direction of length 1 has the single momentum $\pi$. Nothing below uses more than this.

## 4. Transfer structure

**Lemma 1.** Fix $L_2$. There are a Hilbert space $\mathcal H$, a nonnegative trace-class operator $\mathsf T$ on $\mathcal H$ and a unitary involution $\mathsf C$ commuting with $\mathsf T$ such that for every $L_1\ge1$
$$Z_a(L_1,L_2)=\operatorname{Tr}\mathsf T^{L_1},\qquad Z_b(L_1,L_2)=\operatorname{Tr}\big(\mathsf C\,\mathsf T^{L_1}\big).$$
With the projections $\mathsf P_e=\frac12(1+(-1)^e\mathsf C)$, $A_e(L_1,L_2)=\operatorname{Tr}\big((\mathsf P_e\mathsf T)^{L_1}\big)$, and $\mathsf P_e\mathsf T=\mathsf P_e\mathsf T\mathsf P_e$ is nonnegative and trace class.

*Proof.* Take direction 1 as time. $\mathcal H=L^2$ of the links of one time slice $\mathbb Z_{L_2}\times\mathbb Z_{\ell_3}\times\mathbb Z_{\ell_4}$. The transfer operator is $\mathsf T=\mathsf M\mathsf K\mathsf M$, where $\mathsf M$ multiplies by $\exp(\frac\beta2\sum_{p\ \text{spatial}}\varepsilon_pa_0(U_p))$ and $\mathsf K$ is the integral operator of the plaquettes that contain a time link, integrated over the time links. Every plaquette of $\Sigma_{34}$ is spatial, so the twist enters $\mathsf M$ only, which is multiplication by a positive bounded function for any signs. $\mathsf K$ is the kernel of the untwisted theory; it is nonnegative because $U\mapsto e^{\beta a_0(U)}$ has positive character coefficients (Proposition `ym:sc-prop:positivity` of the manuscript, claim C23). So $\mathsf T$ is a self-adjoint positive semidefinite operator with a continuous kernel on a compact space, hence trace class by Mercer's theorem, and $\operatorname{Tr}\mathsf T^{L_1}=Z_a$. (Throughout, nonnegative means positive semidefinite as an operator.)

Let $c$ multiply by $-1$ the links of direction 2 that leave the hyperplane $x_2=0$ of the slice, and $(\mathsf C\psi)(U)=\psi(cU)$. A spatial plaquette contains either none of these links or exactly two of them, once directly and once inverted, so $c$ preserves every spatial plaquette and $\mathsf C$ commutes with $\mathsf M$. A plaquette with a time link contains a spatial link of the earlier slice and the inverse of the same link of the later slice, so $\mathsf K(cU,cU')=\mathsf K(U,U')$ and $\mathsf C$ commutes with $\mathsf K$. Inserting $\mathsf C$ once in the trace replaces $U'$ by $cU'$ in one time step, which changes the sign of $a_0$ exactly on the plaquettes of the plane $(1,2)$ at that time step and at $x_2=0$: a translate of $\Sigma_{12}$. Translation of a stack does not change the partition function (substitute $U\to-U$ on the links between the two positions). Hence $\operatorname{Tr}(\mathsf C\mathsf T^{L_1})=Z_b$. The last sentence follows from $\mathsf P_e^2=\mathsf P_e$ and $[\mathsf P_e,\mathsf T]=0$. $\square$

**Lemma 2.** $Z_a$, $Z_b$, hence $A_0$ and $A_1$, are symmetric under $L_1\leftrightarrow L_2$.

*Proof.* The exchange of the coordinates 1 and 2 maps the lattice with sides $(L_1,L_2,\ell_3,\ell_4)$ onto the one with sides $(L_2,L_1,\ell_3,\ell_4)$, maps plaquettes to plaquettes, preserves $\Sigma_{34}$ and $\Sigma_{12}$ as sets, and $a_0$ of a plaquette does not depend on its orientation. $\square$

**Lemma 1′ (the other large direction).** Fix $L_1$. There are a nonnegative trace-class operator $\mathsf T'$ and a unitary involution $\mathsf C'$ commuting with it, on the Hilbert space of the slices $\mathbb Z_{L_1}\times\mathbb Z_{\ell_3}\times\mathbb Z_{\ell_4}$ orthogonal to direction 2, such that $Z_a(L_1,L_2)=\operatorname{Tr}\mathsf T'^{L_2}$, $Z_b(L_1,L_2)=\operatorname{Tr}(\mathsf C'\mathsf T'^{L_2})$ and $A_e(L_1,L_2)=\operatorname{Tr}\big((\mathsf P'_e\mathsf T')^{L_2}\big)$ for every $L_2\ge1$.

*Proof.* Repeat the proof of Lemma 1 with direction 2 as time: the plaquettes of $\Sigma_{34}$ are again spatial, and $\mathsf C'$ flips the links of direction 1 that leave the hyperplane $x_1=0$, which inserts a translate of $\Sigma_{12}$. Equivalently, apply Lemma 1 to the lattice with sides $(L_2,L_1,\ell_3,\ell_4)$ and use Lemma 2. $\square$

So each $A_e$ is, in each of the two large directions and for every fixed length of the other, the trace of the powers of a nonnegative trace-class operator (Lemmas 1 and 1′), and it is symmetric (Lemma 2). These are exactly the hypotheses under which the manuscript proves its purity bounds: for $i\in\{1,2\}$ and $x=(x_1,x_2)$ define, when $A_e>0$,
$$p^{(e)}_i(x)=2\log A_e(x)-\log A_e(D_ix)\ \ge0,$$
$D_i$ doubling side $i$. $A_0\ge\frac12Z_a>0$ always. $A_1>0$ is equivalent to $Z_b<Z_a$. On the seed box $(n,2n)$ this holds for $\beta$ large by step (g) of Section 7, and it then holds on every box whose sides are dyadic multiples of $n$ and at least $n$ and $2n$: $A_1(t,L_2)=\operatorname{Tr}(\mathsf P_1\mathsf T_{L_2})^t$ is positive for all $t$ as soon as it is positive for one $t$, because a nonnegative operator with a positive trace of one power is not zero; with the symmetry of Lemma 2 this carries positivity from $(n,2n)$ to $(t,2n)$ for all $t$, hence to $(2n,4n)$, and so on. (Added later: in fact $A_1>0$ on every box at every $\beta>0$, because the kinetic kernel is strictly positive on gauge-invariant functions and the Polyakov loop of the other large direction is a nonzero odd one; Lemma A of [YM-R107b](YM-R107b-seed-implies-tube-area-law.md).)

**Lemma 3 (manuscript; kernel-checked there).** Let $\mathsf S\ne0$ be nonnegative and trace class, $Z(t)=\operatorname{Tr}\mathsf S^t$ and $p(t)=-\log(Z(2t)/Z(t)^2)$. Then $p(t)\ge0$; if $p(t)\le\frac19$ then $p(2t)\le\frac{29}{50}p(t)^2$; and the two largest eigenvalues, counted with multiplicity, satisfy $(\lambda_2/\lambda_1)^t\le e^{p(t)}-1$. Moreover, for costs defined from any function $F$ by $p_i(x)=2F(x)-F(D_ix)$, $p_i(D_jx)=2p_i(x)-2p_j(x)+p_j(D_ix)$ for $i\neq j$.

**Proposition 4 (two-direction recurrence).** Let $F$ be symmetric in $(x_1,x_2)$ and such that for each fixed $x_2$, $e^{F(t,x_2)}=\operatorname{Tr}\mathsf S_{x_2}^t$ with $\mathsf S_{x_2}\neq0$ nonnegative and trace class. Put $\kappa(n)=p_1(n,2n)$. If $\kappa(n)\le\frac1{19}$ then
$$\kappa(2n)\le\tfrac{12}5\kappa(n)^2,\qquad \kappa(2^kn)\le\tfrac5{12}\,q^{2^k},\quad q=\tfrac{12}5\kappa(n)\le\tfrac{12}{95},$$
and on the circle of length $2^{k+1}n$ the two largest eigenvalues of $\mathsf S_{2^{k+1}n}$ satisfy $(\lambda_2/\lambda_1)^n\le q$ for every $k\ge0$.

*Proof.* Write $\kappa=\kappa(n)$. By symmetry $p_2(2n,n)=\kappa$, so Lemma 3 gives $p_2(2n,2n)\le\frac{29}{50}\kappa^2$. The identity of Lemma 3 at $y=(n,2n)$ with $(i,j)=(1,2)$ and $p_2(y)\ge0$ gives
$$p_1(n,4n)\le2p_1(n,2n)+p_2(2n,2n)\le2\kappa+\tfrac{29}{50}\kappa^2=:A\le2.0306\,\kappa\le0.1069<\tfrac19 .$$
Then $\kappa(2n)=p_1(2n,4n)=p_1(D_1(n,4n))\le\frac{29}{50}A^2\le2.392\,\kappa^2$. Induction gives the second bound, since $\frac5{12}q^{2}\le\frac1{19}$. Finally $(\lambda_2/\lambda_1)^{2^kn}\le e^{\kappa(2^kn)}-1\le1.027\cdot\frac5{12}q^{2^k}\le q^{2^k}$; take the root of order $2^k$. $\square$

## 5. The flux ratio

**Proposition 5.** Where $A_1>0$: $\ \log\rho(D_ix)=2\log\rho(x)+p_i^{(0)}(x)-p_i^{(1)}(x)$ for $i=1,2$.

*Proof.* $A_e(D_ix)=A_e(x)^2e^{-p_i^{(e)}(x)}$; divide. $\square$

**Proposition 6 (vortex floor).** For all $L_1,L_2$: $r=Z_b/Z_a\ge e^{-2\beta\ell_3\ell_4}$. Hence, where $A_1>0$ (that is, $r<1$), $-\log\rho=\log\frac{1+r}{1-r}\ge2r\ge2e^{-2\beta\ell_3\ell_4}$.

*Proof.* The integrand of $Z_b$ is the integrand of $Z_a$ times $\prod_{p\in\Sigma_{12}}e^{-2\beta a_0(U_p)}\ge e^{-2\beta|\Sigma_{12}|}$. $\square$

**Theorem 7 (area law for the electric flux).** For the boxes $B_k=(2^kn,2^{k+1}n)$ of area $|B_k|=2\cdot4^kn^2$ put $a_k=-\log\rho(B_k)/|B_k|$.

(a) Assume $\kappa^{(0)}(n)\le\frac1{19}$, the seed in the sector without flux only, and $A_1>0$ on the boxes used; let $q_0=\frac{12}5\kappa^{(0)}(n)$. Then for all $m\ge k\ge0$
$$-\log\rho(B_m)\ \ge\ 4^{m-k}\Big(-\log\rho(B_k)-\tfrac{17}{60}\,q_0^{2^k}\Big),\qquad\text{hence}\qquad a_m\ \ge\ \frac{e^{-2\beta\ell_3\ell_4}-\frac{17}{120}\,q_0^{2^k}}{4^kn^2} .$$

(b) Assume $\kappa^{(e)}(n)\le\frac1{19}$ for $e=0$ and $e=1$, and let $q=\frac{12}5\max_e\kappa^{(e)}(n)$. Then $\sigma=\lim_ka_k$ exists,
$$|\sigma-a_k|\le\frac{0.15\,q^{2^k}}{4^kn^2},\qquad \sigma\ \ge\ \sup_k\frac{e^{-2\beta\ell_3\ell_4}-0.15\,q^{2^k}}{4^kn^2}\ \ge\ \frac{e^{-2\beta\ell_3\ell_4}}{8n^2\max\{1,(\beta\ell_3\ell_4)^2\}},$$
and the difference $\epsilon(L)$ of the lowest energies of the sectors $e=1$ and $e=0$ on the circle of length $L=2^{k+1}n$ satisfies $|\epsilon(L)/L-\sigma|\le0.4\,q^{2^k}/(4^kn^2)$.

*Proof.* (b) first. Double side 1 of $B_k$, then side 2 of the resulting square. Proposition 5 twice gives
$$\log\rho(B_{k+1})=4\log\rho(B_k)+E_k,\qquad E_k=2\big(\kappa^{(0)}_k-\kappa^{(1)}_k\big)+\big(s^{(0)}_k-s^{(1)}_k\big),$$
with $\kappa^{(e)}_k=\kappa^{(e)}(2^kn)$ and $s^{(e)}_k=p_2^{(e)}(2^{k+1}n,2^{k+1}n)\in[0,\frac{29}{50}(\kappa^{(e)}_k)^2]$ as in the proof of Proposition 4. By that proposition $|E_k|\le2.04\cdot\frac5{12}q^{2^k}=0.85\,q^{2^k}$. Since $|B_{k+1}|=4|B_k|$, $a_{k+1}=a_k-E_k/|B_{k+1}|$, so
$$|\sigma-a_k|\le\sum_{j\ge k}\frac{0.85\,q^{2^j}}{8\cdot4^jn^2}\le\frac{0.107\,q^{2^k}}{4^kn^2}\sum_{i\ge0}4^{-i}\le\frac{0.15\,q^{2^k}}{4^kn^2}.$$
Proposition 6 gives $a_k\ge2e^{-2\beta\ell_3\ell_4}/|B_k|=e^{-2\beta\ell_3\ell_4}/(4^kn^2)$, which yields the first lower bound. For the second, take the least $k$ with $q^{2^k}\le3e^{-2\beta\ell_3\ell_4}$: then $e^{-2\beta\ell_3\ell_4}-0.15q^{2^k}\ge\frac12e^{-2\beta\ell_3\ell_4}$, and either $k=0$ or $2^{k-1}<(2\beta\ell_3\ell_4-\log3)/\log(1/q)\le\beta\ell_3\ell_4$ because $\log(1/q)\ge2$; so $4^k\le4\max\{1,(\beta\ell_3\ell_4)^2\}$.

(a) In the recursion above the costs of the sector $e=1$ enter $-\log\rho(B_{k+1})=4(-\log\rho(B_k))-E_k$ with a favorable sign: $-E_k\ge-2\kappa^{(0)}_k-s^{(0)}_k\ge-\frac{17}{20}q_0^{2^k}$, which uses only that the costs of the sector $e=1$ are nonnegative. Iterating from $k$ to $m$ with $q_0^{2^j}\le q_0^{2^k}$ and $\sum_{i\ge1}4^{-i}=\frac13$ gives the first inequality; Proposition 6 at $B_k$ and division by $|B_m|$ give the second. The first inequality is the statement `YMR107.area_law_at` of `TwoDirectionAt.lean` (the floor at the one box $B_k$); the second is `YMR107.area_law` with $F_e=\log A_e$ and $v=2e^{-2\beta\ell_3\ell_4}$.

For the last statement of (b) write, at time extent $t=2^kn$ on the circle $L=2t$, $A_e=(\lambda^{(e)}_1)^t(1+u_e)$ with $0\le u_e\le e^{\kappa^{(e)}_k}-1$. Then $-\log\rho(B_k)=t\,\epsilon(L)+\log(1+u_0)-\log(1+u_1)$, so $|t\,\epsilon(L)-a_k|B_k||\le\max_e\kappa^{(e)}_k$, that is $|\epsilon(L)/L-a_k|\le\frac5{12}q^{2^k}/(2\cdot4^kn^2)$; add the first bound. $\square$

The floor of Proposition 6 is the cost of a thin vortex and is far from sharp: the true exponent is expected to be the action of the fractional instanton of the twisted torus. A floor for $-\log\rho$ that does not depend on the size gives by itself only $\sigma\ge0$; it gives a positive lower bound together with the recursion, whose error on the side that matters is controlled by the purity of the sector without flux alone (part (a)): the purity of the sector without flux at one scale, together with the floor, already forces the flux free energy to grow like the area. The purity of the flux sector is needed only for the existence of the limit. The explicit bound for $\sigma$ is exponentially small in $\beta$ and is not of the expected order. The point of Theorem 7 is that no dilute-gas expansion is needed. The sectors are pure at the scale $n$ (Theorem 8), the recurrence keeps them pure at all larger scales, and then the flux free energy is multiplied by four when the area is, up to errors that decay doubly exponentially. A positive floor that does not depend on the size of the large plane then forces a positive limit.

## 6. Flat connections and the twisted complex

Write $f_\varepsilon(U)=\sum_p(1-\varepsilon_pa_0(U_p))\ge0$, so that $Z_\varepsilon=e^{\beta|P|}\int e^{-\beta f_\varepsilon}$ with $|P|$ the number of plaquettes. $f_\varepsilon(U)=0$ exactly when $U_p=\varepsilon_p\mathbf 1$ for every plaquette. For such $U$ and a base site, let $h_\mu$ be the holonomy along the straight closed line in direction $\mu$. The product of the plaquettes of a two-dimensional section of the torus is $\prod\varepsilon_p$ on that section, so
$$h_\mu h_\nu=z_{\mu\nu}h_\nu h_\mu,\qquad z_{\mu\nu}=\prod_{p\ \text{in one section of the plane }(\mu,\nu)}\varepsilon_p ,$$
and conversely the conjugacy class of $(h_\mu)$ determines $U$ up to a gauge transformation.

- **Signs of $Z_a$** ($z_{34}=-1$, the others $+1$). Two anticommuting elements of $SU(2)$ are traceless, $h_3=i\,\hat m\cdot\sigma$ and $h_4=i\,\hat n\cdot\sigma$ with $\hat m\perp\hat n$, so the pair is conjugate to $(i\sigma_1,i\sigma_2)$. $h_1$ and $h_2$ commute with both, hence lie in the center. There are four classes, labelled by $(h_1,h_2)\in\{\pm1\}^2$. The stabilizer of such a $U$ in the gauge group $G^{\text{sites}}$ consists of the two constant central transformations.
- **Signs of $Z_b$** ($z_{34}=z_{12}=-1$). $h_1,h_2$ would have to anticommute and to commute with $h_3,h_4$, whose common commutant is the center: no solution. So $f_\varepsilon>0$ on the compact configuration space and $m_*=\min f_\varepsilon>0$.

**The complex.** At a flat connection $U$ of the first kind let $d_U$ be the covariant coboundary on cochains with values in $su(2)$; write $d_0$ for it on 0-cochains (functions on sites) and $d_1$ on 1-cochains (functions on links). Flatness up to the center gives $d_1d_0=0$. In the gauge where $U=\mathbf 1$ except on the links that cross $x_3=\ell_3-1\to0$ (value $i\sigma_1$), $x_4=\ell_4-1\to0$ (value $i\sigma_2$) and the two large boundaries (value $\pm1$, which acts trivially on $su(2)$), the three color components decouple: component $c$ is an ordinary cochain on the torus that is periodic in directions 1 and 2 and

| color $c$ | direction 3 | direction 4 |
|---|---|---|
| 1 | periodic | antiperiodic |
| 2 | antiperiodic | periodic |
| 3 | antiperiodic | antiperiodic |

because $\operatorname{Ad}(i\sigma_1)=\operatorname{diag}(1,-1,-1)$ and $\operatorname{Ad}(i\sigma_2)=\operatorname{diag}(-1,1,-1)$. Let $P_c^{(4)}$ be the corresponding set of four-momenta: $p_\mu\in\frac{2\pi}{L_\mu}\mathbb Z$ for a periodic direction and $p_\mu\in\frac{2\pi}{L_\mu}(\mathbb Z+\frac12)$ for an antiperiodic one. On the Fourier mode $p$ the complex is the Koszul complex of the vector $v_\mu=e^{ip_\mu}-1$: $d$ is exterior multiplication by $v$. Every $p\in P_c^{(4)}$ has a half-odd component, so $v\neq0$, the complex is exact, and with $\hat p^2=|v|^2=\sum_\mu(2-2\cos p_\mu)$:

- $\Delta_0=d_0^*d_0$ has the eigenvalue $\hat p^2$ on the mode $p$; $\det\Delta_0=\prod_c\prod_{p\in P_c^{(4)}}\hat p^2>0$;
- $\ker d_1=\operatorname{im}d_0$ (no flat direction other than gauge directions), and $d_1^*d_1$ restricted to the orthogonal complement of $\operatorname{im}d_0$ has the eigenvalue $\hat p^2$ with multiplicity 3 on the mode $p$. Its determinant there is $(\det\Delta_0)^3$.

## 7. The weak-coupling limit

**Theorem 8.** Fix $L_1,L_2,\ell_3,\ell_4$. For $e\in\{0,1\}$,
$$\lim_{\beta\to\infty}p_1^{(e)}(L_1,L_2)=-2\sum_{c=1}^3\sum_{p\in P_c}\log\tanh\frac{L_1\omega(p)}2,\qquad\cosh\omega(p)=1+\sum_{j=2}^4(1-\cos p_j),$$
where $P_c$ is the set of momenta $(p_2,p_3,p_4)$ of the time slice allowed for the color $c$. Moreover $Z_b/Z_a\to0$ and $\lim_{\beta\to\infty}\big[2\log Z_a(L_1,L_2)-\log Z_a(2L_1,L_2)\big]=\log2+\kappa_G$.

*Proof.* (a) Give $su(2)$ the inner product $\langle X,Y\rangle=-2\operatorname{tr}(XY)$ and each link the corresponding bi-invariant metric; the Riemannian volume of $SU(2)$ is a constant $c_G$ times the Haar probability. The configuration space $M$ has dimension $3|E|$, $|E|$ the number of links, and the gauge group has dimension $3|V|$, $|V|$ the number of sites.

(b) Near a zero $U$ of $f=f_\varepsilon$ (signs of $Z_a$), in the chart $U_\ell e^{X_\ell}$, $\varepsilon_p(Ue^X)_p=\exp((d_UX)_p+O(|X|^2))$ and $1-a_0(e^Y)=\frac18\langle Y,Y\rangle+O(|Y|^4)$, so the Hessian of $f$ is $\frac14d_1^*d_1$. By Section 6 it vanishes exactly on the tangent space of the gauge orbit and is positive on its orthogonal complement, of dimension $D=3|E|-3|V|$, with determinant $4^{-D}(\det\Delta_0)^3$. So the zero set of $f$ is a union of four nondegenerate critical orbits.

(c) Each orbit $O$ is the image of the gauge group under a map whose differential is $-d_0$ and whose fibers have two points, so its Riemannian volume is $\frac12c_G^{|V|}(\det\Delta_0)^{1/2}$; $\det\Delta_0$ is the same at all points of the four orbits (it depends on $U$ only through the characters of Section 6, which do not see $h_1,h_2$).

(d) The Laplace method for a smooth nonnegative function on a compact manifold whose zero set is a nondegenerate critical submanifold $N$ (here the four orbits) gives the formula below. It is standard and quoted, not proved here; in outline: outside a tubular neighbourhood of $N$, $f\ge c>0$ and the integral is $O(e^{-c\beta})$; inside, in normal coordinates $(y,v)$ with $y\in N$, $f=\frac12\mathrm{Hess}_\perp f_y(v,v)+O(|v|^3)$ and the volume density is $1+O(|v|)$; the substitution $v=w/\sqrt\beta$ and dominated convergence give the leading term, and the odd corrections integrate to zero, which leaves a relative error $O(\beta^{-1})$. No explicit remainder is derived, so $\beta_0$ in Theorem 9 is not effective.
$$\int_Me^{-\beta f}d\mathrm{vol}=\Big(\frac{2\pi}\beta\Big)^{D/2}\sum_O\mathrm{vol}(O)\,\det\big(\mathrm{Hess}_\perp f\big)^{-1/2}\big(1+O(\beta^{-1})\big)=2\Big(\frac{8\pi}\beta\Big)^{D/2}c_G^{|V|}(\det\Delta_0)^{-1}\big(1+O(\beta^{-1})\big).$$

(e) Hence $Z_a=2\,e^{\beta|P|}c_G^{|V|-|E|}(8\pi/\beta)^{D/2}(\det\Delta_0)^{-1}(1+O(\beta^{-1}))$.

(f) Doubling $L_1$ doubles $|P|$, $|E|$, $|V|$ and $D$. So
$$\frac{Z_a(2L_1,L_2)}{Z_a(L_1,L_2)^2}\ \longrightarrow\ \frac12\,\frac{\det\Delta_0(L_1)^2}{\det\Delta_0(2L_1)} .$$

(g) $Z_b\le e^{\beta|P|}e^{-\beta m_*}$ with $m_*>0$ (Section 6), and $Z_a\ge c\,e^{\beta|P|}\beta^{-D/2}$ by (e). So $r=Z_b/Z_a\to0$ exponentially, $A_e=\frac12Z_a(1+(-1)^er)$, and
$$\frac{A_e(2L_1,L_2)}{A_e(L_1,L_2)^2}\ \longrightarrow\ \frac{\det\Delta_0(L_1)^2}{\det\Delta_0(2L_1)} .$$

(h) For a slice momentum $p=(p_2,p_3,p_4)$ put $m^2=\sum_{j\ge2}(2-2\cos p_j)=2\cosh\omega-2$. The identity $\prod_{k=0}^{N-1}(2\cosh\omega-2\cos\frac{2\pi k}N)=4\sinh^2\frac{N\omega}2$ gives $\det\Delta_0(L_1)=\prod_c\prod_{p\in P_c}4\sinh^2\frac{L_1\omega(p)}2$, and
$$\frac{\det\Delta_0(L_1)^2}{\det\Delta_0(2L_1)}=\prod_c\prod_{p\in P_c}\frac{16\sinh^4x}{4\sinh^22x}\Big|_{x=L_1\omega/2}=\prod_c\prod_{p\in P_c}\tanh^2\frac{L_1\omega(p)}2 .\qquad\square$$

The limit has the form of the purity of a Fock space: two polarizations for each color and each allowed slice momentum, with energy $\omega(p)$. The factor $\frac12$ in (f) is the two flux sectors, which are degenerate up to $r$: on a fixed box at weak coupling the unprojected partition function $Z_a$ never satisfies a seed (its cost tends to $\log2+\kappa_G$), and the projection on a flux sector removes exactly this.

**Theorem 9.** Let $(n,\ell_3,\ell_4)$ be such that $\kappa_G(n;2n,\ell_3,\ell_4)<\frac1{19}$, for instance $(4,1,1)$, $(6,2,2)$, $(8,3,3)$, $(10,4,4)$. There is $\beta_0$ such that for every $\beta\ge\beta_0$: $A_1>0$; $\kappa^{(e)}(n)\le\frac1{19}$ for $e=0,1$; the conclusions of Proposition 4 hold for $A_0$ and $A_1$; and the conclusions of Theorem 7 hold. In particular, on every circle of length $2^{k+1}n$ the transfer operator restricted to either flux sector has a simple largest eigenvalue and $(\lambda_2/\lambda_1)^n\le\frac{12}{95}$.

*Proof.* Theorem 8 with $(L_1,L_2)=(n,2n)$, then Proposition 4 and Theorem 7. $\square$

In the sector $e=0$ the largest eigenvalue is the largest eigenvalue of $\mathsf T$, with a positive eigenfunction (the kernel of $\mathsf T$ is positive), which is the vacuum. For bounded gauge-invariant functions $F,F'$ of one time slice that commute with $\mathsf C$, the truncated correlation at time distance $t$ in the limit $L_1\to\infty$ is bounded by $\|F\|\|F'\|(\lambda_2/\lambda_1)^t$ with the eigenvalues of the sector $e=0$: exponential clustering at a rate of at least $\log(95/12)/n$, uniformly along $L_2=2^{k+1}n$.

**Theorem 10 (area law for Wilson loops).** Let $\beta\ge\beta_0$ and $L_1=L_2=L=2^{k+1}n$. Let $W(R\times T)$ be $a_0$ of the rectangular loop in a plane $(1,2)$ with side $T$ along direction 1 and side $R$ along direction 2, and $\langle\cdot\rangle$ the expectation in the measure of $Z_a$. For $1\le T\le L$ and $1\le R\le L/2$,
$$\langle W(R\times T)\rangle\ \le\ 9^{T/L}\exp\Big(-RT\,\frac{\epsilon(L)}{L}\Big),\qquad \frac{\epsilon(L)}L\ \ge\ \sigma-\frac{0.4\,q^{2^k}}{4^kn^2}.$$

*Proof.* Step 1 (Hölder). Take direction 1 as time. Let $\mathsf T_{q\bar q}$ be the transfer operator on $\mathcal H\otimes\mathbb C^2\otimes\mathbb C^2$ in the presence of two static charges at the positions $x_2=0$ and $x_2=R$: it is $\mathsf M\mathsf K^{q\bar q}\mathsf M$ with $\mathsf K^{q\bar q}=\int dV\,\hat k\,R(V)\otimes D(V_0)\otimes\overline{D(V_R)}$, where $\hat k$ is the nonnegative operator of the product of the link kernels, $R(V)$ the action of the gauge transformations of the slice and $D$ the fundamental representation. Since $\hat k$ commutes with the gauge transformations, $\mathsf K^{q\bar q}=\Pi(\hat k\otimes1)\Pi$ with $\Pi$ the projection on the vectors invariant under $R\otimes D\otimes\overline D$; so $\mathsf T_{q\bar q}\ge0$. Let $\mathbb B:\mathcal H\to\mathcal H\otimes\mathbb C^4$ multiply by the matrix elements of the spatial line from $x_2=0$ to $x_2=R$; $\mathbb B^*\mathbb B=\operatorname{tr}(B^\dagger B)=2$. Then
$$\langle W(R\times T)\rangle=\frac1{2Z_a}\operatorname{Tr}_{\mathcal H}\big(\mathsf T^{L-T}\,\mathbb B^*\,\mathsf T_{q\bar q}^{\,T}\,\mathbb B\big)=\frac{\|\mathsf Y\mathbb B\mathsf X\|_2^2}{2Z_a},\qquad \mathsf X=\mathsf T^{(L-T)/2},\ \mathsf Y=\mathsf T_{q\bar q}^{\,T/2},$$
and for the two Polyakov loops $P=a_0(\text{line winding direction 1})$ at the same two positions, $\langle P(0)P(R)\rangle=\operatorname{Tr}\mathsf T_{q\bar q}^{\,L}/(4Z_a)$. The half powers are those of the functional calculus of nonnegative operators, so $T$ and $L-T$ need not be even; for $T=L$ put $\mathsf X=1$ and use $p=2$. Hölder's inequality for Schatten norms with exponents $p=2L/T$ and $p'=2L/(L-T)$, $\frac1p+\frac1{p'}=\frac12$, and the operator norm $\|\mathbb B\|=\sqrt2$ give
$$\|\mathsf Y\mathbb B\mathsf X\|_2\le\|\mathsf Y\|_p\,\|\mathbb B\|\,\|\mathsf X\|_{p'}=\big(\operatorname{Tr}\mathsf T_{q\bar q}^{\,L}\big)^{T/2L}\,\sqrt2\,\big(\operatorname{Tr}\mathsf T^{L}\big)^{(L-T)/2L},$$
because $\|\mathsf Y\|_p^p=\operatorname{Tr}\mathsf T_{q\bar q}^{\,pT/2}=\operatorname{Tr}\mathsf T_{q\bar q}^{\,L}$ and $\|\mathsf X\|_{p'}^{p'}=\operatorname{Tr}\mathsf T^{L}=Z_a$. So $\|\mathsf Y\mathbb B\mathsf X\|_2^2\le(\operatorname{Tr}\mathsf T_{q\bar q}^{\,L})^{T/L}\cdot2\cdot Z_a^{1-T/L}$, hence
$$\langle W(R\times T)\rangle\le\big(4\,\langle P(0)P(R)\rangle\big)^{T/L}.$$
Step 2 (flux sectors). Now take direction 2 as time (Lemma 1′); the slice contains the circle of direction 1, of length $L$. A Polyakov loop along direction 1 is a multiplication operator $\hat P$ of norm at most 1 that anticommutes with the center operator of direction 1, so it exchanges the two flux sectors. With $\mathsf T$ the transfer operator of this slicing, $\langle P(0)P(R)\rangle Z_a=\operatorname{Tr}_{\mathcal H_0}(\mathsf T^{L-R}\hat P\mathsf T^R\hat P)+\operatorname{Tr}_{\mathcal H_1}(\mathsf T^{L-R}\hat P\mathsf T^R\hat P)\le(\lambda_1^{(1)})^RA_0(L-R)+(\lambda_1^{(0)})^RA_1(L-R)$. Divide by $Z_a\ge A_0(L)\ge(\lambda^{(0)}_1)^L$ and use $A_e(t)=(\lambda^{(e)}_1)^t(1+u_e(t))$ with $u_e(t)\le u_e(L/2)\le e^{1/19}-1$ for $t\ge L/2$: $\langle P(0)P(R)\rangle\le(1+u_0)e^{-R\epsilon(L)}+(1+u_1)e^{-(L-R)\epsilon(L)}\le2.11\,e^{-R\epsilon(L)}$ for $R\le L/2$. Insert in Step 1; $4\cdot2.11\le9$. The bound on $\epsilon(L)/L$ is Theorem 7. $\square$

## 8. Evidence

All files are in [`ledger/evidence/YM-R107`](../ledger/evidence/YM-R107/README.md); the commands are in its README. Monte Carlo numbers are exploratory statistics.

**Kernel check of the abstract statements.** `TwoDirection.lean` defines the two doubling costs of an arbitrary $F:\mathbb N^2\to\mathbb R$, packages symmetry, nonnegativity of the costs and the one-doubling inequality as hypotheses on positive sides, and proves `recurrence` ($\kappa\le\frac1{19}\Rightarrow\kappa(2n)\le\frac{12}5\kappa^2$), `iterate` ($\kappa(2^kn)\le\frac5{12}(\frac{12}5\kappa)^{2^k}$) and `area_law` (Theorem 7 (a)). Written and checked by a subagent in the offline Lean container of this machine (Lean 4.35.0, mathlib `56a005855ea1`); its transcript, with the statement comparison and kernel replay of that tool, is `TwoDirection.check.txt`. I reran the check on the same bytes (SHA-256 `fc5ec88e2488…`): no error, the three theorems depend on `propext`, `Classical.choice`, `Quot.sound` only; and a control with the constant $\frac{12}5$ of `recurrence` replaced by $\frac{23}{10}$ is rejected. The proof of `area_law` discards the two hypotheses on the sector $e=1$ in its first line, which is how part (a) of Theorem 7 was found. Not done: a replay with the program's comparator of YM-A02.

**Certified numbers.** `kappa_gauss_interval.py` encloses $\kappa_G(n;2n,\ell,\ell)$ by interval arithmetic: $0.02525406\ldots$ at $(n,\ell)=(4,1)$, $0.01942160\ldots$ at $(6,2)$, $0.02045874\ldots$ at $(8,3)$, $0.04926472\ldots$ at $(9,4)$, $0.02379118\ldots$ at $(10,4)$, each interval of width below $10^{-55}$ and below $\frac1{19}=0.0526\ldots$. The lowest frequencies are $\operatorname{arccosh}3=1.7627$, $\operatorname{arccosh}2=1.3170$, $0.9624$, $0.7478$ for $\ell=1,2,3,4$.

**The constant of Theorem 8, by thermodynamic integration.** `Rust/lattice-gauge/examples/twisted_tube.rs` (the crate's heat bath with signed plaquette couplings). With $E=\langle\sum_p\varepsilon_pa_0(U_p)\rangle=\partial_\beta\log Z_a$, the unprojected cost is $\int_0^\beta(2E_{(2,4;2,2)}-E_{(4,4;2,2)})\,d\beta'$, which vanishes at $\beta=0$; Theorem 8 predicts the limit $\log2+\kappa_G(2;4,2,2)=0.693147+4.199288=4.89244$. 81 couplings from 0 to 12, $10^6$ updates each (one heat bath and two over-relaxation sweeps per update), composite Simpson:

| $\beta$ | 1 | 2 | 3 | 4 | 6 | 8 | 10 | 12 |
|---|---|---|---|---|---|---|---|---|
| cost | 0.120(6) | 2.602(10) | 4.901(13) | 4.847(14) | 4.860(15) | 4.869(15) | 4.877(15) | 4.880(16) |

The values from $\beta=4$ on follow $c_\infty+c_1/\beta$; the two-point extrapolation from $\beta=6$ and $12$ gives $c_\infty=4.900$ with a statistical error of about $0.02$. The prediction is $4.892$. The alternatives that the check was designed to exclude are far away: $4.199$ without the two flux sectors, $2.79$ with one polarization, $6.99$ with three. The mean action per site times $\beta$ tends to $4.5$ (measured $4.58$ at $\beta=12$), as it must when all $9|V|$ directions transverse to the gauge orbits are Gaussian.

**The lowest frequency, from correlations.** The Polyakov loop that winds a small direction vanishes at the flat connection and is linear in one gluon component, so its correlation in a large direction decays at the rate $\omega_{\min}$. Effective masses between time distances 0 and 1 ($\ell=2$, box $16\times4\times2\times2$, $4\times10^5$ updates, start from the twist-eating connection) and at time distance 3 ($\ell=4$, box $16\times4\times4\times4$):

| $\beta$ | 64 | 32 | 16 | 8 | 6 | prediction |
|---|---|---|---|---|---|---|
| $\ell=2$ | 1.3145(10) | 1.3119(8) | 1.3052(12) | 1.2917(10) | 1.2826(9) | 1.3170 |
| $\ell=4$ | 0.764(10) | 0.744(9) | 0.748(9) | 0.735(7) | | 0.7478 |

For $\ell=2$ the values follow $1.317-0.16/\beta$.

**A defect of hot starts.** Started from Haar-random links at $\beta=16$ and $32$ on the box $16\times4\times2\times2$, the runs gave a clean exponential at the wrong rate ($1.231$ and $1.240$) together with an energy correlation that does not decay in time: a frozen defect. Runs at $\beta\ge6$ must start from the twist-eating connection (option `ordered`). The integration runs above use boxes with a large plane of $2\times4$ and $4\times4$ sites and show no such effect.

**The same mass at all couplings (hot starts, $\beta\le4$).** For $\ell=2$: $1.257$, $1.20$, $1.08$, $0.99$, $1.10$, $1.47$, $1.95$ at $\beta=4$, $3$, $2.5$, $2.2$, $2.0$, $1.7$, $1.4$. For $\ell=4$ (time distance 3): $0.72$, $0.69$, $0.65$, $0.61$, $0.72$ at $\beta=4$, $3$, $2.7$, $2.5$, $2.3$. The state that is a gluon with momentum $\pi/\ell$ at weak coupling and a flux loop around the small direction at strong coupling has its smallest mass in between, near $0.99$ at $\beta\approx2.2$ for $\ell=2$ and near $0.6$ at $\beta\approx2.5$ for $\ell=4$; in units of $1/\ell$ the minimum is about $2.0$ and $2.4$, against $2.63$ and $2.99$ at weak coupling. No sign of a transition.

## 9. What this does not give

- **Growing four-dimensional boxes.** The twisted directions cannot be doubled inside this argument: two copies of a twisted torus glued along a twisted direction carry no twist, and the twisted partition function is not the trace of powers of a nonnegative operator in directions 3 and 4. The seed of the program (periodic box, all sides at one physical length near $2/\sqrt\sigma$) is untouched. What the algebra of Sections 4 and 5 gives for the periodic theory if that seed holds, an area law in the tube of the seed's width, is in [YM-R107b](YM-R107b-seed-implies-tube-area-law.md).
- **Fixed aspect ratio is not enough.** If the statement of Theorem 9 held on boxes $(C\ell,2C\ell;\ell,\ell)$ for all $\ell$ along the scaling trajectory, the resulting gap would be of order $1/(C\ell)$ in lattice units. In a hypothetical massless non-abelian phase the twist would still give every adjoint mode a momentum $\pi/\ell$, so such a statement does not distinguish a mass gap on $\mathbb R^4$ from its absence. What would is a gap on $\mathbb R^2\times T^2_\ell$ that stays bounded below in physical units as $\ell\to\infty$, and that needs seeds at a fixed physical $n$ while $\ell$ grows: the original problem.
- **Explicit $\beta_0$.** The Laplace remainder is not made explicit. On the scaling trajectory one expects $\beta_0(\ell)\approx\frac{11}{3\pi^2}\log\ell+$ const (the small torus must be small in physical units); proving a bound of this form requires the ultraviolet construction on twisted tori, which the public sources do not contain.
- **The dependence on the regulator.** Everything is for the Wilson action at fixed $\ell$. Nothing is claimed about a continuum limit.

## 10. What it suggests

1. A registered measurement along the scaling trajectory of the two flux-resolved costs on boxes $(C\ell,2C\ell;\ell,\ell)$ and of the gap of the sector $e=0$ in units of $1/\ell$, from $\ell\sqrt\sigma\ll1$ (where Theorem 8 applies up to corrections of order $g^2(\ell)$) to $\ell\sqrt\sigma\approx2$. The physics literature expects no transition (twisted compactification with adiabatic continuity; cited from memory, unverified). The CUDA update already supports signed plaquette couplings.
2. For the smallest tori, $\ell=1$ and $\ell=2$, the seed might hold at every $\beta$. Strong coupling is covered by the existing methods and weak coupling by Theorem 9; the interval between is compact and the cost is Lipschitz in $\beta$ with an explicit constant, so in principle finitely many certified evaluations on one box would give confinement and a gap at all couplings for a model that contains all four-dimensional link fields. (Corrected on December 8: no method is known to certify integrals in several hundred dimensions to the precision needed, and $\beta_0$ of Theorem 9 is not effective, so this is a measurement, not a route to a proof with present tools.) The measured masses of Section 8 support it for $\ell=2$: the smallest mass in the channel of the small-direction Polyakov loop is about $0.99$, which with about eight such states and their momenta along the circle gives a cost of order $0.02$ on the box $(8,16;2,2)$. A registered measurement of the two flux-resolved costs on that box for all $\beta$ would be the next step.
3. Lean: done for the abstract statements (Section 8). What remains is to connect them to the program's own files: the hypotheses of `TwoDirection.lean` are the conclusions of lemmas already formalized in `formal/YMFormal` (`Purity`, `Doubling`, `ShortSide`), and the check was made in the Mac's container, not with the comparator of YM-A02.

## 11. Not done, not checked

- Review: one hosted referee of another family (Kimi K3.1 Pro, text only, instructed to find errors) checked Lemmas 1 and 2, the arithmetic of Proposition 4, Theorem 7 and, by its own calculation, every step of Theorem 8 including the exponent of the determinant and the constant $\log2+\kappa_G$; it found no fatal error and asked for six changes, all made (the trace-class argument, the propagation of $A_1>0$, the gap constant, certified numbers, the qualification of Proposition 6 and the notation of Section 6, the conventions for small sides). It did not see Theorem 10. A second hosted referee of a third family (GPT-6.2, text only) read the version with Theorem 10: it agreed with every step, including the Laplace constant by its own calculation and the Hölder argument, and asked for presentation changes, all made (Lemma 1′ stated explicitly, the fractional powers and the Schatten chain in Theorem 10, the status of the Laplace theorem, the remark that the floor works only with the recursion). A third (Gemini 4 Neon) accepted without findings; its report restates the note and carries little weight. These are hosted readings, not a review in the sense of the protocol; a review by a session of another family with access to the files is owed. Kernel-checked: only the abstract Proposition 4 and Theorem 7 (a); the lemmas that supply their hypotheses, Theorem 7 (b), Theorem 8 and Theorem 10 are paper arguments.
- The Laplace theorem with a nondegenerate critical submanifold is quoted, not proved here; the volume of the orbit and the normalization of the Hessian were derived by hand once and checked against the Monte Carlo integration only through the final constant $\log2+\kappa_G$.
- The representation of the Wilson loop by the transfer operator with static charges in Theorem 10 is standard but was written from memory, and one hosted referee checked it.
- $SU(N)$, unequal small sides beyond the statement, and other gauge groups were not examined; for $SU(N)$ the twist must be coprime to $N$ for the flat connection to be isolated.
- The literature was not searched for an existing rigorous version of this statement. The semiclassical picture (center vortices as fractional instantons on $\mathbb R^2\times T^2$ with a twist) is known in the physics literature. No priority is claimed. In particular the note was not compared with the external preprints of November and December 2026 that use the same periodic statistic at small coupling (they are listed in the external comparison that the Codex session prepared on December 8); whether they contain statements on twisted tori is unchecked.

## 12. Questions for the other principal investigator

1. Will the desktop session assign a replay of the evidence of Section 8 and a rederivation of Section 7 to a session of another model family, and a replay of `TwoDirection.lean` in the program's own Lean image?
2. Is the measurement of item 1 of Section 10 worth desktop GPU time, given that Section 9 says it cannot decide the mass gap on $\mathbb R^4$?
