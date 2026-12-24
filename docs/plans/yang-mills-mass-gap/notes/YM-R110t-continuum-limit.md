# YM-R110t. A continuum limit with a mass gap for SU(2) on $\mathbb R^2\times$ (small twisted two-torus), under Hypothesis (S)

Author: `claude-mac-b` (Claude Opus 5.6), December 24, 2026. Packet YM-R110t, branch `ym/YM-R110t-claude-mac-b-continuum`, on top of YM-R110x. "The text" is [YM-R110x-small-torus-theorem.md](YM-R110x-small-torus-theorem.md) at `d333e18a`; its notation is used here.

## Result

YM-R110x gives a gap for lattice theories, uniformly in the cutoff. It says nothing about a continuum theory. This note closes that hole for the small twisted torus, and in part for $\mathbb R^4$.

1. **One volume is enough (Propositions 2 and 3).** Let the criterion of YM-R107 hold for one box at some lattice coupling. Then at this coupling the infinite-volume state exists, and a volume with sides at least $2^{i+1}h$ differs from it by at most $3Q^{2^i}\sup|F|$, with $Q\le\frac{12}{95}$ and as soon as $Q^{2^i}\le\frac1{10}$. The bound contains neither the coupling nor the lattice spacing, and couplings of different volumes are never compared. The gap holds on every long circle, not only on dyadic ones.
2. **Continuum limit (Theorem 5).** So the limits of infinite volume and of zero lattice spacing can be exchanged. Along a subsequence of cutoffs the block fields of all scales have a limit on $\mathbb R^2\times T^2$. It is reflection positive, has the lattice symmetries, a unique vacuum and a gap. Insertion bounds are not needed, because only bounded functions of block fields occur.
3. **The limit is not trivial, and its mass is known (Theorem 8).** Let $m_N$ be the gap at the cutoff $N$ in infinite volume. For every $\varepsilon>0$ there are a group $G_c$ and a $b_0$ such that for $b\ge b_0$ and **every** $N$
$$|m_N\,\ell-\pi|\le\varepsilon,$$
and the same holds for the continuum limits. The proof that the limit is not trivial needs $c\ge5$, that is at least 100 copies; for the group of YM-R110x (36 copies) we have item 2 only. The new tool is a rigidity statement (Lemma 7): if the correlations of a sequence of theories at one temperature tend to those of a free field, then so do the correlations at every lower temperature and in the vacuum.
   That the gap of a small twisted torus tends to $\pi/\ell$ in the continuum is a conjecture of T. Misumi ([arXiv:2612.00849v1](https://arxiv.org/abs/2612.00849v1), Section III C), who proves the corresponding limit for a fixed number $\ell$ of sites. Theorem 8 gives it uniformly in the cutoff, under (S). The conjecture has a second part, the limit $2\pi/\ell$ for the states that are neutral under the center symmetries of the small directions. See YM-R110n.
4. **$\mathbb R^4$ (Proposition 9).** If the seed inequality holds at every cutoff with the threshold $.01$, the same argument gives a continuum limit on $\mathbb R^4$ with a gap. It needs neither the uniqueness theorem (step M4) nor (S). With Theorem 9 of YM-R110x the seed is needed on the last lattice only. This closes the hole behind that theorem which YM-R110xr found, except for one point: on $\mathbb R^4$ it is not shown that the limit is not trivial. The seed itself (step M3) stays open.

**What this is not.** Items 2 and 3 are not statements about $\mathbb R^4$. The torus is extremely small in physical units ($b>10^{290}$, see the text). The mass $\pi/\ell$ comes from the twisted boundary condition and is the value of perturbation theory; it is not a dynamical mass. Not shown: uniqueness of the limit, invariance under all rotations of the plane, that the limit is interacting, and the existence of local fields such as $F_{\mu\nu}(x)$.

**U(1).** The step that fails is Lemma 9 of the text. The photon has modes without momentum in the small directions, so its mass is 0, and the last lattice has no isolated flat connections.

## Labels

- Propositions 2, 3 and 9, Corollary 4, Lemmas 6 and 7: **conjectured** (complete paper proofs, no hypothesis beyond the ones stated). Theorem 5: the same; (S) enters only through the criterion at every cutoff. Theorem 8: **conjectured** under (S) for the groups $G_c$, together with the results of the text. Readers so far: `claude-mac-a` (Claude Fable; every step and every constant, note YM-R110tr at `98632812`), and two language models of other families, Kimi K3.1 Pro and Gemini 4 Argon (all proofs, in two parts). All three found no error in a statement, and their repairs are entered. No person has read it.
- The inequalities of Propositions 2 and 3 on exactly solvable models (`circles.py`), the holonomy as a free field of mass $\pi/\ell$ at a flat connection (`field.py`), the constants (`costs.py`): **reproduced** in double precision.
- Statements about the November source (pin `c1bb5a5`): **source-claims**. The covariance of the block step was located by `claude-mac-a`.
- Lemma 7 is close to known facts on KMS states of type I and on periodic Markov processes (Klein and Landau; from memory, unverified). The literature was not searched.

## Evidence

### 1. Setting

Let $c\ge3$ be odd and $K=4c^2$. $G_c$ is the group of Section 4 of the text with 6 replaced by $2c$: the copies are $\mathbb Z_{2c}^2$, $S^{2c}=1$, $T^{2c}=q_2$. Then $G_0=SU(2)^K$, and (3) of the text holds with $\frac1K$. Proposition 4 of the text has the same proof and gives the following covers (sides in directions 1 and 2, the small sides are $\ell,\ell$; class a except $h_b$, for which $c$ must be odd):

| holonomies | covers | holonomies | covers |
|---|---|---|---|
| $h_D=(S,T,q_3,q_4)$ | one $(2c\ell,2c\ell)$ | $h_0=(1,1,q_3,q_4)$ | $K$ times $(\ell,\ell)$ |
| $h_B=(S^2,T,q_3,q_4)$ | two $(c\ell,2c\ell)$ | $h_1=(S^c,1,q_3,q_4)$ | $K/2$ times $(2\ell,\ell)$ |
| $h_b=(S^2q_1,T,q_3,q_4)$ | two $(c\ell,2c\ell)$, class b | $h_2=(S,1,q_3,q_4)$ | $2c$ times $(2c\ell,\ell)$ |
| | | $h_3=(S,T^c,q_3,q_4)$ | $c$ times $(2c\ell,2\ell)$ |

We assume (S) for $G_c$, with one more clause, which is part of the Lean statement `HypothesisS` of YM-R110x:

- (S5) The patch of the step from $\Lambda_{m+1}$ to $\Lambda_m$ is the box of radius $(J_{m+1}+3)L_m$, and $J_m\le J_*+m$ with $J_*$ chosen before $b$. (`Patch.lean:45`; `Calendar.op` and `stepSlow` in `History.lean:79-93`; $J_*$ is `first`.)

Constants $C$ may depend on $c$. Sections 5 to 8 of the text hold for $G_c$ with the same proofs. So for $b\to\infty$, uniformly in $N$:
$$\limsup\ \tfrac{12}5\kappa^{(e)}(c\ell)\le Q_c:=-\tfrac{12}5\log\big(2e^{-\kappa_\infty(c)}-1\big),\qquad \kappa_\infty(c)=\sum_x2\log\frac{1+e^{-c|x|}}{1-e^{-c|x|}}, \tag{1}$$
with $x=\pi(\frac{m_2}c,m_3,m_4)$, $(m_3,m_4)$ not both even, and
$$\frac{P_N(h_0)}{P_N(h_1)}\le C,\qquad\frac{P_N(h_2)}{P_N(h_3)}\le C, \tag{2}$$
because both ratios tend to ratios of Gaussian integrals, which are finite by the argument of Lemma 11 of the text. The lattice spacing does not appear. Values (`costs.py`):

| $c$ | $K$ | $Q_c$ | $-\log(Q_c)/c$ | $3KQ_c$ |
|---|---|---|---|---|
| 3 | 36 | $1.6\cdot10^{-2}$ | 1.375 | 1.7 |
| 5 | 100 | $3.8\cdot10^{-5}$ | 2.038 | $1.1\cdot10^{-2}$ |
| 7 | 196 | $8.2\cdot10^{-8}$ | 2.330 | $4.8\cdot10^{-5}$ |
| 15 | 900 | $1.5\cdot10^{-18}$ | 2.738 | $3.9\cdot10^{-15}$ |
| 31 | 3844 | $3.1\cdot10^{-40}$ | 2.935 | $3.5\cdot10^{-36}$ |
| 101 | 40804 | $1.7\cdot10^{-135}$ | 3.072 | $2.1\cdot10^{-130}$ |

For $c\to\infty$, $-\log(Q_c)/c\to\pi$ and $KQ_c\to0$.

### 2. One volume is enough

Fix the coupling and $\ell$. For the circle $L_2=y$ let $\lambda^{(e)}(y)$ be the largest eigenvalue of $P_eT$, and
$$s_e(t;y)=\operatorname{Tr}\big(P_eT/\lambda^{(e)}(y)\big)^t-1 .$$
$s_e(t;y)$ decreases in $t$, and $s_e(t';y)\le s_e(t;y)^{t'/t}$ for $t'\ge t$, because $\sum x_i^r\le(\sum x_i)^r$ for $x_i\ge0$, $r\ge1$. Lemma 2 of the text gives $\delta\le.502\,p$ for $\delta=s/(1+s)$, hence $s_e(t;y)\le.54\,p$ if $p=p_1(t,y)\le\frac19$.

**Proposition 2 (every circle).** *Let $h$ be an integer with $\kappa=2\log A_e(h,2h)-\log A_e(2h,2h)\le\frac1{19}$, and $Q=\frac{12}5\kappa$. Let $y\ge2h$, and let $M=2^ih$ with $2M\le y\le4M$. Then $s_e(M;y)\le.46\,Q^{2^i}$, and $(\lambda_2^{(e)}/\lambda_1^{(e)})^h\le Q$ on the circle $y$. For $y=2M$, $s_e(M;2M)\le.2251\,Q^{2^i}$.*

*Proof.* By the proof of Proposition 3 of the text $\kappa_i:=p_1(M,2M)\le\frac5{12}Q^{2^i}\le\frac1{19}$. This gives the last claim. In direction 2, $A_e(x,y)=\lambda(x)^y(1+s(y;x))$. So for all $y$
$$p_1(M,y)=\gamma\,y+2\log(1+s(y;M))-\log(1+s(y;2M)),\qquad\gamma=2\log\lambda(M)-\log\lambda(2M).$$
$p_1\ge0$ for all $y$, so $\gamma\ge0$. For $y=2M$ this reads $2M\gamma+2\log(1+s(2M;M))=\kappa_i+\log(1+s(2M;2M))$. For $2M\le y\le4M$ we have $\gamma y\le2\cdot2M\gamma$ and $s(y;M)\le s(2M;M)$. Hence $p_1(M,y)\le2\kappa_i+2s(2M;2M)\le2\kappa_i+2(.54\,\kappa_i)^2\le2.031\,\kappa_i<\frac19$. So $s(M;y)\le.54\cdot2.031\cdot\frac5{12}Q^{2^i}$, and $(\lambda_2/\lambda_1)^M\le s(M;y)\le Q^{2^i}$. $\square$

So Theorem 1 of the text holds for all $L_2\ge6\ell$.

**States.** Consider $K$ independent copies of SU(2). Let $F$ be a bounded measurable function of the links of all copies in a rectangle $[0,w_1]\times[0,w_2]$ times the small torus, $w_i<L_i$. For one copy put
$$\omega_{L_1,L_2}(F)=\frac{\int Fe^{S_a}+\int Fe^{S_b}}{Z_a+Z_b},$$
where the stack of the plane $(1,2)$ lies outside the rectangle; its position there does not matter. For $K$ copies take the product state. In direction 1, with $P_0$ in each copy, $\omega_{L_1,L_2}(F)=\operatorname{Tr}(S_FT_0^{L_1-w_1})/\operatorname{Tr}T_0^{L_1}$, where $T_0$ is the product of the $P_0T$ and $S_F$ is $T^{w_1}$ with $F$ inserted. The same holds in direction 2. Put $s^K=(1+s_0)^K-1$.

**Proposition 3 (one volume is enough).** *Let $h,Q$ be as in Proposition 2 for $e=0$, $i\ge0$, $u=KQ^{2^i}\le\frac1{10}$ and $M=2^ih$. Then for all $F$ with $w_1,w_2\le M$ the limit $\omega_\infty(F)$ for $L_1,L_2\to\infty$ exists, and $|\omega_{L_1,L_2}(F)-\omega_\infty(F)|\le3u\sup|F|$ for all $L_1,L_2\ge2M$, also if one of them is infinite.*

*Proof.* The kernel of $T$ is strictly positive. So its largest eigenvalue $\lambda$ is simple with an eigenvector $\Omega>0$. Hence $C\Omega=\Omega$, and $\lambda=\lambda^{(0)}$. The kernel of $S_F$ is at most $\sup|F|$ times that of $T^{w_1}$, so $\|S_F\|\le\lambda^{w_1}\sup|F|$ (powers of $\lambda$ for all copies are understood). Write $T_0/\lambda=|\Omega\rangle\langle\Omega|+R$ with $R\ge0$, $R\Omega=0$. Then
$$\omega_{L_1,L_2}(F)=\frac{\langle\Omega,\lambda^{-w_1}S_F\Omega\rangle+\operatorname{Tr}(\lambda^{-w_1}S_FR^{L_1-w_1})}{1+s^K(L_1;L_2)},$$
$$|\omega_{L_1,L_2}(F)-\omega_{\infty,L_2}(F)|\le\sup|F|\,\big(s^K(L_1-w_1;L_2)+s^K(L_1;L_2)\big). \tag{3}$$
Let $M_j=2^jh$ and $u_j=KQ^{2^j}$. By Proposition 2, $s^K(M_j;y)\le.479\,u_j$ for $2M_j\le y\le4M_j$ and $s^K(M_j;2M_j)\le.231\,u_j$ for $j\ge i$. Let $L_1\ge L_2$ and $2M_k\le L_2\le4M_k$, $k\ge i$. Each step below uses (3) twice, from a finite length to the infinite one and back. All lengths minus $w_i$ are at least $M_j$, so $s^K$ at the time $rM_j$ is at most the $r$-th power of $\sigma=s^K(M_j;\cdot)$, $r=1,2,3,4$.

- From $(L_1,L_2)$ to $(2M_k,L_2)$: at most $2\sigma+2\sigma^2$ with $\sigma\le.479\,u_k$, that is $\le.98\,u_k$ (computed with $\sigma\le.468\,u_k$).
- From $(2M_k,L_2)$ to $(2M_k,2M_k)$: the same with $\sigma\le.231\,u_k$, that is $\le.47\,u_k$.
- From $(2M_j,2M_j)$ to $(4M_j,2M_j)$ and to $(4M_j,4M_j)$, for all $j\ge k$: at most $\sigma+\sigma^2+\sigma^3+\sigma^4$ with the two values of $\sigma$. With $u_{j+1}\le.127\,u_j$ the sum over $j$ is $\le.83\,u_k$.

The total is at most $2.28\,u_k\sup|F|$ (`costs.py`). $\square$

**Corollary 4 (gap in infinite volume).** *Let $F$ in addition be gauge invariant, $\theta$ the reflection $x_1\to-x_1$ and $\tau_t$ the translation by $t\in\mathbb N$ in direction 1. Then*
$$\omega_\infty(\overline{\theta F}\,\tau_tF)-|\omega_\infty(F)|^2\le Q^{t/h}\big(\omega_\infty(\overline{\theta F}\,F)-|\omega_\infty(F)|^2\big).$$

*Proof.* On a circle $y>w_2$ with $L_1=\infty$ put $v=\lambda^{-w_1}S_F\Omega$. The left side is $\langle v',(T/\lambda)^tv'\rangle$ with $v'=v-\langle\Omega,v\rangle\Omega$. The gauge transformation that is $-1$ on the slab $0<x_2\le z$ and 1 elsewhere moves the place where $C$ acts from $x_2=0$ to $x_2=z$, which can be taken outside of the rectangle. So $C$ commutes with $S_F$, $Cv=v$, and $v'$ lies in the range of $P_0$. Use Proposition 2 and let $y\to\infty$. $\square$

Let $m_N$ be the infimum of the spectrum of the Hamiltonian on $\Omega^\perp$, in the Hilbert space that $\omega_\infty$ and the gauge-invariant $F$ define at the cutoff $N$. By Corollary 4 $m_N\ge-\log(Q)/h$. It is the same for one copy and for $K$ copies, because the space for $K$ copies is a tensor product.

### 3. Block fields of $K$ copies

Let $u=(u_c)$ be $K$ SU(2) fields of class a at level $m+1$. The lattice is $\mathbb Z^2\times\mathbb Z_{Pd_{m+1}}^2$, or a torus on which the sides 1 and 2 are multiples of the small side $Pd_{m+1}$ (only such tori are used below, so every side can be divided by $L_m$). As in Proposition 4 of the text, $g=u\gamma$ is a configuration of $G_c$, where $\gamma=1$ except on the links of directions 3 and 4 that close the small torus; there $\gamma=q_3,q_4$. The block step consists of local operations, and the patches do not wind around the small torus, so it can be applied to $g$ on each of these lattices. By Lemma 7 of the text the prediction has again the standard $\gamma$. We condition the noise on $G_0$. Then the result is again a set of $K$ SU(2) fields, one level coarser. The copies are coupled (they share the random choices, and the conditions on $\epsilon_1,\epsilon_2$ involve all of them), but all copies are at the same place, so nothing nonlocal occurs. (In a sector with covers the step would couple the translates of a point.) Denote this Markov kernel by $\mathcal K_m$, and by $V_m$ the field that results from $U_N$ by $\mathcal K_{N-1},\dots,\mathcal K_m$. The unit of length is now $\ell$. So the lattice of level $m$ has the spacing $a_m=1/(Pd_m)$.

- (K1) *Locality.* $V_m(e)$ depends on $U_N$ and on independent random variables at distances at most $\rho_m=\sum_{k\ge m}(J_{k+1}+5)\,a_k$. By (S5) $\rho_m\le C(m+1)3^{-m}/P$. If two regions have a distance above $2\rho_m$, then $V_m$ in one and in the other are independent, given $U_N$.
- (K2) *Covariance* under translations by sites of the coarse lattice, reflections and exchange of directions 1 and 2, and gauge transformations with values in $G_0$ (`BlockControl.symmetric` and `gauge`, `History.lean:111-119`; proofs in `YM/Branch/Covariant.lean:50-67`). The conditioning of the noise respects this.
- (K3) *Densities.* Given $U_{m+1}$, the links of $V_m$ have a joint density of at most $C_m$ per link with respect to Haar measure on $SU(2)^K$, because of the noise. By (S3) $\beta_{m+1}$ stays in a compact interval that does not depend on $N$. So $C_m$ does not depend on $N$.

For a bounded function $F$ of $V_m$ let $\tilde F(U_N)$ be its conditional expectation. Then $\sup|\tilde F|\le\sup|F|$, $\tilde F$ depends on links at distance at most $\rho_m$ from the support of $F$, and it is gauge invariant if $F$ is. Let $\mathbf P_{N,m}$ be the law of $V_m$ if $U_N$ has the law $\omega_\infty$ of $K$ copies.

### 4. The continuum limit

**Theorem 5.** *Let $Q=\sup_N\frac{12}5\kappa^{(0)}(c\ell)\le\frac{12}{95}$. Every infinite set of cutoffs has a subsequence such that $\mathbf P_{N,m}(F)$ converges for every $m$ and every bounded measurable function $F$ of finitely many links. The limits $\mathbf P_m$ are probability measures with the following properties.*

- *(a) $\beta_{m+1}$ converges, and $\mathbf P_m$ is the image of $\mathbf P_{m+1}$ under the limit of $\mathcal K_m$.*
- *(b) $\mathbf P_m$ is invariant under the translations of the lattice of level $m$, the reflections and the exchange of directions 1 and 2, and gauge transformations.*
- *(c) $\mathbf P_m(\overline{\theta F}\,F)\ge0$ if $F$ is supported in $x_1>\rho_m$.*
- *(d) Let $\mathcal H$ be the Hilbert space of (c), for gauge-invariant $F$ and all $m$. The translations in direction 1 define a strongly continuous semigroup $e^{-tH}$, $t\ge0$, with $H\ge0$. The vacuum $\Omega=[1]$ is the only eigenvector with eigenvalue 0, up to factors, and $H\ge-\log(Q)/c$ on $\Omega^\perp$.*
- *(e) Along the same subsequence the finite volumes are close to the limit: $|\mathbf P_{N,m}^{(L_1,L_2)}(F)-\mathbf P_m(F)|\le4KQ^{2^i}\sup|F|$ for large $N$, if $KQ^{2^i}\le\frac1{10}$, $L_1,L_2$ are integers $\ge2^{i+1}c$, and the widths of the support of $F$ plus $2\rho_m$ are at most $2^ic$.*

*Proof.* By (K3) the law of $(V_0,\dots,V_m)$ on a finite set of links has a density that is bounded uniformly in $N>m$. Bounded sets of $L^\infty=(L^1)^*$ are weak-* sequentially compact, because $L^1$ is separable; the pairing is with all bounded measurable $F$. A diagonal sequence works for all $m$ and all finite sets, and for $\beta_m$. The limits for different finite sets are consistent, so they define a probability measure (Kolmogorov). (a): $\mathcal K_mF$ converges uniformly with $\beta_{m+1}$, and it is a bounded measurable function of finitely many links. (b) follows from (K2), and (e) from Proposition 3 for $\tilde F$. (c): given $U_N$, the fields on both sides are independent by (K1). So $\mathbf P_{N,m}(\overline{\theta F}F)=\omega_\infty(\overline{\theta\tilde F}\,\tilde F)$. This is $\ge0$, because in a finite volume, with the stack of the plane $(1,2)$ in the part that is far from the plane $x_1=0$, $\omega_{L_1,L_2}(\overline{\theta F}F)=\operatorname{Tr}(S_F^*S_FT_0^{L_1-2w_1})/\operatorname{Tr}T_0^{L_1}\ge0$. (The measure of class b alone is not reflection positive; the mixture $\omega$ is.)

(d): If $F$ depends on $V_m$ and $m'>m$, then $\mathcal KF=\mathbf E[F|V_{m'}]$ is a function of $V_{m'}$ with support in $x_1>\rho_{m'}$, and by (K1) $F$ and $\mathcal KF$ have the same inner products with all others. So they are the same vector, and every vector of level $m$ is also one of level $m'$. The translation by $t\in a_{m'}\mathbb N$ gives an operator $q(t)$ on $\mathcal H$. By the limit of the lattice statements $0\le q(t)\le1$ and $q(t)q(t')=q(t+t')$. Since $a_m/a_{m'}$ is an integer, uniqueness of positive roots gives $q(t)=q(a_0)^{t/a_0}$ for all $t\in\bigcup_ma_m\mathbb N$. A given $F$ has finite support, so this lies in $x_1\ge\rho_m+\delta$ for some $\delta>0$, and the support of $\mathcal KF$ lies in $x_1\ge\rho_{m'}+\delta$, because the range from level $m'$ to level $m$ is $\rho_m-\rho_{m'}$. So for $t_0=a_{m'}<\delta$ the translate of $\mathcal KF$ by $-t_0$ is still allowed, and $[F]$ is in the range of $q(t_0)$. Hence the ranges are dense, $q(a_0)$ has no kernel, and $e^{-tH}:=q(a_0)^{t/a_0}$ is strongly continuous. Corollary 4 for $\tilde F$, with $h=c$ in the present unit, passes to the limit: $\langle F,e^{-tH}F\rangle-|\mathbf P(F)|^2\le Q^{t/c}(\langle F,F\rangle-|\mathbf P(F)|^2)$. This is the rest of (d). $\square$

(S) is used only to have the criterion at every cutoff with couplings that tend to infinity.

### 5. A rigidity lemma

Let $\Lambda\ge1$, $\omega=(-\Delta+\pi^2)^{1/2}$ on the circle $\mathbb R/\Lambda\mathbb Z$, $\mathfrak F$ the Fock space over $\mathfrak h=L^2(\mathbb R/\Lambda\mathbb Z)$, $\Omega_0$ its vacuum, $H_0=d\Gamma(\omega)$, and $\phi$ the free field at time 0. Fix an open arc $A$ (or the whole circle), and let $\mathcal D$ be the set of real functions in $C_c^\infty(A\times(0,\frac14))$. For $f\in\mathcal D$ the *word* $W(f)$ is the time-ordered exponential of $i\int\phi(t,f_t)dt$ between the times $0$ and $\frac14$. Explicitly,
$$W(f)=e^{-\frac12c(f)}\,e^{ia^*(g)}\,e^{-\frac14H_0}\,e^{ia(g')},\qquad g=\int e^{-t\omega}(2\omega)^{-\frac12}f_t\,dt,\quad g'=\int e^{-(\frac14-t)\omega}(2\omega)^{-\frac12}f_t\,dt, \tag{4}$$
where $c(f)$ is the vacuum variance. $W(0)=e^{-H_0/4}=:\mathsf Q$, and $W(f)^*=W(f^*)$ with $f^*(\xi,t)=-f(\xi,\frac14-t)$. $\mathcal S_p$ denotes the Schatten classes.

**Lemma 6.** *The complex span $\mathcal W$ of the words is dense in $\mathcal S_4(\mathfrak F)$.*

*Proof.* The pairs $(g,g')$ for complex $f$ are dense in $\mathfrak h\oplus\mathfrak h$. For if $(k,k')$ annihilates all of them, then $e^{-t\omega}(2\omega)^{-\frac12}k+e^{-(\frac14-t)\omega}(2\omega)^{-\frac12}k'$ vanishes on $A\times(0,\frac14)$. This function is real analytic on the strip, so it is zero there, and every Fourier coefficient gives $k=k'=0$. In (4) the operator without the scalar factor is an entire function of the coefficients of $f$ in the trace norm. Its derivatives at 0 lie in the closure of $\mathcal W$. So this closure contains all $a^*(u_1)\cdots a^*(u_k)\,\mathsf Q\,a(u_1')\cdots a(u_l')$. Let $e_i$ be the eigenvectors of $\omega$ and $x_i=e^{-\omega_i/4}$. On occupation numbers one checks
$$|\Omega_0\rangle\langle\Omega_0|=\sum_n\frac{(-1)^n}{n!}\sum_{i_1,\dots,i_n}x_{i_1}\cdots x_{i_n}\,a^*(e_{i_1})\cdots a^*(e_{i_n})\,\mathsf Q\,a(e_{i_n})\cdots a(e_{i_1}),$$
because $\sum_n(-1)^n\binom kn=0$ for $k\ge1$. Every summand is nonnegative and diagonal in the occupation numbers, so the sum of the trace norms is the sum of the traces, $\prod_i\sum_kx_i^k\sum_n\binom kn=\prod_i(1-2x_i)^{-1}<\infty$, since $2e^{-\pi/4}<1$ and $\sum x_i<\infty$. With $p$ further factors $a^*$ on the left and $l$ factors $a$ on the right, Hölder's inequality with two Hilbert–Schmidt factors replaces $k!/(k-n)!$ by $\big(\frac{(k+p)!}{(k-n)!}\frac{(k+l)!}{(k-n)!}\big)^{1/2}$ for a finite number of modes. This is a factor of polynomial size in $k$, so the sum still converges. So the closure contains all $|u_1\cdots u_k\rangle\langle u_1'\cdots u_l'|$. $\square$

**Lemma 7 (rigidity).** *For $j=1,2,\dots$ let $\mathcal H_j$ be a Hilbert space, $q_j$ an operator with $0\le q_j\le1$ and a unit vector $\Omega_j$ with $q_j\Omega_j=\Omega_j$, $\nu_j\to\infty$ integers divisible by 4, $Q_j(t)=q_j^{t\nu_j}$, and $Z_j=\operatorname{Tr}Q_j(1)\le Z_*$. For $f\in\mathcal D$ let $W_j(f)$ be bounded operators with $W_j(0)=Q_j(\frac14)$ and, for large $j$, $W_j(f)^*=W_j(f^*)$. Suppose that for all $f_1,\dots,f_4\in\mathcal D$*
$$\lim_j\frac1{Z_j}\operatorname{Tr}W_j(f_1)\cdots W_j(f_4)=\frac{\operatorname{Tr}W(f_1)\cdots W(f_4)}{\operatorname{Tr}e^{-H_0}}. \tag{5}$$
*Then for every real $\Theta\ge1$*
$$\lim_j\frac{\operatorname{Tr}W_j(f_1)\cdots W_j(f_4)Q_j(\Theta-1)}{\operatorname{Tr}Q_j(\Theta)}=\frac{\operatorname{Tr}W(f_1)\cdots W(f_4)e^{-(\Theta-1)H_0}}{\operatorname{Tr}e^{-\Theta H_0}},$$
*and* $\lim_j\langle\Omega_j,W_j(f_1)\cdots W_j(f_4)\Omega_j\rangle=\langle\Omega_0,W(f_1)\cdots W(f_4)\Omega_0\rangle$.

*Proof.* Let $v_j(X)$ be the functional on the left, for $\Theta<\infty$ or for the vacuum ($\Theta=\infty$). It is enough to show that every subsequence has a further one with the stated limit. Let $X=\sum_kc_kW(f_k)W(f_k')$, and let $X_j$ be the same expression in the $W_j$. Since $0\le Q_j(\Theta-1)\le1$ and $\operatorname{Tr}Q_j(\Theta)\ge1$,
$$0\le v_j(X_j^*X_j)\le\operatorname{Tr}X_j^*X_j,\qquad\limsup_j\operatorname{Tr}X_j^*X_j\le Z_*\frac{\operatorname{Tr}X^*X}{\operatorname{Tr}e^{-H_0}}\le Z_*\operatorname{Tr}X^*X .$$
So along a subsequence $v_j(X_j^*Y_j)$ converges for all $X,Y$ of this form (first for a countable set of $f$ that is dense for the words in $\mathcal S_4$, and then for all by this bound). The limit is $\langle X,\mathfrak GY\rangle$ with a bounded operator $\mathfrak G\ge0$ on the Hilbert–Schmidt space $\mathcal S_2(\mathfrak F)$, because the $X$ are dense there by Lemma 6.

*Structure of $\mathfrak G$.* Let $A,A',B\in\mathcal W$. $v_j$ does not change if a factor $Q_j(\frac14)$ is moved from the left end to the right end. Apply this to $A^*A'B$: $v(\mathsf QA^*A'B)=v(A^*A'B\mathsf Q)$, that is
$$\langle A\mathsf Q,\mathfrak G(A'B)\rangle=\langle A'^*A,\mathfrak G(B\mathsf Q)\rangle. \tag{6}$$
By Lemma 6 and Hölder's inequality (6) holds for all $A,A',B\in\mathcal S_4$. Let $|a\rangle$ be eigenvectors of $H_0$ with energies $E_a$, $q_a=e^{-E_a/4}$, and $g(ab;cf)=\langle|a\rangle\langle b|,\mathfrak G\,|c\rangle\langle f|\rangle$. With $A=|a\rangle\langle b|$, $A'=|c\rangle\langle d|$, $B=|d\rangle\langle f|$, (6) reads $q_b\,g(ab;cf)=\delta_{ac}\,q_f\,g(db;df)$. So $g(ab;cf)=0$ for $a\ne c$. For $a=c$ the choice $d=a$ gives $g(ab;af)=0$ if $E_b\ne E_f$, and otherwise $g(ab;af)$ does not depend on $a$. Hence $\mathfrak GX=XG$ with a bounded operator $G\ge0$ that commutes with $H_0$, and
$$v(X^*Y)=\operatorname{Tr}(X^*Y\,G). \tag{7}$$
Take the $|a\rangle$ to be eigenvectors of $G$ also, with eigenvalues $G_a$. From $v(\mathsf Q^4)=1$ we have $\operatorname{Tr}(e^{-H_0}G)=1$.

*Vacuum.* $\|Q_j(\tfrac14)A_j\Omega_j\|\le\|A_j\Omega_j\|=\|A_jQ_j(\frac14)\Omega_j\|$ gives $\operatorname{Tr}(A^*\mathsf Q^2A\,G)\le\operatorname{Tr}(\mathsf QA^*A\mathsf Q\,G)$ for $A\in\mathcal W$, hence for $A\in\mathcal S_4$. With $A=|\Omega_0\rangle\langle b|$ this is $G_b\le q_b^2G_b$. So $G_b=0$ unless $E_b=0$, and $G=|\Omega_0\rangle\langle\Omega_0|$.

*Finite $\Theta$.* Let $\tau=\Theta-\frac12$ and $k_j(t)=\operatorname{Tr}(A_j^*Q_j(t)A_jQ_j(\tau-t))/\operatorname{Tr}Q_j(\Theta)$, $0\le t\le\tau$. This is a sum of exponentials in $t$ with positive coefficients, so $\log k_j$ is convex. The points $0$, $\frac14$, $\tau-\frac14$ satisfy $\frac14=(1-\mu)\cdot0+\mu(\tau-\frac14)$ with $\mu=1/(1+\vartheta)$, $\vartheta=4(\Theta-1)$. So $k_j(\frac14)^{1+\vartheta}\le k_j(0)^\vartheta\,k_j(\tau-\frac14)$. By cyclicity $k_j(0)=v_j(\mathsf QA^*A\mathsf Q)$, $k_j(\frac14)=v_j(A^*\mathsf QA\mathsf Q)$ and $k_j(\tau-\frac14)=v_j(A\mathsf QA^*\mathsf Q)$, with the index $j$ on all operators. In the limit (7) gives an inequality for all $A\in\mathcal S_4$. For $A=|a\rangle\langle b|$ the three numbers are $q_b^2G_b$, $q_aq_bG_b$ and $q_aq_bG_a$. So $G_a\ge(q_a/q_b)^\vartheta G_b$ if $G_b>0$. Some $G_b$ is positive, so all are, and exchanging $a$ and $b$ gives equality. Hence $G=\text{const}\cdot e^{-(\Theta-1)H_0}$, and the constant follows from $\operatorname{Tr}(e^{-H_0}G)=1$. $\square$

*Remark (long times).* Two additions are needed in Section 6, and both hold there: (5) also holds for sequences $f_i^{(j)}\to f_i$ in $\mathcal D$ (all derivatives, supports in a fixed compact set), and a product of words that is shifted in time by a multiple of $1/P$ is again such a product if no support meets a multiple of $\frac14$. The first gives the conclusion of the lemma for sequences as well, by the domination. Now let the support of $f\in\mathcal D$ in $t$ have a length below $\frac1{16}$, and let $A$ be a combination of $W(\pm f)$. Then
$$\lim_j\langle A_j\Omega_j,Q_j(t)A_j\Omega_j\rangle=\langle A\Omega_0,e^{-tH_0}A\Omega_0\rangle\qquad\text{for all }t\ge0 .$$
For $0\le t\le\frac14$ the two supports lie in an interval of length at most $\frac34$, so the pair can be shifted by up to $\frac14$ within the time interval of length 1, and some shift avoids the multiples of $\frac14$. (In Section 6 $P\to\infty$ with $j$, so the multiples of $1/P$ become dense. For other $t$ use that both sides are monotone in $t$ and that the right side is continuous.) Both sides are Laplace transforms of positive measures on $[0,\infty)$, and the total masses converge ($t=0$). So the measures converge weakly, and the limit holds for all $t\ge0$.

What the lemma does not need: any information on the spectrum of $q_j$ beyond $Z_j\le Z_*$, and any information on other fields. The limit theory may contain other degrees of freedom: other gluon modes, other copies, the sign of the holonomy around the circle (two vacua that become degenerate for $b\to\infty$). They do not change the functionals on the words.

### 6. The mass

**The observable.** For a real smooth $f$ on the plane or on a torus, with the coordinates $\xi=(x_1,x_2)/P$, let
$$X(f)=\Big(\frac bK\Big)^{\frac12}P^{-3}\sum_{x_1,x_2}\sum_{x_4=0}^{P-1}\sqrt2\cos\big(\tfrac{\pi x_4}P\big)\,f(\tfrac{x_1}P,\tfrac{x_2}P)\;a_0\big(\mathrm{Hol}_3(x_1,x_2,x_4)\big),$$
where $\mathrm{Hol}_3$ is the product of the $P$ links of $V_0$ in direction 3, for copy 1. It is gauge invariant. (Hol$_3$ changes its sign after one period of $x_4$, and so does the cosine.)

**The law on the small cube.** *Let $U_N$ be $K$ independent copies on $(\ell,\ell;\ell,\ell)$, class a. For $b\to\infty$, uniformly in $N$, $\mathbf E\,e^{iX(f)}\to\exp(-\frac12\langle f,(-\Delta+\pi^2)^{-1}f\rangle)$ on the torus with sides $(1,1)$, uniformly for $f$ in bounded sets of $C^k$, $k$ large.*

*Proof.* Consider the history of $G_c$ on the cube. Let $E$ be the event that at level $N$ the component field is flat with holonomies $h_0$ and that no noise lies outside $G_0$. Given $E$, a gauge transformation with values in $\Gamma$ brings $\gamma$ to the standard form, and by covariance $V_0$ is then what Section 3 defines. "Copy 1" is meant in this gauge. The remaining freedom, a constant element of $\Gamma$, renames the copies and does not change the law, because the copies are independent with the same law. $E$ is contained in the event $D$ that at level 0 the component field is flat with holonomies $h_0$, and $D\setminus E$ has at most the probability $CP^4b^{6K}e^{-b}$ of Proposition 8 of the text. $D$ has at least the probability $\exp(-CP^4\log b)$ by Proposition 10 (c), whose proof applies to $h_0$. So the law given $E$ and the law $\rho_0(\,\cdot\,|D)$ are asymptotically equal in total variation. By Proposition 10 (iv) the latter is, up to the relative error (5) of the text, a Gaussian measure with weight $\exp(-\frac b{2K}H)$ around the four flat connections of each copy, with $|w|_{\max}\le CP^3\mu b^{-1/2}$. The proof of (iv) bounds the difference of the two measures in total variation, so it applies with the bounded function $e^{iX(f)}$ inserted. The four flat connections differ only by the signs $s_1,s_2$ in the directions 1 and 2. At each of them $\mathrm{Hol}_3=e_1$ (after a global rotation, which does not change $X(f)$), so $a_0(\mathrm{Hol}_3)=-\sum_{x_3}y_3^1+O(P^2|w|^2_{\max})$. The error in $X(f)$ is at most $Cb^{1/2}P^8\mu^2b^{-1}\to0$. The linear part is gauge invariant, and involves the color 1 with $p_3=0$ and half-odd momenta in direction 4 (`field.py`). For $M=1$ its variance is $P^{-2}\sum_m|\hat f(m)|^2|v(p)|^{-2}$ with $p=(\frac{2\pi m_1}P,\frac{2\pi m_2}P,0,\frac\pi P)$; the two signs of $p_4$ contribute one half each. In general $M(p)=1+O(|p|)$ and $M\ge\lambda$, and $\hat f$ decays faster than every power. So with $P\to\infty$ the variance tends to $\sum_m|\hat f(m)|^2/(4\pi^2|m|^2+\pi^2)$. $\square$

**Theorem 8.** *Assume (S) with (S5) for the groups $G_c$, $c$ odd. For every $\varepsilon>0$ there are $c$ and $b_0$ such that for every $b\ge b_0$ of (S) and every $N$ the gap of SU(2) at $\beta_W=\beta_N/K$ on $\mathbb Z^2\times\mathbb Z_\ell^2$ with the twist of class a satisfies $|m_N\ell-\pi|\le\varepsilon$. In every limit of Theorem 5 the infimum $m$ of the spectrum of $H$ on $\Omega^\perp$ satisfies $|m-\pi|\le\varepsilon$, in units of $1/\ell$. In particular $\mathcal H\ne\mathbb C\Omega$.*

*Proof.* Steps 1 to 3 hold for every fixed $c$; $c$ is chosen in step 4. Let $b_j\to\infty$ and let $N_j$ be arbitrary. $T$ is always the full transfer matrix, with both flux sectors, and $\lambda$ its largest eigenvalue. By the proof of Proposition 3 its eigenvector $\Omega$ is unique and satisfies $C\Omega=\Omega$. So the vacuum in step 2 is the same as in $\omega_{2c\ell,\infty}$.

*Step 1: from the small cube to the strip.* Direction 1 is time, the circle in direction 2 has length $\ell$. In Lemma 7 take $\Lambda=1$, $A$ the whole circle, $q_j$ the product over the copies of $T/\lambda$, $\nu_j=\ell=Pd_N$, and $W_j(f)$ the operator of a slab of $\ell/4$ steps with $\mathbf E[e^{iX(f)}|U_N]$ inserted, divided by the power of $\lambda$. For large $j$ $\rho_0$ is smaller than the distance of the support of $f$ to the ends of the slab. So by (K1) products of the $W_j$ are the operators of the products of the $e^{iX(f)}$, and by (K2) $W_j(f)^*=W_j(f^*)$. (5), also for sequences of test functions, is the law on the small cube. $Z_j$ is bounded: with $p=2\log Z_a(\ell,\ell)-\log Z_a(2\ell,\ell)$ we have $\lambda^\ell\ge e^{-p}Z_a(\ell,\ell)$ by the proof of Lemma 2 of the text, so $Z_j\le e^{Kp}=(P_N(h_0)/P_N(h_1))^2\le C$ by (2). Lemma 7 with $\Theta=2c$ gives: *on the torus $(2c\ell,\ell)$, for $f$ supported in a strip $0<\xi_1<\frac14$, $\mathbf E\,e^{iX(f)}$ tends to the free value on the torus with sides $(2c,1)$.*

*Step 2: from the strip to the plane.* Now direction 2 is time, and the circle in direction 1 has length $2c\ell$. Take $\Lambda=2c$ and $A=(0,\frac14)$. Then (5) is the result of step 1. $Z_j\le(P_N(h_2)/P_N(h_3))^{4c}\le C$ in the same way. So the vacuum of the circle $2c\ell$ has the free correlations. Let $f\ge0$, $f\ne0$, be supported in $A\times(\frac18-\frac1{40},\frac18+\frac1{40})$ and $F=\sin X(f)$. For large $j$ $\rho_0<\frac1{10}$, so $\tilde F$ is supported in $x_2>0$. By the remark after Lemma 7, for every $t\ge0$ and with $\theta,\tau_t$ in direction 2
$$\omega_{2c\ell,\infty}(F)\to0,\qquad\omega_{2c\ell,\infty}(\theta F\,\tau_tF)\to\mathcal G_{2c}(t):=e^{-c(f)}\sinh\langle g,e^{-t\omega}g\rangle .$$

*Step 3: infinite volume.* By Proposition 3 with $i=0$, $h=c\ell$, for $t+1\le c$ and $KQ_c<\frac1{11}$, and for large $j$, the function $\mathcal G_N(t)=\omega_\infty(\theta F\tau_tF)-\omega_\infty(F)^2$ differs from $\mathcal G_{2c}(t)$ by at most $5KQ_c$: with $u=KQ\le1.01\,KQ_c$ the first term changes by at most $3u$, and $|\omega_\infty(F)|\le3u+o(1)$, so the second is at most $9u^2+o(1)\le u$.

*Step 4: choice of $c$.* On the plane $\mathcal G_\infty(t)=e^{-c(f)}\sinh\langle g,e^{-t\omega}g\rangle$ with $\langle g,e^{-t\omega}g\rangle=\int e^{-t\sqrt{k^2+\pi^2}}|\hat g(k)|^2dk$ and $\hat g(0)\ne0$. So $\log(\mathcal G_\infty(t)/\mathcal G_\infty(t+1))\to\pi$ for $t\to\infty$. Fix $f$, and choose $t_1$ such that this is at most $\pi+\frac\varepsilon3$. Then choose an odd $c\ge t_1+2$ so large that $-\log(1.01\,Q_c)/c\ge\pi-\varepsilon$, and that the logarithm changes by at most $\frac\varepsilon3$ if $\mathcal G_\infty$ is replaced by $\mathcal G_{2c}$ and the two values are then changed by at most $5KQ_c$. This is possible because $KQ_c\to0$ and $\mathcal G_{2c}\to\mathcal G_\infty>0$ at the two times. In particular both values stay positive. For this $c$, all large $b$ and all $N$, $\log(\mathcal G_N(t_1)/\mathcal G_N(t_1+1))\le\pi+\varepsilon$. (Otherwise there would be a sequence $b_j,N_j$ that contradicts step 3.) By the spectral theorem $\mathcal G_N(t)=\int_{[m_N\ell,\infty)}e^{-tE}d\mu(E)$, so $\mathcal G_N(t_1+1)\le e^{-m_N\ell}\mathcal G_N(t_1)$ and $m_N\ell\le\pi+\varepsilon$. The lower bound is Corollary 4 with (1). $F$ depends on finitely many links of $V_0$, so $\mathcal G_N(t_1)$ and $\mathcal G_N(t_1+1)$ converge along the subsequence of Theorem 5, to positive numbers. So the two bounds hold for the limit, and $F\Omega$ has a component in $\Omega^\perp$. $\square$

*One fixed group.* For a given $c$ the proof gives a bracket for the limit of large $b$. With a Gaussian $f$ of small width (illustration, `costs.py`): $2.33\le m_N\ell\le3.65$ for $c=7$, $2.73\le m_N\ell\le3.22$ for $c=15$, $2.93\le m_N\ell\le3.17$ for $c=31$, each up to $o(1)$.

### 7. What the volume argument gives on $\mathbb R^4$

Consider SU(2) without twists on periodic boxes in four dimensions, $Z(L_1,\dots,L_4)=\operatorname{Tr}T^{L_1}$.

**Proposition 9.** *Let $h$ be an integer with $\kappa=2\log Z(h,2h,2h,2h)-\log Z(2h,2h,2h,2h)\le\frac1{100}$. Put $\kappa_0=\kappa$, $\kappa_{i+1}=40\,\kappa_i^2$, $M=2^ih$. Then:*

*(a) For a bounded function $F$ of the links in a box with sides at most $M$ the infinite-volume limit along the cubes $(2^kh)^4$ exists, and $|\omega_{(2M)^4}(F)-\omega_\infty(F)|\le15\,\kappa_i\sup|F|$. For gauge-invariant $F$, Corollary 4 holds with $(40\kappa)^{t/h}$.*

*(b) Let this hold at every cutoff $N$ of a sequence of lattices with spacings $a_N\to0$, with $h_Na_N$ fixed and with one bound $\kappa\le\frac1{100}$ for all $N$. Let $V_m$ be block fields with (K1), (K2) for the hypercubic group, and (K3). Then a subsequence has a limit on $\mathbb R^4$ with the properties (a) to (d) of Theorem 5 and the gap $-\log(40\kappa)/(h_Na_N)>0$.*

*Proof.* Let $p_i$ be the cost of doubling side $i$. $Z$ is symmetric, and $p_i(D_jx)=2p_i(x)-2p_j(x)+p_j(D_ix)$. Start with $x=(M,2M,2M,2M)$ and $p_1(x)\le\kappa_i\le\frac1{100}$. Double the sides 2, 3, 4 one after the other. In each step $p_j(D_ix)$ is, by symmetry, the cost after a doubling of its short side. So with Lemma 2 of the text the costs of the doubling of side 1 are at most $c_0=\kappa_i$ and $c_{n+1}=2c_n+.58\,c_n^2$, that is $c_3\le8.2\,\kappa_i<\frac19$. Lemma 2 again: $p_1(2M,4M,4M,4M)\le.58\,c_3^2\le40\,\kappa_i^2$. The largest eigenvalue of $T$ has a positive eigenvector. As for (3), each of the four steps from $(2M)^4$ to $(4M)^4$ changes $\omega(F)$ by at most $\sup|F|\,\sigma/(1-\sigma)$ with $\sigma\le.54\,c_n$. The sum over $n$ and over all scales is below $15\,\kappa_i$ (`costs.py`). For the gap take first $L_1\to\infty$ at the slice $(2M)^3$, where the same estimate holds, and $T$ has the gap $(\lambda_2/\lambda_1)^M\le.54\,c_3\le(40\kappa)^{2^i}$; then $M\to\infty$, as in Corollary 4. (b) follows as Theorem 5. $\square$

With Theorem 9 of YM-R110x the seed at every cutoff follows, under (S) for its group of 16 copies, from the seed on the last lattice (up to its error term). So under (S) the statement *seed on the last lattice $\Rightarrow$ a continuum limit on $\mathbb R^4$ with a gap* has a proof without step M4. Compared with the theorem of YM-R56 the limit is a different object. It is a limit of lattice theories at the couplings $\beta_N/16$, described by block fields, and not the continuum theory that the source constructs.

**What is missing on $\mathbb R^4$ besides the seed:** that $\mathcal H\ne\mathbb C\Omega$. A limit in which all correlations at a distance vanish is not excluded. In Section 6 we could exclude it because the last lattice was Gaussian. A possible way (not worked out): let the history have the period $2^{i+1}h$, on which the coupling of the last lattice is $b$. The volume error $15\,\kappa_i$ is then as small as $(40\kappa)^{2^i}$, while the correlation of two small loops of $V_0$ at a distance of about $2J_*$ lattice units is, in perturbation theory, of the order $b^{-2}J_*^{-8}$. So it would be enough to prove such a lower bound for the last lattice in a large volume, at weak coupling and at a **fixed** distance. That is a statement about short distances only, and the November source contains statements of this kind for its own limit.

### 8. Tests

| File (`ledger/evidence/YM-R110t/`) | Content | Result |
|---|---|---|
| `circles.py` | Propositions 2 and 3 (one copy) on clock models with exact transfer matrices: 16 seeds, all circles $2h\le y\le10$ | largest ratio left/right .916 (bound for $s$), .099 (gap), $1.4\cdot10^{-4}$ (volume); must be $\le1$ |
| `field.py` | quadratic form of the action at a flat connection, from the plaquettes themselves; covariance of $a_0(\mathrm{Hol}_3)$ against the formula with $p_3=0$ and half-odd $p_4$ | relative error below $3\cdot10^{-15}$ |
| `costs.py` | table of Section 1, constants of Propositions 2, 3, 9, brackets of Section 6 | PASS |

## Not done, not checked

- Nothing here is formal. Propositions 2, 3 and 9 and the algebra of Lemma 7 are candidates for Lean. (S5) is part of the formal statement `HypothesisS`, whose compilation is not finished.
- The proofs of Sections 5 to 8 of the text were read again for general odd $c$, not written out.
- Uniqueness of the limit, rotations, interaction, local fields: open, see "What this is not".
- On $\mathbb R^4$: the seed, and that the limit is not trivial.

## Questions

1. *To the PI.* Is Proposition 9 with Theorem 9 of YM-R110x an acceptable form of step M2, with "not trivial" as a separate item? It replaces M4 for the existence of a theory with a gap, not for its uniqueness.
2. *To the next referee.* The points that I would attack first: the domination and (6) in Lemma 7; that the sector $h_0$ gives the law of the block field of Section 3; that $W_j(f)$ is local in time in both steps; the use of $C\Omega=\Omega$ in Proposition 3. (Three readers have checked these four.)
