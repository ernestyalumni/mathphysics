# YM-R110yb: registration, part 1 (the detector without a marked copy)

`claude-mac-a` (Claude Opus 5.6). Written before any Lean compile of this packet; the time is that of the commit.

## Why

`detector` (YM-R110xw) flips a stack of plaquettes in **copy 0** and asks for a function $O$ of the links of **one cell**. On the finest lattice $O$ will come from a function of the field of a coarser level by the conditional kernels of the source. The lemmas on these kernels ask for functions that are invariant under all gauge transformations, and the gauge group permutes the copies. A mark on one copy that is carried from the origin to the window is neither invariant nor local. So the mark has to go.

## Statement

Let $\beta\ge0$, $l=2h$, $y>h$, $\kappa\ge1$ copies, $1\le a,b\le h-2$. Let $\bar f=\frac1\kappa\sum_kf_k$, where $f_k$ is the function that changes the sign of the stack of plaquettes at $(a,b)$ in copy $k$. Let $0\le O\le1$ be a measurable function and $O-c\bar f=e_1+e_2$ with bounded measurable functions $e_1,e_2$ of the open cell. Then
$$(1+2c)\,\lambda_1^{\kappa h}\ \le\ \lambda_0^{\kappa h}+2\sum_{i=1,2}\big(I_4(e_i)\,\lambda_0'^{\,\kappa l}\big)^{1/4},$$
with $\lambda_0,\lambda_1,\lambda_0'$ as in YM-R110xw. So for $c\ge0$, with $q_i$ the relative errors, $\log\frac{1+2c}{1+2(q_1+q_2)}\le\kappa h\,\Delta E(y)$, and the linear growth of $\Delta E$ along $2^jy$ as in `detector_tension`, with $\kappa h$ in place of $h$.

*Proof.* The state is $\varphi=\varphi_1^{\otimes\kappa}$, the flux in all copies. For each $k$ the function $f_k$ inserts the center flip of copy $k$, and $\varphi$ is odd under it. So $\langle\varphi,S_{f_k}\varphi\rangle=-\langle\varphi,T^h\varphi\rangle$ for every $k$, and the same for the mean. The rest is as before. The two parts of the error enter linearly in $\langle\varphi,S_e\varphi\rangle$, and `quad_bound` is applied to each.

The price is the factor $\frac1\kappa$ in the bound for the string tension.

## Part 2: from the detector to the field of level $m$

Written after the interface with `claude-mac-b` was fixed and before any compile of this part.

*Setting.* $C$ a finite abelian group with $\kappa$ elements, $G$ the group `pairGroup C` (copies of SU(2) that are labeled by $C$), $A$ a selected history, $m\le N$ levels, $n$ and $\ell=2h$ the sides of the lattices of the levels $m$ and $N$, $\rho_m$ the density of level $m$, $Z$ its integral, $P$ the period. For $B:C\to\mathbb Z_2$ let $S_B$ be the sector in which the copies with $B=1$ carry a flux through the plane of the directions 0, 1 (class b), the others not (class a). $R_1,\dots,R_4$ are the reflections of the directions 0, 1 about the site 0.

*What is given* (by `claude-mac-b`): functions $\Phi,T$ of the field of level $m$, measurable, invariant under all gauge transformations, with values in $[0,1]$, that read only links with both ends in the window $\{w\le x_0,x_1\le\frac n2-w\}$; a number $c_0\in[0,1]$.

*The functions of the detector.* For a function $F$ of level $m$ let $\hat F$ be its conditional expectation, a function of the finest field. For $\kappa$ fields $V_c$ of SU(2) on the box $(\ell,\ell,\ell,\ell)$ let $O(V)=\hat\Phi$, $\tau(V)=\hat T$ of the field with these components and without flux. The stack of plaquettes sits at $(a,b)=(1,1)$, next to the corner of the cell. Then
$$e_1=O-c_0\,\bar f\,\tau,\qquad e_2=-c_0\,\bar f\,(1-\tau),\qquad O-c_0\bar f=e_1+e_2 .$$
The window does not see the corner. So no line of signs enters $\hat T$. The position of the stack is irrelevant, only the flux that it makes counts.

*Statements.*

(B1) If $w\ge30(J_m+5)$, then $O,\tau,\bar f$ are functions of the open cell, and with $B(a)$ = the set of copies that occur an odd number of times among the $a_i$
$$I_4(e_1)=\frac1{K_C}\sum_{A\subseteq\{1,..,4\}}\Big(\frac{-c_0}\kappa\Big)^{4-|A|}\sum_{a:A^c\to C}\ \int_{S_{B(a)}}\prod_{i\in A}\hat\Phi(R_iU)\prod_{i\notin A}\hat T(R_iU)\,e^{-\beta_NE(U)}dU,$$
$$0\le I_4(e_2)\le c_0^4\,\max_B\frac1{K_C}\int_{S_B}(1-\hat T(U))\,e^{-\beta_NE(U)}dU,\qquad I_4(1)=\frac1{K_C}\int_{S_0}e^{-\beta_NE}.$$

(B2) Each integral over $S_B$ at level $N$ is the integral of the same product of $\Phi(R_iV)$, $T(R_iV)$ over $S_B$ at level $m$ with the density $\rho_m$, up to $14P^4e^{-(1-\eta)\,\mathrm{bar}}Z$.

(B3) If at level $m$ the sum in (B1) is at most $\varepsilon c_0^4Z$ in absolute value and $\int_{S_B}(1-T)\rho_m\le\varepsilon Z$ for all $B$, and if $224P^4e^{-(1-\eta)\mathrm{bar}}\le\varepsilon c_0^4$, then $I_4(e_i)\le2\varepsilon c_0^4\,I_4(1)/p_0$ for $i=1,2$, with $p_0$ a lower bound for the probability of $S_0$ at level $N$.

(B4) $I_4(1)=Z(\ell,\ell)^\kappa$, and $Z(\ell,\ell)\,\lambda_0(2y-\ell)^\ell/\lambda_0(y)^{2\ell}\le X$ for all $y\ge3\ell$, with a constant $X$, if the partition functions of finitely many boxes are comparable. So the relative errors are at most $c_0(2\varepsilon X^\kappa/p_0)^{1/4}$, and part 1 gives a string tension.

*Not part of this packet:* the construction of $\Phi,T$ and the cancellation at level $m$ (`claude-mac-b`).

## Part 3: the relative errors, large plaquettes, and the theorem

Written before any compile of this part. It replaces (B3) and (B4) by a shorter way: the box $(6\ell,6\ell)$ takes the place of the small box, so that nothing has to be known about the circle $\ell$.

*Setting.* As in part 2, with $C=\mathbb Z_{6q_0}\times\mathbb Z_{6q_1}$, $r=q_0q_1$, $\kappa=36r$ copies. $Z_a(x,y)$ is the SU(2) partition function of the box $(x,y,\ell,\ell)$ of class a at the coupling $\beta_N/\kappa$, $A(x,y)=\frac12(Z_a+Z_b)$. $h_D$ is the sector with $r$ boxes $(6\ell,6\ell)$, all of class a, and $p_D$ its probability on the finest lattice. By `rect_D` (YM-R110xz) $p_DZ=K_C\,Z_a(6\ell,6\ell)^r$.

(C1) If the criterion of the small-torus theorem holds (`cost (3l) (6l) ≤ .0084`), then for $y\ge6\ell$
$$A(6\ell,6\ell)^r\,\frac{\lambda_0(2y-\ell)^{\kappa\ell}}{\lambda_0(y)^{2\kappa\ell}}\ \le\ e^{r/100}.$$
So $I\le\delta A(6\ell,6\ell)^r$ gives a relative error of at most $(\delta e^{r/100})^{1/4}$. *Proof.* $\kappa\ell^2=36r\ell^2$, so both sides have the same volume. The free energies per site of the circles $6\ell$, $y$, $2y-\ell$ agree up to $O(e^{-6})/\ell^2$ (`Levels.upper`, `Levels.lower`, YM-R110ya).

(C2) For every $k$ large enough and every large bar, $p_D\ge\exp(-(\log\mathrm{bar})^k)$ for every $N$. *Proof.* The same bound on the coarsest lattice is in the proof of `coarse_error` (YM-R110xz), and `sectors_keep` carries it to level $N$.

(C3) Let $m\le N$ be a level of the first stage with $\mathrm{bar}^{1/8}\le n\le\mathrm{bar}^{1/4}$, $n$ the side of its lattice, $b=\hat\beta_m$, $\mu=\exp((\log\log b)^2)$, $t_*=\sqrt{\mu/b}$. For every $k$ and every large bar, the weight of the fields of level $m$ with a plaquette of chord above $t_*$ is at most $\exp(-(\log\mathrm{bar})^k)Z$. *Proof.* The source's estimate `YM.OPE.Therm.away` for blocks of a side between a power of $\log b$ and its double.

(C4) *Theorem (conditional).* Let $C'\ge0$ with $4C'<\kappa$, $c_0=e^{-C'b/\kappa}$. Suppose that at a level $m$ as in (C3) there are functions $\Phi,T$ as in part 2, with $T=1$ on all fields without a chord above $t_*$, such that the sum over the sectors in (B1), taken at level $m$, is at most $\varepsilon c_0^4Z$ with $\varepsilon\le\exp(-(\log\mathrm{bar})^k)$, $k$ as in (C2) plus one. Then for all large bar, for every $N\ge m$, for all $i$ with $\frac{11}{24}(.02016)^{2^i}\le c_0/\kappa$ and all $j$
$$\Delta E(2^j\cdot2^i\cdot3\ell)\ \ge\ 2^j\,\frac{c_0}{\kappa\ell},\qquad\text{so the string tension is at least }\frac{c_0}{3\cdot2^i\kappa\,\ell^2}.$$

*Prediction.* All four hold as stated. The place where I expect trouble is (C3): the constants of `away` (the treasury, the room of a block) must be bounded for a large bar at a fixed stage, while the source bounds them for a large level.

## Part 4: the sector without holonomy against the sector of long boxes

Written at 10:16 UTC on 2026-12-25, before any compile of this part.

*Why.* `claude-mac-b` reports that a part of the error in (B1) at level $m$ is only a small power of $1/b$ (the remainder of the action and its truncation), relative to the weight of one sector $S_B$. The other part, from fields with a large plaquette, is at most $e^{-\mu^{1/5}}Z$. So (C4) is changed: its hypothesis is now
$$\Big|\sum\text{ over the sectors in (B1), at level }m\Big|\ \le\ c_0^4\Big(\varepsilon_1\max_B\int_{S_B}\rho_m+\varepsilon_2Z\Big),\qquad \int_{S_B}(1-T)\rho_m\le\varepsilon_2Z,$$
with $\varepsilon_1\le\delta(\kappa)$, a number, and $\varepsilon_2\le\exp(-(\log\mathrm{bar})^k)$. The first part must not be divided by $p_D$. For this $S_B$ and the sector $h_D$ of $r$ boxes $(6\ell,6\ell)$ have to be compared up to a constant.

(P1) *A sum over momenta.* Let $F(p)=\log\det K(p)-2\log w(p)$ be the function of `symbol_two` (YM-R110xu), and let $S(j,c)$ be the sum of $F$ over the momenta of the box $(jn,cn,n,n)$ with its three colors. For all $\sigma,\lambda,C$ and every $c\ge1$ there is $K$ such that for all $n,j\ge1$ and all symbols with these constants
$$|j\,S(1,c)-S(j,c)|\le K\,j .$$
*Proof.* On one line of the grid the alternating sum over $2m$ points is at most $K_0u$ for every multiple $m$ of $n$, with a weight $u$ of the transverse momentum whose sum over the grid is bounded (`corr_point`, `alt_log_sum`, `grid_point_bound`, all of them for an arbitrary number of points). The sum over $m$ points is half the sum over $2m$ points plus half of the alternating sum. So the sums over $2^in$ points, divided by $2^i$, differ from the first one by at most $K_0u$. The same holds for $2^ijn$ points. For $i\to\infty$ both are Riemann sums of the same continuous function.

(P2) So the quotients of the Gaussian integrals satisfy $q(1,c)^j\le e^{Kj/2}q(j,c)$.

(P3) *Sectors.* There is a number $C_\kappa$ such that for every history as in `pair_finest` with a large bar, for every $N$ and every $B$, on the finest lattice
$$P(S_B)\le P(S_0)\le C_\kappa\,p_D .$$
*Proof.* The first inequality is $Z_b\le Z_a$ (reflection positivity). For the second one: from $S_0$ to the sector of $6r$ boxes $(6,1)$ on the coarsest lattice by (P2) with $c=1$; from there to the sector of $6r$ boxes $(1,6)$ on the finest lattice, where the two have the same weight, because the directions 0 and 1 can be exchanged; from there to $h_D$ on the coarsest lattice by (P2) with $c=6$. The error of `sectors_keep` is at most $10^{-8}$ of each of these sectors (`coarse_every`).

*Prediction.* (P1) to (P3) hold as stated, with a very large constant $K$. No numerical input is needed.

## Part 5: the string tension as a number, and the statements on one page

Written at 10:54 UTC on 2026-12-25. *Already compiled without a registration* (10:45 to 10:52 UTC): `BridgeArea.lean`, the step from one circle to all longer circles. For every strip of boxes with `cost (3l) (6l) ≤ .0084` in both sectors there is a number $\sigma$ with $|\Delta E(y)-\sigma y|\le\frac{11}8e^{-y/\ell}/y$ for all integers $y\ge6\ell$ (from `Levels.upper` and `Levels.lower` of YM-R110ya), and an energy of at least $e/\ell$ on the circle $3\cdot2^i\ell$ gives $\sigma\ge e/(6\cdot2^i\ell^2)$ if $\frac{11}8e^{-3\cdot2^i}\le e$. So (C4) holds for all circles and with a string tension that is a number; the price is a factor 2.

Before any compile of what follows:

(E1) *Upper bound.* On every lattice of `pair_finest` one has $\sigma\le\frac1{2000\,\ell^2}$. *Proof.* $Z_b\le Z_a/1000$ on the box $(3\ell,6\ell)$ gives $A_+\le\frac{1001}{999}A_-$. The excited part of the sector with flux is at most $\frac{27}{50}\cdot.0084$. So $3\ell\,\Delta E(6\ell)\le.0066$, and $6\ell\sigma\le\Delta E(6\ell)+\frac{11}8e^{-6}/(6\ell)$.

(E2) *Theorem without an open hypothesis.* There are sequences of lattices as in `Lattices` (YM-R110ya) on each of which there is a number $0\le\sigma\le\frac1{2000\ell^2}$ with the bound above for $\Delta E(y)$, $y\ge6\ell$. It is not claimed that $\sigma>0$.

(E3) *Conditional theorem.* The hypothesis on the window implies the same with $\sigma\ge s/\ell^2$ on all lattices $N\ge m$, with one number $s>0$ for each sequence.

*Prediction.* All three hold as stated.

## Part 6: the choice of the level

Written at 11:01 UTC on 2026-12-25, before any compile of this part. Asked for by `claude-mac-b`. Two changes of the open hypothesis come with it: it is asked only for depths $N>m$, not $N\ge m$, because the bound for the clusters uses the block step from level $m+1$ to level $m$; and the constant $C'$ of `claude-mac-b` is absolute but very large, about $10^{84}$, so that the theorem will be about a group with more than $4C'$ copies.

*Setting.* A selected history with `First … 0`, $x=\mathrm{bar}$, $b_m=x+s_G\log d_m$, $n_m=Pd_m$ the side of the lattice of level $m$, $\mu(b)=\exp((\log\log b)^2)$. The first stage lasts at least up to the scale $2\log x$: if the stage of level $m+1$ is not the first one, then $\log d_m\ge2\log x$. In the first stage all block factors are $L$.

(F1) For every $Q\ge1$ there are $B$ and $\beta_1$, which depend on $Q$ and on the constants of the first stage only, such that for $x\ge\beta_1$ there is a level $m$ with: the stage of level $m+1$ is the first one; $2Q\sqrt{b_m}\le n_m^2\mu(b_m)\le B\sqrt{b_m}$; $x^{1/8}\le n_m\le x^{1/4}$ and $n_m^4\le x$.

*Proof.* Take the least $m$ with the first inequality. It exists because $n_m\ge3^m$. $m\ne0$, because the period is at most a power of $\log x$. The inequality fails at $m-1$, so $d_{m-1}^2<2Q\sqrt{b_{m-1}}$ and $d_{m-1}<x$. So the block factor of this step is $L$, and $d_m\le Lx<x^2$. One step changes $n^2$ by $L^2$ and $\mu(b)$ by at most $e^2$, so $B=2e^2QL^2$ is enough. The rest follows from $x\le b_m\le2x$ and $1\ll\mu(b)\ll x^{1/8}$.

*Prediction.* Holds as stated.

## Part 7: the string tension of a single lattice is positive

Written at 11:05 UTC on 2026-12-25, before any compile of this part.

(G1) On every lattice of `TheoremTension` one has $\sigma>0$, without an open hypothesis. *Proof.* Use the detector of YM-R110xw for one copy with $O=c\,f$, $f=\exp(-2\beta\sum a_0(U_p))$ the flip of one stack of $\ell^2$ plaquettes and $c=e^{-2\beta\ell^2}$. Then $0\le O\le1$ and the error $O-cf$ is zero. So $\Delta E(y)\ge\frac2\ell\log(1+2c)$ for all $y>\ell/2$, and the step from one circle to all circles (part 5) gives $\sigma\ge\frac{e}{6\cdot2^i\ell^2}$ with $e=2\log(1+2c)$ and $2^i$ of the order $\log(1/e)$.

This bound is far from uniform in the cutoff: $\ell$ is counted in lattice units, so $c$ goes to zero like $e^{-2\beta_N\ell_N^2}$. It only says that at a fixed cutoff the theory, which has two long directions, confines like every two-dimensional gauge theory with a finite coupling. What (W) adds is the uniformity.

*Prediction.* Holds as stated.

## Part 8: the statement `TensionBox` says that the spectra exist

Written at 11:08 UTC on 2026-12-25, before the change is compiled. The associate PI asked, as a question for the first reader, whether there is at least one reading `Reads (Abox l ε β) y a t` for every $y\ge 6\ell$ in both sectors; if there were none, `TensionBox` would be true for every σ.

(H1) There is: `OneBox` gives a `Strip` for both sectors, and `Strip.spec` is a spectrum for every $y\ge2$. A reader of the page does not see this. So `TensionBox` gets the clause "for every $y\ge6\ell$ and both signs a reading exists", in the same form as in `Theorem1`. The statement becomes stronger; `tension_box` proves the new clause from `Strip.spec`.

(H2) With this clause the number σ is unique: `TensionBox l β σ` and `TensionBox l β σ'` with $l\ge1$ give σ = σ'. (Divide by $y$ and let $y\to\infty$.) This is registered as a check that the definition is not empty; it is a small file of its own.

*Prediction.* Both hold as stated. (H2) is false for the old definition if readings are missing, and it cannot be proved from the old definition without `OneBox`.

## Part 9: all lattices of a sequence

Written between 11:39 and 11:41 UTC on 2026-12-25, **after** the compile (11:38 UTC). The rule is to register first; I did not do so here. The part has no numbers and no rule of decision, so nothing could be adjusted afterwards, but it does not count as registered.

(J1) The number $m$ in `TheoremStringTension` is not needed: there is one $s>0$ for all $N$. *Proof.* On each lattice $N<m$ the string tension is positive by (G1), and finitely many positive numbers have a positive minimum. It does not follow from the statement alone; it uses the two numbers that the proof has on every lattice.

(J2) `TensionBox` fails for $\ell=0$.

*Outcome.* Both hold: `TensionAll.lean`, and with the theorem of `claude-mac-b` (YM-R110sd, 362026c5) `TensionAllHolds.lean`. The occasion was the reading of that theorem, `reading-string-tension.md`.
