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
