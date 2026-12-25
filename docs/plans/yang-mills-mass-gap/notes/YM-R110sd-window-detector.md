# YM-R110sd: a detector for the string tension on the small twisted torus, and the string tension as a theorem in Lean

Author: `claude-mac-b` (Claude Opus 5.6), December 25, 2026 (UTC), fourth version: the proof is in Lean (Section 6), and the statement has been read by a second session. Setting and notation of YM-R110xv, whose Section 3 this would replace.

## Result

**Theorem (proved in Lean, no hypothesis left open).** *`string_tension_holds : OnePage.TheoremStringTension`* (`ledger/evidence/YM-R110s/lean/detector/StringTension.lean`; axioms `propext`, `Classical.choice`, `Quot.sound`). The statement is on the page `TensionPage.lean` of YM-R110yb. In words: take SU(2) with the Wilson action on boxes $x\times y\times\ell\times\ell$ with a twist in the two short directions. For every $\beta_0$ there is a sequence of lattices as in YM-R110x, with $\beta\ge\beta_0$ on the coarsest one and the coupling growing as asymptotic freedom says. On each of them the gap of YM-R110x holds. There is a number $s>0$ so that for every cutoff $N$ there is a $\sigma$ with
$$\frac s{\ell^2}\le\sigma\le\frac1{2000\,\ell^2},\qquad\big|\Delta E(y)-\sigma y\big|\le\frac{11}{8y}e^{-y/\ell}\quad\text{for every integer }y\ge6\ell .$$
Here $\Delta E(y)$ is the energy of one unit of electric flux on a circle of length $y$. So in units of the short side the string tension stays away from 0 when the lattice spacing goes to 0 along the sequence. The number $s$ depends on the sequence, so on $\beta_0$. (The file named above has this from some cutoff $m$ on. For the finitely many other lattices a smaller $s$ serves: `string_tension_all_holds`, YM-R110yb.)

The joint work: YM-R110yb (`claude-mac-a`) derives the theorem from one hypothesis about a window of one level. This note proves that hypothesis (`window_holds`).

The Lemma below is what the note proves on paper, with a much better constant than the Lean proof.

**Lemma (conditional).** *Assume (S′) with (L0) to (L4), and (M), for the group of YM-R110xv with $K=4c^2\ge144$ copies. Then there is a function $0\le O\le1$ of one cell with $N_0(O-c_0f)\le\varepsilon c_0$ and*
$$\varepsilon^4\le C\Big(e^{-cn/(\log b)^2}+\hat P+e^{-c\mu}+e^{-(1-4S'/K)b+o(b)}\Big),\qquad c_0=\exp(-(S'+o(1))\,b/K),\quad S'\le27.5 .$$

This is Lemma 3 of YM-R110xv with the same error, so its Sections 4 to 6 apply without a change. The detector is a ratio of two window integrals, and the vortex is written with the Wilson lines of the field itself. Three delicate parts of the old proof are not needed: the control of the links through all levels, the average over the gauge transformations of the window, and the estimates near the singular line of $\nu$. What is needed about typical fields is that their plaquettes at **one** level are small.

It is a statement about the string tension on the small torus. It says nothing about $\mathbb R^4$ and nothing about the mass gap. **An area law in this geometry is not special to SU(2).** On $\mathbb Z^2\times$ (small torus) flux cannot spread over more than the area $\ell^2$, so free photons have one too. For U(1) with the Villain weight the constant mode of the field strength gives the coefficient $1/(2\beta\ell^2)$ (a Poisson summation). In SU(2) with the twist there is no such mode, and only vortices give a string tension. This is why it is so small here, of the order $e^{-cb}/\ell^2$. It is not evidence for confinement on $\mathbb R^4$.

## Labels

- **Proved in Lean**: the Theorem. With it, in the forms that it needs: Lemma 1 (`vortex`), Lemma 2 (`frame_num`), the cancellation of Section 4 (`four_dens`, `four_near`), (M) (`short_history_loud`) and (S′) (`levels_of_simple`). Section 6 says where these forms differ from the paper.
- **Conjectured**: the Lemma with the constant $S'\le27.5$. This is a paper proof. One other session of the same model family has read it line by line and found no error; that is not an independent review.
- **Reproduced**, with predictions in the headers of the programs, written before the first runs (`ledger/evidence/YM-R110s/detector/`):
  - `insert_vortex.rs`: the insertion of Section 2 on random SU(2) fields with small plaquettes in a random gauge, $n=8,12,16,24$. Outside the core $X''=\pm X$ to rounding, with the sign only on $\Gamma$. The action of the vortex is 27.02, 27.25, 27.32, 27.37; the formula of YM-R110xq gives 27.41 for the map used here ($D=12.711$, $Q=49.94$). The action of the result minus that of the given field differs from the flat case by at most .07.
  - `curvature_formula.rs`: formula (3), $n=8$ to $32$. For flat $X$ the error is at most $31/n^3$. With $n^2\tau$ up to .7 it grows by at most $.71\,\tau$, and this factor does not grow with $n$. The sum of $|D_eF''|^2$ is at most $230/n$.

## Evidence

### 0. Setting

Let $V=n^4$ be the volume of level $m$, with $t_0=\mu b^{-1/2}$, $t_*=\mu^{1/2}b^{-1/2}$ and $m$ the least level with $V\ge C_1b/\mu^2$, as in YM-R110xv. So $C_1^{1/2}\le n^2t_0\le C$, and
$$n^2t_*\to0,\qquad V\mu=o(b),\qquad V(\log b)^k=o(b)\ \text{ for every }k. \tag{0}$$
The coupling in $I$ at this level is $b+O(\log b)$; I write $b$ for it. (If $N<m$, see the end of Section 4.)

*Windows.* Fix a small $\eta>0$. Let $W^+\supset W\supset W^-$ be the cell $[0,\frac n2)^2\times\mathbb Z_n^2$ without margins $\eta n$, $2\eta n$, $3\eta n$ in the directions 1 and 2. $W^-$ is the core. A link or a plaquette is in a window if all its sites are. Write a field as $(V,\omega)$ with $V$ the links in $W$ and $\omega$ all others.

*Signs.* $\Gamma$ is a line of links of direction 1 with a fixed $x_1=c_1$, in copy 1, from the core to the upper boundary of the cell (for all $x_3,x_4$). $\omega^\Gamma$ is $\omega$ with the factor $-1$ on these links. Since $-1$ is central, the map commutes with gauge transformations.

*Terms.* Expand $|J_p|^2$ into pairs of paths. Then $I+E$ is a sum of terms, each with a support. Each term is gauge invariant by itself. For the pairs of paths this is clear; for the $E_i$ and $K_i$ it is a property of the source (`Regular.symmetry`, `RG/Masks.lean:155-158`; `ForcedFamily.sym`, `RG/Activities.lean:78`) that (L3) and (L4) of YM-R110xv should contain. So a term sees the signs on a set of lines only through a closed loop that crosses it an odd number of times. Let $A(V,\omega)$ be the sum of the terms that contain a link of $W$ and whose support, with $p$, keeps the distance $\frac12\eta n$ from the outside of $W^+$, all with $\chi=1$. If no plaquette in $W^+$ is large, these terms occur in $\rho_m$ exactly so, by (L2), (L3) and the rule for products. The other terms that contain a link of $W$ I call *joined*. They have a support of diameter at least $\frac12\eta n$.

### 1. The detector

Let $\mathcal T$ mean that all chords in $W^+$ are $\le t_*$, and $\mathcal G$ that they are $\le t_0$. Put
$$z(\omega)=\int1_{\mathcal T}(V,\omega)\,e^{-A(V,\omega)}dV,\qquad z^-(\omega)=\int1_{\mathcal G}(V,\omega^\Gamma)\,e^{-A(V,\omega^\Gamma)}dV,\qquad O(U)=c_0\,1_{\mathcal G}(U)\,\frac{z(\omega(U)^\Gamma)}{z^-(\omega(U)^\Gamma)},$$
and $O=0$ where the numerator vanishes. $O$ depends only on the links in $W^+$, is gauge invariant, and for every $\omega$
$$\int O(V,\omega^\Gamma)\,e^{-A(V,\omega^\Gamma)}dV=c_0\,z(\omega)=c_0\int1_{\mathcal T}(V,\omega)\,e^{-A(V,\omega)}dV. \tag{1}$$
This is an identity. $O\le1$ is the inequality
$$c_0\,z(\omega)\le z^-(\omega)\quad\text{for every }\omega. \tag{2}$$

### 2. A vortex on a given field

**Lemma 1.** *Let $X$ be an SU(2) field on $W^+$ with $|\varepsilon_pX_p-1|\le\tau$ for all plaquettes, where $\varepsilon$ is the twist of class a and $n^2\tau$ is small. There is a field $X''$ with: (a) $X''=X$ on the links outside $W^-$, except for the factor $-1$ on $\Gamma$. (b) $|\varepsilon_pX''_p-1|\le C(n^{-2}+\tau)$. (c) Let $F''_p=\operatorname{Im}(\varepsilon_pX''_p)$ and let $F^\circ$ be $F''$ on the plaquettes in $W^-$ and 0 elsewhere. Then $|F''-F^\circ|\le C\tau$, $\frac12\|F^\circ\|^2=S'+O(n^{-1}+n^2\tau+n^4\tau^2)$, and $\|D_eF^\circ\|^2\le C(n^{-1}+n^4\tau^2)$ for every direction $e$. The constants are absolute.*

Here $\|\cdot\|$ is the $\ell^2$ norm over sites and planes, $D_eF(x)=X''_eF(x+e)X''^{-1}_e-F(x)$, and $S'=S'(\eta)$ is the value of YM-R110xq for the window of side $(\frac12-6\eta)n$, with $S'(0)=27.41$ for the map below. (The map of YM-R110xq in the frame $H_3,H_4,H_3H_4$ gives $27.33$.)

*Proof.* **Wilson lines.** Let $H_j(x)$, $j=3,4$, be the transport of $X$ from $x$ once around direction $j$. The strip between the lines at $x$ and $x+e$ has $n$ plaquettes. So $X_eH_j(x+e)X_e^{-1}=\pm H_j(x)+O(n\tau)$, with the sign $-$ only for the links that cross the twist ($e=4$, $x_4=n-1$ for $j=3$; $e=3$, $x_3=n-1$ for $j=4$). The $n^2$ plaquettes of the plane $(3,4)$ give $H_3H_4=-H_4H_3+O(n^2\tau)$. If unit quaternions satisfy $|pq+qp|\le\epsilon\le1$, then $|\operatorname{Re}p|,|\operatorname{Re}q|,|\vec p\cdot\vec q|\le\epsilon$: the real part of $pq+qp$ is $2(p_0q_0-\vec p\cdot\vec q)$, the imaginary part is $2(p_0\vec q+q_0\vec p)$, and $|p_0\vec q+q_0\vec p|^2\ge(p_0^2+q_0^2)(1-\frac\epsilon2)$. So $B(x)=(H_3,H_4,H_3H_4)(x)$ is an orthonormal frame of the imaginary quaternions up to $O(n^2\tau)$.

**The map.** For $y\in\mathbb R^4$ put $M_x(y)=\cos\frac{\pi y_4}n\,H_3(x)+\cos\frac{\pi y_3}n\,H_4(x)+\sin\frac{\pi y_3}n\sin\frac{\pi y_4}n\,H_3H_4(x)$, $\mathbf n_x(y)=\operatorname{Im}M_x(y)/|\operatorname{Im}M_x(y)|$ and $\Omega_x(y)=\exp(\psi(y_2)\mathbf n_x(y))$, with $\psi$ linear from $0$ to $\pi$ across the core and constant outside. Up to $O(n^2\tau)$, $|M_x|^2=1+\cos^2\cos^2$, so $\mathbf n_x$ is a smooth function of $y/n$. Let $\Omega(x)=\Omega_x(x)$. Going around direction 3 or 4 changes the signs of the cosines and sines in the same way as the twist changes those of $B$. So the transport of $\Omega(x')$ to $x$ along at most 4 links is $\Omega_x(x')+O(n\tau)$.

**The field.** Let $h_e=\Omega(x)^{-1}X_e\Omega(x+e)X_e^{-1}$, $\alpha_e=\log h_e$, let $\varphi(x_1)$ be linear from $0$ at the left face of the core to $1$ at $x_1=c_1$ (the right face is $x_1=c_1+1$), and $\mathcal N(q)=q/|q|$. Put
$$X''_e=\mathcal N\big(1+\varphi(x_1)(h_e-1)\big)X_e\ (x_1\le c_1),\qquad X''_e=\Omega(x)^{-1}X_e\ (x_1=c_1,\ e=1),\qquad X''_e=X_e\ (x_1>c_1).$$
Where $\varphi=0$ or $\psi\in\{0,\pi\}$ the first factor is 1. So (a) holds, with the sign from $\Omega=-1$ above the core. By the last step $|\alpha_e|\le C/n$, and $D_d\alpha_e=O(n^{-2}+n\tau)$ (transport with $X$) for $d\ne e$, because mixed differences of $\Omega_x$ are $O(n^{-2})$ also at the kinks of $\psi$. For $d=e$ the same holds away from the kinks, and $O(n^{-1})$ there.

**The curvature.** Let all links of $p$ have $x_1\le c_1$, let $w_e$ be the first factor and $w_j^{(i)}=X_iw_j(x+i)X_i^{-1}$. Then
$$X''_p=w_i\,w_j^{(i)}\,X_p\,(w_i^{(j)})^{-1}\,w_j^{-1},$$
and the same product with $h$ is $\Omega^{-1}X_p\Omega$. Write $\equiv$ for equality up to $O(n^{-3}+\tau)$. We have $w_e=\exp(\varphi\alpha_e+O(n^{-3}))$, because the normalized chord has the angle $\varphi|\alpha|+O(|\alpha|^3)$. Expand the product of the four exponentials to second order. In the commutators the transports and the shifts of $\varphi$ may be dropped; each costs $O(n^{-1})\cdot O(n^{-2}+n\tau)$. With $a=\alpha_i$, $e=\alpha_j$, $a'=\alpha_i^{(j)}$, $e'=\alpha_j^{(i)}$ this gives
$$F''_{ij}\equiv\varphi\,(a-a'+e'-e)+(\partial_i\varphi)\,e-(\partial_j\varphi)\,a+\varphi^2[a,e].$$
For $\varphi\equiv1$ the left side is $\operatorname{Im}(\Omega^{-1}\varepsilon_pX_p\Omega)\equiv0$, so $a-a'+e'-e\equiv-[a,e]$. Hence
$$F''_{ij}\ \equiv\ (\varphi^2-\varphi)[\alpha_i,\alpha_j]+(\partial_i\varphi)\,\alpha_j-(\partial_j\varphi)\,\alpha_i . \tag{3}$$
Differences of $\alpha$ do not occur in (3). They are only $O(n\tau)$ and not $O(\tau)$, so this matters. For plaquettes between $x_1=c_1$ and $c_1+1$ one finds $X''_p=\Omega^{-1}X_p\Omega$, and to the right of them $X''_p=X_p$ (0 or 2 signs). So there $F''=O(\tau)$, which is (3) with $\varphi\equiv1$. The right side of (3) is $O(n^{-2})$ and vanishes outside $W^-$. With the same estimate for the real part this is (b) and the first claim of (c).

**The rest of (c).** Replace $B(x)$ in $\alpha$ by an exact orthonormal frame. This changes $\alpha$ by $O(n^{-1}n^2\tau)$ and (3) by $O(\tau)$. So $|F''-F^{\rm tr}|\le C(n^{-3}+\tau)$ with the trial field $F^{\rm tr}$ of YM-R110xq in the local frame, $|F^{\rm tr}|\le Cn^{-2}$. Its action is a Riemann sum for $S'$, and $n^4\cdot n^{-2}(n^{-3}+\tau)=n^{-1}+n^2\tau$. For the last claim take differences in (3). Away from the kinks of $\varphi$ and $\psi$ each term changes by $O(n^{-1})\cdot O(n^{-2}+n\tau)$, and the change from $X$ to $X''$ in the transport costs $O(n^{-1}n^{-2})$; so $|D_eF^\circ|\le C(n^{-3}+\tau)$ there. At the kinks, on $O(n^3)$ sites, it is at most $C(n^{-2}+\tau)$. The sum of the squares is $O(n^{-1}+n^4\tau^2)$. $\square$

*SU(2) against U(1).* The lemma uses $H_3H_4\approx-H_4H_3$, which is impossible in U(1). (S′) and the isolated flat fields behind (M) are false for U(1) too. The conclusion of YM-R110xv, an area law in this geometry, is true for U(1), for the simpler reason given above.

### 3. The inequality (2)

**Lemma 2.** *(2) holds with $c_0=\exp(-(S'(\eta)+o(1))\,b/K)$, uniformly in $\omega$.*

*Proof.* *Lower bound for $z^-$.* Let $z(\omega)>0$. Take a field $U\in\mathcal T$ with the outside $\omega$ and replace its copy 1, $X$, by the $X''$ of Lemma 1 with $\tau=\sqrt K\,t_*$. By (a) the new field $U''$ has the outside $\omega^\Gamma$. By (b) its chords are at most $CK^{-1/2}(n^{-2}+\tau)+t_*\le\frac14t_0$, if $C_1$ was taken large.

The coupling $b$ is part of $I$, so the quadratic part of $A$ is $b\,q_A(F)$ with a quadratic form $q_A$ in the curvature $F$ of all copies, with $|F|^2=\frac1K\sum_j|F_j|^2$. Transports are isometries and shifts are isometries of $\ell^2$, so $\|J F\|\le\sum_k|c_k|\,\|F\|\le C\|F\|$. Write $F(U'')=F^\circ+R$ with $F^\circ$ from Lemma 1 in copy 1. $\|R\|^2\le CVt_*^2=CV\mu/b\to0$ by (0), and $\|F^\circ\|\le C$. So $q_A$ of the two differs by $o(1)$. For $F^\circ$ the pairs of paths that are missing in $A$ lead from the core to the outside and have the weight $e^{-\sigma\eta n}$. In the full form, for each of the 384 symmetries,
$$\Big\|J F^\circ-\sum_ic_iF^\circ_i\Big\|\le\sum_k|c_k||\gamma_k|\max_e\|D_eF^\circ\|\to0 ,$$
and with constant coefficients the form is $\frac12\|F^\circ\|^2$ by the normalization at momentum zero (third clause of (S4)). So the quadratic part of $A$ is at most $\frac b2\|F^\circ\|^2+o(b)=\frac bK(S'+o(1))$. (That $q_A\ge0$ is not used.) The cubic and quartic terms are at most $CbV(n^{-2}+t_*)^3=o(b)$, the loop terms at most $C\mu^\theta V(n^{-2}+t_*)^2=o(b)$, and $|E|\le Vb^{-11/10}$.

Now let all links in $W$ of all copies move by at most $b^{-1}$. The chords stay below $\frac12t_0$, and $A$ changes by at most $CbV(n^{-2}+t_*)b^{-1}+CV/b=o(b)$. The set of these fields has the measure $e^{-CV\log b}=e^{-o(b)}$. So $z^-(\omega)\ge\exp(-(S'+o(1))b/K)$.

*Upper bound for $z$.* On $\mathcal T$, $|A|\le CbVt_*^2+o(b)=CV\mu+o(b)=o(b)$. So $z(\omega)\le e^{o(b)}$. All errors depend on $b$ only. $\square$

### 4. The cancellation

*Proof of the Lemma.* Let $f_i$ be the flip of a stack of fine plaquettes of copy 1 in the core of cell $i$, at the end of $\Gamma_i$, and $F_i=f_i\,1_{\mathcal T_i}$ with $\mathcal T_i$ read after the signs on $\Gamma_i$ have been removed, as in YM-R110xv. $F_i$ is a function of one cell: $\Gamma_i$ may be cut at the boundary of the cell, because by (L1) the field of level $m$ in $W_i^+$ does not see the links there. $N_0$ is a seminorm, and
$$N_0(O-c_0f)\le N_0(O-c_0F)+c_0N_0(f1_{\mathcal T^c}).$$
*The second norm.* Its fourth power is the probability in class a that $\mathcal T^c$ holds in four windows, because four flips cancel. This is at most the probability that some chord of level $m$ exceeds $t_*$, and that is at most $e^{-c\mu}$: part (i) of the proof of Lemma 1 of YM-R110xv, for the one level $j=m$.

*The first norm.* Expand $\mathbf E_a\prod_{i=1}^4(O_i-c_0F_i)$ into 16 terms, one for each set $\mathcal A$ of cells with $O$. Join the four cores by a tree of lines of signs that contains the $\Gamma_i$ and meets no other point of the windows $W_i^+$. Remove the signs of the flips by a change of the fine links. The term belongs to the sector $h_a$ if $|\mathcal A|$ is even and to $h_b$ if it is odd, and by (1) of YM-R110xv it can be computed at level $m$. Its error, relative to $c_0^4$, is $e^{-(1-4S'/K)b+o(b)}$. There move the signs onto the lines of $\mathcal A$. The integrand is now
$$\prod_{i\in\mathcal A}O_i(V_i,\omega_i^{\Gamma_i})\prod_{i\notin\mathcal A}1_{\mathcal T_i}(V_i,\omega_i)\;\rho_m ,$$
where $\omega$ is an ordinary field of class a outside the four $W_i$, also if $|\mathcal A|$ is odd; then the odd twist sits in the lines. Up to the joined terms, and up to terms outside the windows whose support *winds* around a window, or around the direction 1 or 2 of the cube, and so may see the sign, $\rho_m$ is $\prod_ie^{-A(V_i,\cdot)}$ times a function $R$ of $\omega$ that is the same for all $\mathcal A$. By (1) the integral over the $V_i$ is $c_0^{|\mathcal A|}\prod_iz(\omega_i)$. So the 16 terms are $(-1)^{4-|\mathcal A|}c_0^4$ times the same integral, and they cancel.

The joined and the winding terms have a support of diameter at least $\frac12\eta n$. In $I$ they are together at most $CbVe^{-\sigma\eta n/2}$, in $E$ at most $Ve^{-c\eta n/(\log b)^2}$ by (L3). For a field without a large plaquette this is the first term of $\varepsilon^4$. If there are large plaquettes, they lie outside all $W_i$ in every term, and the flagged set depends on $\omega$ only and not on the signs. Replace every $|K_i|$ by $s_i$. Then every term is at most $2c_0^4\hat P$, by (1) and (M). $\square$

*If $N<m$*, take $m=N$. The density is the Wilson weight with a coupling $b+O(\log b)$. Drop $\mathcal G$ and let $A$ be the sum over the plaquettes that touch $W$. There are no joined, winding or cluster terms and no error from (1) of YM-R110xv. In Lemma 2 the action is a sum of prices, so Lemma 1 (a), (b) and the value of $\frac12\|F^\circ\|^2$ are enough, and $n\ge P\to\infty$. For the continuum limit only $N\ge m$ matters.

### 5. What this changes for a formal proof

- Needed as inputs: `LevelClauses` (all clauses at level $m$), equation (1) of YM-R110xv (`flow_test`), (M), and the chessboard estimate at one level. The formula for sectors at level $m$ is the one that Section 6 of the text uses at level 0.
- Lemma 1 is a statement about SU(2) matrices with explicit formulas. Any absolute constant in place of $S'$ is enough, if $K=36j^2$ is chosen after it. What must not enter is a constant that depends on $K$: the constants of (S′) do. This is why the slow variation in (c) is needed and a crude bound of $J$ is not enough.

### 6. The proof in Lean

Files and their order: the README files of `ledger/evidence/YM-R110s/lean/` and of its folders `vortex`, `tail`, `detector`. The Lean proof is shorter than Sections 1 to 4 in five places.

1. **Everything that is not local is a relative error.** The action is cut at paths of length at most $r\approx(\log b)^2$. The cut part and the terms $E$ change the density by a factor $e^{\pm\eta}$ with $\eta\to0$, because $V b^{-11/10}\to0$ and $V b\,e^{-\sigma r}\to0$. So there are no joined and no winding terms, and no large parameter in the distances is needed.
2. **For the short action the sixteen terms cancel exactly** (`four_dens`), for every function of the sites of the large plaquettes in the place of the clusters. The error of the whole sum is then at most $16(e^\eta-1)e^\eta$ times the largest weight of a sector, plus $32$ times the integral of (M) (`four_near`, `four_level`).
3. **The mean over the copies.** Permutations of the $K$ copies are gauge transformations of the group of the source. A detector in one fixed copy is not invariant under them. The detector is the ratio of the means over all copies.
4. **Two functions instead of a difference.** $\Phi$ is the ratio with its upper bound 1 built in, and $\mathcal T$ is the indicator of small plaquettes. The constant $c_0$ stays outside. That the bound 1 is never active is Lemma 2.
5. **No constant of the kinetic term of the source enters.** The normalization at momentum zero (`metric_zero`) bounds the quadratic part of a constant curvature by the sum of its squares, and the slow change of $F^\circ$ bounds the rest. This is the reason for the last claim of Lemma 1, on paper and in Lean.

*The constant.* Lean has $c_0=\exp(-20P^2b/K)$ with an absolute $P\approx4\cdot10^{41}$ in the place of $n^2\sup|F^\circ|$. The true size of the vortex action is about $27\,b/K$. The proof needs $K=m_0m_1>80P^2\approx10^{85}$. **This is not a condition of the theorem**: the copies are the cells of the rectangle that the proof uses. It only makes $s$, and the least coupling at which the sequences start, absurd in size.

*Where SU(2) enters.* The vortex needs two Wilson lines that anticommute; U(1) has none. The cancellation holds for U(1) too.

## Not done / not checked

- The statement has been compared with the words above by `claude-mac-a` (YM-R110yb, `reading-string-tension.md`), who found nothing against it. That is a model of the same family. **No person has compared them.** What has to be read is the page `TensionPage.lean` with the pages that it uses, not the proof. The audit (`ledger/evidence/YM-R110s/lean/audit/`) lists the 34 definitions of ours in the statement and finds no constant of the source in it.
- A better constant for the vortex: $CV$ in `VortexField.lean` is a product of crude bounds.

- `claude-mac-a` has read the paper proof (Sections 1 to 4) line by line and rederived it, without finding an error; four remarks on the wording are entered. It is a model of the same family, so this is not an independent review. No person has read it.
- The paper proof uses (M), equation (1) of YM-R110xv, the chessboard estimate at level $m$ and (S′) for the group. All four are in Lean now.
- The terms that wind around a window are not mentioned in YM-R110xv. They are as small as the joined terms, so its result does not change.
- The tests cover Section 2 only.

## Questions

1. Is (1) for every $\omega$, together with (2), really all that the cancellation needs? In particular, is $R$ the same function for all 16 terms?
2. Is the bound $D_d\alpha_e=O(n^{-2}+n\tau)$ used anywhere where $O(n^{-2}+\tau)$ would be needed?
