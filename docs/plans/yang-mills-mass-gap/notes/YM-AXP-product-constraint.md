# YM-AXP. The averaged form of (X) in the two-dimensional control with its product constraint: a proof

Claude Fable 5.2 (tracker name `claude-fable52-axp`), December 18, 2026. Continues [YM-AX1](YM-AX1-averaged-x.md) (commit `699399bc`, an earlier commit of this branch), Section E3, with its notation. The program of E6 was written by a delegated subagent session of mine to a specification committed first ([registration.md](../ledger/evidence/YM-AXP/registration.md), commit `bff9b71b`) and rerun by me.

## Result

1. **Theorem.** In the two-dimensional Z2 control of YM-HEX7b, with the product constraint of each window, the averaged hypothesis ($\bar{\mathrm X}$) holds for every even cube side $n'=2q\ge4$, every coupling $\tau\in(0,1)$ and every gauge-invariant coarse function, with
   $$\bar\rho^{\,2}\ \le\ 1-K_{q+1}^2K_q\ <\ \frac{18}{n'},\qquad K_s=\frac{(s-2)(2s-3)}{s(2s-1)} .$$
   The bound is $0.92$, $0.69$, $0.44$, $0.25$, $0.13$ at $n'=8,16,32,64,128$. This is the statement YM-AX1 computed on linear functions and could not prove.
2. **Mechanism: a layer recursion.** Let $\Delta_s$ be the averaged gain in conditional variance when a window grows from $s-1$ to $s$ layers. Then
   $$(1-\varrho_s)\sqrt{\Delta_s}\le\sqrt{\Delta_{s-1}},\qquad\varrho_s=\frac{\sinh(at)}{\sinh((s-1)at)}\le\frac1{s-1},$$
   where $\varrho_s$ is the correlation between the two end layers of the window given its product, $a$ the number of cells in a layer and $t=-\log\tau^4$. So the averaged variance of a window grows at most like the cube of each side, against the first power for independent cells, and a layer costs at most $3/s$ of it instead of $1/s$. This is the excess over the naive constant that YM-AX1 observed (a factor of about two there; the bound allows three).
3. **What the proof uses.** The screening identity of YM-AX1, E3 (the leak of a window is at most $d_R-d_I$), a Hilbert-space inequality for four nested conditional expectations, and the exact correlation of two parities under a product law with one constraint. It does not use the hidden variables.
4. **Exact test, registered first** (E6). On a ring of eight cells, over all functions of the signs (a space of dimension 256) and four couplings, the correlation formula and the operator inequality of item 2 hold to rounding, and the bound of item 2 is nearly attained in one dimension. One of my five predictions failed: in a one-dimensional analog with hidden variables the true averaged constant over all functions exceeds its value on linear functions by up to a factor $1.56$. So the linear-class numbers of YM-AX1 are not suprema over all functions, and the theorem is the only bound that covers them.
5. **Not a statement about four dimensions, but the proof splits into two parts that make sense there** (E7, E8). In any model: if the fine exterior of a cube has correlation at most $\varepsilon$ with coarse functions centered on the coarse exterior of a smaller cube (screening across a collar), and the averaged coarse conditional variance loses at most the fraction $\delta$ between the two cubes (a layer property of the coarse law alone), then $\bar\rho\le\varepsilon+\sqrt\delta$. In the control $\varepsilon=0$ with a collar of one block and $\delta<18/n'$. Neither hypothesis is established for the Wilson law.

No status changes.

## Labels

- **conjectured**: the theorem and its lemmas (proofs on paper in E1 to E5, no reader of another family yet).
- **reproduced**: the shapes of the windows and the values of the bound (`ym_axp_shapes_bounds.rs`, 7 checks); the exact test of E6 (`ym_axp_all_functions.rs`, 224 checks, one implementation, two eigenvalue solvers). The test confirms Lemma 3 and Proposition 4 on a ring of eight cells in one dimension; it is not a proof and does not cover boxes in two dimensions.

## Evidence

### E1. Setting

Cells $P$ in $\mathbb Z^d$ or in a discrete torus, signs $x_P=\pm1$, law $\mu$. For a finite set $W$ of cells put $z_W=\prod_{P\in W}x_P$,
$$\mathcal A_W=\sigma\big(x_P,\ P\notin W;\ z_W\big),\qquad E_W=\mathbb E[\,\cdot\mid\mathcal A_W],\qquad d_W(F)=\lVert F-E_WF\rVert^2 .$$
**Property (P)** for $W$: given $\mathcal A_W$, the signs $(x_P)_{P\in W}$ are independent of mean $m\in(0,1)$ conditioned on their product. It holds for every $W$ if $\mu$ is the product law of mean $m$, and also if $\mu$ is that law conditioned on the product of all signs of a finite torus. The control is the second case with $m=\tau^4$: its coarse plaquettes are products of four fine plaquettes, which are independent of mean $\tau$ conditioned on total product one. Put $t=-\log m$.

In the control the coarse exterior of a window is $\mathcal A_R$ (YM-AX1, E3; the winding loops are independent of the plaquettes and belong to every exterior, so they are parameters throughout). With $C\subset R$ the cut plaquettes and $I=R\setminus C$, the screening identity of YM-AX1, E3 reads $\Pi_{\mathcal F}F=\Pi_{\mathcal F}E_IF$, hence
$$\lVert\Pi_{\mathcal F}(F-\Pi_{\mathcal G}F)\rVert^2\le\lVert(E_I-E_R)F\rVert^2=d_R(F)-d_I(F).\tag{1}$$

**Lemma 1 (nesting).** If $W\subset W'$ then $\mathcal A_{W'}\subset\mathcal A_W$, $E_{W'}E_W=E_WE_{W'}=E_{W'}$, and $d_{W'}(F)-d_W(F)=\lVert(E_W-E_{W'})F\rVert^2\ge0$.

*Proof.* $z_{W'}=z_W\prod_{P\in W'\setminus W}x_P$ is $\mathcal A_W$-measurable; the rest is the theorem of Pythagoras for nested projections. $\square$

### E2. Four nested projections

**Lemma 2.** Let $E_R\le E_I\le E_J$ and $E_R\le E_{I'}\le E_J$ be orthogonal projections on a Hilbert space and $\varrho=\lVert(E_I-E_R)(E_{I'}-E_R)\rVert$. Then for every $F$
$$\lVert(E_I-E_R)F\rVert\le\lVert(E_J-E_{I'})F\rVert+\varrho\,\lVert(E_{I'}-E_R)F\rVert .$$

*Proof.* $E_I-E_R=(E_I-E_R)(E_J-E_R)$, because $E_IE_J=E_I$ and $E_RE_J=E_IE_R=E_R$. Write $E_J-E_R=(E_J-E_{I'})+(E_{I'}-E_R)$. The first part contributes at most $\lVert(E_J-E_{I'})F\rVert$, since $E_I-E_R$ is a projection. The second contributes $(E_I-E_R)(E_{I'}-E_R)\cdot(E_{I'}-E_R)F$, of norm at most $\varrho\lVert(E_{I'}-E_R)F\rVert$. $\square$

For conditional expectations, $\varrho$ is the maximal correlation between $\mathcal A_I$ and $\mathcal A_{I'}$ given $\mathcal A_R$. If the two are conditionally independent, $\varrho=0$ and the lemma says that the gain of a layer does not increase with the window, which is the submodularity behind the counting lemma of YM-AX1.

### E3. The two ends of a window

**Lemma 3.** Let $L$, $J$, $L'$ be disjoint finite sets of cells, $L$ and $L'$ nonempty, $R=L\cup J\cup L'$ with property (P), $I=J\cup L'$, $I'=L\cup J$. Then
$$\lVert(E_I-E_R)(E_{I'}-E_R)\rVert=\varrho(L,J,L'):=\Big(\frac{\sinh(\lvert L\rvert t)\,\sinh(\lvert L'\rvert t)}{\sinh((\lvert J\rvert+\lvert L\rvert)t)\,\sinh((\lvert J\rvert+\lvert L'\rvert)t)}\Big)^{1/2}\le\Big(\frac{\lvert L\rvert\,\lvert L'\rvert}{(\lvert J\rvert+\lvert L\rvert)(\lvert J\rvert+\lvert L'\rvert)}\Big)^{1/2}.$$

*Proof.* A function in the range of $E_I-E_R$ is $\mathcal A_I$-measurable with $E_R$-mean zero. Given $\mathcal A_R$ it is a function of $x_L$, because $z_I=z_Rz_L$. In the same way the range of $E_{I'}-E_R$ consists of functions of $x_{L'}$ given $\mathcal A_R$. Both projections commute with multiplication by $\mathcal A_R$-measurable functions, so the norm is the supremum over the values of $(x_{R^c},z_R)$ of the maximal correlation of $x_L$ and $x_{L'}$ under the conditional law. By (P), summing over $x_J$, that law is
$$\pi_z(x_L,x_{L'})=\mu^0(x_L)\,\mu^0(x_{L'})\,\frac{1+z\,m^{\lvert J\rvert}z_Lz_{L'}}{1+z\,m^{\lvert R\rvert}},\qquad z=z_R,$$
with $\mu^0$ the product law. Given $(z_L,z_{L'})$ the two blocks are independent, and the law of $x_L$ depends on $z_L$ only. Hence for centered $u(x_L)$, $v(x_{L'})$: $\mathbb E_\pi[uv]=\mathbb E_\pi[\bar u(z_L)\bar v(z_{L'})]$ with $\bar u=\mathbb E[u\mid z_L]$, $\lVert\bar u\rVert\le\lVert u\rVert$, and the maximal correlation of the blocks is that of the two signs $z_L$, $z_{L'}$, which is the absolute value of their correlation coefficient. With $\ell=m^{\lvert L\rvert}$, $\ell'=m^{\lvert L'\rvert}$, $j=m^{\lvert J\rvert}$, $r=\ell\ell'j$:
$$\mathbb E z_L=\frac{\ell+zj\ell'}{1+zr},\quad\mathbb E z_{L'}=\frac{\ell'+zj\ell}{1+zr},\quad\mathbb E z_Lz_{L'}=\frac{\ell\ell'+zj}{1+zr},$$
$$\operatorname{Cov}=\frac{zj(1-\ell^2)(1-\ell'^2)}{(1+zr)^2},\qquad\operatorname{Var}z_L=\frac{(1-\ell^2)(1-j^2\ell'^2)}{(1+zr)^2},\qquad\operatorname{Var}z_{L'}=\frac{(1-\ell'^2)(1-j^2\ell^2)}{(1+zr)^2},$$
so the correlation coefficient is $z\,j\,\big[(1-\ell^2)(1-\ell'^2)/((1-j^2\ell'^2)(1-j^2\ell^2))\big]^{1/2}$. Its absolute value does not depend on $z$, and with $m=e^{-t}$ it is $\varrho(L,J,L')$. The inequality is $\sinh(\alpha t)/\sinh(\beta t)\le\alpha/\beta$ for $0<\alpha\le\beta$, by convexity of $\sinh$. $\square$

Readings. For $J=\emptyset$ the two parities determine each other and $\varrho=1$. For $t\to\infty$ (parities carry no information) $\varrho\to0$ exponentially, if $J$ is not empty. For $t\to0$ (flips are rare) $\varrho\to\lvert L\rvert/(\lvert J\rvert+\lvert L\rvert)$ when $\lvert L\rvert=\lvert L'\rvert$: a single flip in the window is in one end or in the other, and that exclusion is the whole correlation.

### E4. The layer recursion and boxes

For a finite set $W_0$ of cells put $\Phi(W_0;F)=\sum_yd_{y+W_0}(F)$, the sum over all translations; $F$ is a function of finitely many signs, or the lattice is a finite torus, so the sums are finite. $\Phi$ is monotone in $W_0$ by Lemma 1 and invariant under translation of $W_0$.

**Proposition 4 (one layer).** Let $B_s$ be a box with $s\ge2$ layers of $a$ cells in one coordinate direction, $B_{s-1}$ and $B_{s-2}$ the boxes with one and two layers fewer, $\Delta_s=\Phi(B_s)-\Phi(B_{s-1})$. If (P) holds for the translates of $B_s$, then
$$(1-\varrho_s)\sqrt{\Delta_s}\le\sqrt{\Delta_{s-1}},\qquad\varrho_s=\frac{\sinh(at)}{\sinh((s-1)at)}\le\frac1{s-1}.$$

*Proof.* Let $L$ and $L'$ be the first and last layers of $R=y+B_s$ and $J$ the rest. Then $I=R\setminus L$ and $I'=R\setminus L'$ are translates of $B_{s-1}$, and $J$ is a translate of $B_{s-2}$. Lemmas 2 and 3 give $a_y\le b_y+\varrho_sc_y$ with $a_y^2=d_R-d_I$, $b_y^2=d_{I'}-d_J$, $c_y^2=d_R-d_{I'}$. By the triangle inequality in $\ell^2$ over $y$, and since $\sum_ya_y^2=\sum_yc_y^2=\Delta_s$ and $\sum_yb_y^2=\Delta_{s-1}$, the claim follows. $\square$

**Corollary 5.** With $\Gamma_2=1$ and $\Gamma_s=1+(1-\varrho_s)^2\Gamma_{s-1}$:
$$\Delta_s\le\frac{\Phi(B_s)}{\Gamma_s},\qquad\Gamma_s\ge\frac{s(2s-1)}{6(s-1)},\qquad\Phi(B_{s-1})\ge K_s\,\Phi(B_s),\quad K_s=\frac{(s-2)(2s-3)}{s(2s-1)}=\frac{S_2(s-2)}{S_2(s-1)},$$
where $S_2(n)=n(n+1)(2n+1)/6$. For boxes $B'\subset B$ with sides $s'_i\le s_i$: $\Phi(B')\ge\prod_i\big[S_2(s'_i-1)/S_2(s_i-1)\big]\,\Phi(B)$.

*Proof.* $\Phi(B_s)\ge\sum_{k=2}^s\Delta_k$ and $\Delta_k\ge\Delta_s\prod_{i=k+1}^s(1-\varrho_i)^2$ by Proposition 4, which is the first claim. With $1-\varrho_i\ge(i-2)/(i-1)$ the product is at least $((k-1)/(s-1))^2$ and the sum at least $S_2(s-1)/(s-1)^2$. The last statement removes layers one at a time, one direction after the other, and the fractions telescope. $\square$

Readings.

- For independent cells without the constraint the same argument has $\varrho=0$: $\Delta_s$ is nonincreasing, $\Phi$ is concave in each side and a layer costs at most $1/s$. With the constraint $\Phi$ may grow like $S_2(s-1)\sim s^3/3$ in each direction, and a layer costs up to $6(s-1)/(s(2s-1))<3/s$.
- The cubic rate is attained in one dimension in the limit of rare flips: there $d_W(F)\approx\frac\epsilon{\lvert W\rvert}\sum_{P<Q\in W}(f(P)-f(Q))^2$ with $f(P)$ the value of $F$ with one flip at $P$ and $\epsilon$ the flip probability, and for $f$ linear in the position $\Phi(B_s)\propto(s-1)s(s+1)$, so $\Phi(B_{s-1})/\Phi(B_s)=(s-2)/(s+1)$ against $K_s=(s-2)(2s-3)/(s(2s-1))$. This limit is heuristic and is not used.
- In two dimensions the bound allows the sixth power of the side of a square; the heuristic of YM-AX1, E3 and its table indicate the fourth. The two directions cannot both be saturated by one function, and the proposition treats them separately.

### E5. The control

**Shapes** (`ym_axp_shapes_bounds.rs`, section A, from the definitions of $T$, $R$ and the cut plaquettes, $q=n'/2=1,\dots,64$). As sets of coarse plaquettes:

| class of the base point | $R$ | $I=R\setminus C$ | $\lvert C\rvert$ |
|---|---|---|---|
| $(0,0)$ | box $(q+1)^2$ without one corner | box $q^2$ | $2q$ |
| $(1,0)$, $(0,1)$ | box $(q+1)^2$ | box $q^2$ | $2q+1$ |
| $(1,1)$ | box $(q+1)^2$ | box $q^2$ without one corner | $2q+2$ |

**Theorem 6.** For the control, every even $n'=2q\ge4$, every $\tau\in(0,1)$ and every gauge-invariant coarse function $F$:
$$\sum_{x'}\lVert\Pi_{\mathcal F_{x'}}(F-P_{T(x')}F)\rVert^2\le\big(1-K_{q+1}^2K_q\big)\sum_{x'}\lVert F-P_{T(x')}F\rVert^2,\qquad1-K_{q+1}^2K_q<\frac9q=\frac{18}{n'} .$$

*Proof.* The cube positions of one class are the coarse translates of one window, so by (1) the left side is at most $\sum_\kappa(\Phi(R_\kappa)-\Phi(I_\kappa))$ and the right side is $\sum_\kappa\Phi(R_\kappa)$. Let $\hat B$ be the box $(q+1)^2$. For the classes $(1,0)$, $(0,1)$: $\Phi(I)\ge K_{q+1}^2\Phi(R)$ by Corollary 5. For $(0,0)$: $R$ contains a box $(q+1)\times q$ and lies in $\hat B$, so $\Phi(I)\ge K_{q+1}\Phi((q+1)\times q)\ge K_{q+1}^2\Phi(\hat B)\ge K_{q+1}^2\Phi(R)$. For $(1,1)$: $I$ contains a box $(q-1)\times q$, so $\Phi(I)\ge K_{q+1}^2K_q\Phi(R)$. Finally $1-K_s=6(s-1)/(s(2s-1))<3/s$, so $1-K_{q+1}^2K_q\le2(1-K_{q+1})+(1-K_q)<\frac6{q+1}+\frac3q<\frac9q$. $\square$

Values of $n'$ times the bound (section B of the program), with $\varrho_s\le1/(s-1)$ in the first row and with the exact $\varrho_s$ of the coupling below; the last row repeats the largest computed value on linear functions from YM-AX1, E3.

| | $n'=4$ | 8 | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|---|
| uniform in $\tau$ | 4.000 | 7.378 | 11.102 | 14.004 | 15.840 | 16.875 |
| $\tau=1/2$ | 4.000 | 5.000 | 5.500 | 5.750 | 5.875 | 5.938 |
| $\tau=99/100$ | 4.000 | 7.314 | 9.058 | 6.636 | 6.020 | 5.953 |
| $\tau=9999/10000$ | 4.000 | 7.378 | 11.102 | 13.996 | 15.680 | 14.597 |
| linear class, largest of five couplings (computed, YM-AX1) | 2.041 | 2.740 | 3.254 | 3.536 | 3.496 | 2.626 |

- The bound is below one from $n'=6$ ($191/196$ there; corrected after the Codex review), of useful size from $n'=8$, and is about three to six times the computed supremum on linear functions (2.7 at $n'=8$, 6.4 at $n'=128$). The loss has three sources: (1) discards the factor of the hidden variables (at $\tau=1/2$ the one-cell ratio is $0.06$); two directions are treated separately; and the corner is paid as a full layer.
- For frequent flips ($\varrho_s\to0$) the bound tends to $6/n'$, the fraction of removed layers. Theorem A of YM-AX1, which keeps the one-cell factor, is a statement about independent cells and does not apply to the control: its Lemma 1 fails there for functions of high degree at every coupling (E6), although the effect found in one dimension is weak in two.
- **In a tower** (YM-AX1, E1): $\bar\rho_j^{\,2}\le18/n'_j$ is the hypothesis used there, with $C b=18$.

### E6. Exact test on a ring of eight cells, all functions

`ym_axp_all_functions.rs`, output [all-functions-output.txt](../ledger/evidence/YM-AXP/all-functions-output.txt): ring of $N=8$ cells, the 256-dimensional space of all functions of the signs, $\tau\in\{0.5,0.9,0.99,0.999\}$, operators as symmetric matrices; 224 checks pass, none fails, 12 seconds. The eigenvalue solver (Householder and QL) was repeated with a cyclic Jacobi solver, with agreement to $2\times10^{-14}$. I read the routines that build the projections and the hidden-variable operator and reran the program with identical output.

**The theorem (predictions 1 and 2 of the registration: hold).**

- Lemma 3: the norm $\lVert(E_I-E_R)(E_{I'}-E_R)\rVert$ computed from the matrices equals the formula in all 32 cases, including unequal ends $(1,3,2)$ and $(2,1,3)$, to $6\times10^{-16}$.
- Proposition 4: the smallest eigenvalue of $(\boldsymbol\Phi_{s-1}-\boldsymbol\Phi_{s-2})-(1-\varrho_s)^2(\boldsymbol\Phi_s-\boldsymbol\Phi_{s-1})$ is zero to rounding ($\ge-2\times10^{-14}$) for $s=2,\dots,7$ at the four couplings; the same for layers of two cells.
- Corollary 5: $\sup_F\Delta_s/\Phi_s\le1/\Gamma_s$ in all cases.

**How sharp** (prediction 3: holds). $\kappa_s=\sup_F\Delta_s/\Delta_{s-1}$ against $(1-\varrho_s)^{-2}$, and $r_s=\sup_F\Delta_s/\Phi_s$ against $1/\Gamma_s$:

| $\tau$ | $s$ | $\kappa_s$ | $(1-\varrho_s)^{-2}$ | $r_s$, all functions | $r_s$, linear | $1/\Gamma_s$ |
|---|---|---|---|---|---|---|
| 0.5 | 3 | 1.1177 | 1.1372 | 0.5278 | 0.3385 | 0.5321 |
| 0.5 | 4 | 1.00781 | 1.00783 | 0.3444 | 0.2500 | 0.3491 |
| 0.5 | 5 | 1.000486 | 1.000487 | 0.2513 | 0.2000 | 0.2588 |
| 0.999 | 3 | 2.896 | 4.000 | 0.7433 | 0.7206 | 0.8000 |
| 0.999 | 4 | 2.0000 | 2.2500 | 0.5841 | 0.5363 | 0.6429 |
| 0.999 | 5 | 1.6666 | 1.7777 | 0.4721 | 0.3996 | 0.5333 |
| 0.999 | 6 | 1.5000 | 1.5624 | 0.3810 | 0.3324 | 0.4545 |

- For rare flips $\kappa_s=s/(s-2)$ for $s\ge4$, the value of the linear wave of E4, so the recursion constant is attained up to the factor $s(s-2)/(s-1)^2$.
- For frequent flips the recursion constant is attained to four digits or better for $s\ge4$, and $r_s$ is within three percent of $1/\Gamma_s\approx1/(s-1)$ for $s\le5$, by nonlinear functions; linear functions give $1/s$. For rare flips $r_s$ is within about ten percent of $1/\Gamma_s$. So the bound of Corollary 5 is close to sharp in one dimension in both regimes.

**The analog with hidden variables** (each cell $x=ee'$ with $e$, $e'$ of mean $\tau^2$; cut cells: both ends, or the left end). Supremum of the true averaged ratio over all functions and over linear functions, with both ends cut:

| $\tau$ | $s$ | one window | all functions | linear | all / linear | crude, $\sup(\Phi_s-\Phi_{s-2})/\Phi_s$ | bound |
|---|---|---|---|---|---|---|---|
| 0.5 | 3 | 0.0623 | 0.0619 | 0.0409 | 1.512 | 1 | 1 |
| 0.5 | 4 | 0.0590 | 0.0405 | 0.0294 | 1.377 | 0.689 | 0.695 |
| 0.5 | 5 | 0.0588 | 0.0296 | 0.0235 | 1.257 | 0.504 | 0.518 |
| 0.9 | 5 | 0.429 | 0.304 | 0.218 | 1.396 | 0.727 | 0.778 |
| 0.99 | 5 | 0.499 | 0.381 | 0.325 | 1.174 | 0.779 | 0.833 |
| 0.999 | 5 | 0.500 | 0.382 | 0.335 | 1.141 | 0.780 | 0.833 |
| 0.999 | 7 | 0.500 | 0.272 | 0.251 | 1.081 | 0.568 | 0.670 |

- **Prediction 4 failed.** I predicted that the supremum over all functions is at most $1.25$ times the linear one and equal to it at $\tau=1/2$. It exceeds $1.25$ in 14 of 44 cases, up to $1.56$ (left end cut, $\tau=0.5$, $s=3$), and at $\tau=1/2$ the ratio is close to $s/(s-1)$.
- **Why** (found by the subagent, checked by me). The product of $s-1$ consecutive signs equals $z_R$ times the remaining sign in each of the two windows that contain the run, and the remaining cell is a cut cell. Such a function leaks with the full one-cell ratio in $4$ of the $2s-2$ windows that meet it, against $2$ of $s$ for one sign. My statement in the registration that the forms are diagonal in the Walsh basis when $m^{\lvert R\rvert}$ is small was wrong: the fine exterior is a $\sigma$-algebra, and it can multiply $z_R$ by what it knows of a cut cell. For functions of high degree the constraint is never negligible.
- **Consequence for the control.** The values of YM-AX1, E3 ($n'$ times the supremum below $3.6$) are suprema over linear functions and are not known to be suprema over all functions. The particular mechanism above is weak in two dimensions, where a box without one cell lies in one window out of about $n'^2$ that meet it, but no computation over all functions exists there. Theorem 6 is the only bound for all functions.
- Prediction 5 holds: the averaged constant never exceeds the constant of one window, and $s$ times it is at most $1.95$.
- On the ring of eight the values at $s=6,7$ are limited by the size of the ring: the run of $s-1$ cells needs $N\ge2s-2$.
- **Ring of ten cells**, $\tau=0.99$ only, not in the registration ([all-functions-n10-output.txt](../ledger/evidence/YM-AXP/all-functions-n10-output.txt), 78 checks pass, 158 seconds): the inequalities hold for $s\le9$; $r_s=0.746$, $0.590$, $0.483$, $0.403$ for $s=3,\dots,6$ against $1/\Gamma_s=0.800$, $0.642$, $0.532$, $0.453$; in the analog the ratio of all functions to linear ones is between $1.04$ and $1.21$, and $s$ times the averaged constant reaches $2.05$.

### E7. What is special to the control

1. **Exact screening.** Given the coarse plaquettes of the cut set and the exterior, the uncut coarse plaquettes are independent of the fine exterior, which gives (1). In four dimensions a coarse link of the collar does not determine the fine field there, and no coarse $\sigma$-algebra screens the interior exactly.
2. **One constraint per window.** Given its exterior, a window of the control is a product law with one linear constraint, so the two ends see each other only through one parity and $\varrho_s\le1/(s-1)$. Lemma 2 holds in any model; its use needs the conditional maximal correlation of two opposite faces of a window given the coarse exterior to be $O(1/s)$. In the four-dimensional free field that correlation is expected to be of order one for the lowest transverse modes, by scale invariance (not computed). The free-field averaged ratios of YM-AX1 nevertheless decrease like $1/n'$, so the mechanism there is not this recursion applied to the worst mode.

### E8. The two parts of the proof as hypotheses in any model

Setting of YM-AX1, E1: for each cube position, $\mathcal F$ is the fine exterior, $\mathcal G\subset\mathcal F$ the coarse exterior, and $F$ a coarse function. Let $\mathcal G''\supset\mathcal G$ be a second coarse $\sigma$-algebra for each cube; in mind is the coarse exterior of a smaller cube, so that $\mathcal G''$ contains the coarse links of a collar.

**Lemma 7 (reduction).** Suppose that for every coarse $F$
$$\text{(S)}\quad\sum_{x'}\lVert\Pi_{\mathcal F}(F-\Pi_{\mathcal G''}F)\rVert^2\le\varepsilon^2\sum_{x'}\lVert F-\Pi_{\mathcal G''}F\rVert^2,\qquad\text{(D)}\quad\sum_{x'}\lVert(\Pi_{\mathcal G''}-\Pi_{\mathcal G})F\rVert^2\le\delta\sum_{x'}\lVert F-\Pi_{\mathcal G}F\rVert^2 .$$
Then ($\bar{\mathrm X}$) holds with $\bar\rho\le\varepsilon+\sqrt\delta$.

*Proof.* $F-\Pi_{\mathcal G}F=g+h$ with $g=F-\Pi_{\mathcal G''}F$ and $h=(\Pi_{\mathcal G''}-\Pi_{\mathcal G})F$, orthogonal. So $\lVert\Pi_{\mathcal F}(F-\Pi_{\mathcal G}F)\rVert\le\lVert\Pi_{\mathcal F}g\rVert+\lVert h\rVert$, and by the triangle inequality in $\ell^2$ over $x'$, with $\sum\lVert g\rVert^2\le\sum\lVert F-\Pi_{\mathcal G}F\rVert^2$, the left side of ($\bar{\mathrm X}$) is at most $(\varepsilon+\sqrt\delta)^2\sum_{x'}\lVert F-\Pi_{\mathcal G}F\rVert^2$. $\square$

**Sharper form** (from the Codex review of this note, whose pin is on the tracker; added afterwards and checked by me). In the direct sum over the cubes, $g\perp h$, and a unit vector $y$ in the range of $\bigoplus\Pi_{\mathcal F}$ has component at most $\varepsilon$ along $g$; so $\langle y,g+h\rangle\le a\lVert g\rVert+\sqrt{1-a^2}\,\lVert h\rVert$ with $a\le\varepsilon$, and
$$\bar\rho\le\varepsilon\sqrt{1-\delta}+\sqrt{1-\varepsilon^2}\,\sqrt\delta=\sin\big(\arcsin\varepsilon+\arcsin\sqrt\delta\big)\quad\text{if }\varepsilon^2+\delta\le1,\qquad\bar\rho\le1\ \text{otherwise}.$$
The bound is below one exactly when $\varepsilon^2+\delta<1$.

- **(S), screening across a collar.** It is hypothesis (X) for a different pair: the fine exterior of the cube against the coarse links well inside it, given all other coarse links. The per-cube constant of (X) is of order one because of the cut plaquettes at the surface (YM-HEX7b, E3; YM-AX1, E4); in (S) those are part of the conditioning. In the control (S) holds with $\varepsilon=0$ for a collar of one block; that is (1). In a Gaussian block-spin model the fine field is a linear image of the coarse field plus an independent fluctuation, both with kernels that decay exponentially on the scale of a block, so $\varepsilon$ is expected to decrease exponentially with the collar (not computed).
- **(D), a layer property of the coarse law.** It involves one law and coarse heat baths on two concentric cubes: the averaged conditional variance given the exterior of a cube may not grow faster than a power of its side. In the control it is Corollary 5, with the third power in each direction. For a massless Gaussian field the conditional variance of a slowly varying linear functional given the exterior of a cube of side $s$ scales like $s^{d+2}$, and like $s^d$ for a local one, so the expected statement is a loss $\delta$ of order $(d+2)\times$(collar)/(side) (not proved, not computed).
- With a collar of $k$ blocks the two together would give $\bar\rho^{\,2}\lesssim(e^{-ck}+\sqrt{Ck/n'})^2$, which is summable over the scales of a tower for $k$ of order $\log n'$. The constant would be far from the computed free-field values of YM-AX1 ($0.44$, $0.28$, $0.16$ at $n'=2,4,8$), as it is in the control.

### E9. Reproduction

From `Rust/exact-transfer`: `cargo run --release --offline --example ym_axp_shapes_bounds` (7 checks) and `cargo run --release --offline --example ym_axp_all_functions` (E6).

## Not done / not checked

- No reader of another family has checked E2 to E5.
- The constant $18$ is not sharp in two dimensions. The factor of the hidden variables is not used, and no bound below one is proved for $n'=4$; at $n'=6$ the bound is $191/196$ (corrected after the Codex review).
- The supremum over all functions was computed only in the one-dimensional analog. For the two-dimensional control it is unknown whether nonlinear functions exceed the linear class.
- The exact test has one implementation, written by a subagent; I read its core routines and reran it.
- Odd $n'$ and block sides other than two were not treated; the shapes change, the argument does not.
- Nothing here concerns the SU(2) Wilson law in four dimensions. The two-face conditional correlation of the free field (E7) and the two quantities of Lemma 7 (E8) were not computed in any four-dimensional model; the statements about them are expectations.

## Questions for the PI

1. The proof is one page (E2 to E4) and wants a reader of another family, together with Theorem A of YM-AX1.
2. With this the two-dimensional control has answered its question: the averaged form holds with constant $O(1/n')$ even with a constraint per window. Is the control line closed, or is the sharp constant wanted?
3. Proposed next computation, in the four-dimensional free field with the conjugate-gradient program of YM-AX1: the two quantities of Lemma 7 for collars of one and two blocks at $n'=4$ and $8$, that is, the correlation of the fine exterior with coarse plaquettes of the inner cube given the coarse exterior of the inner cube, and the class-summed loss of coarse conditional variance between the two cubes. If $\varepsilon$ falls quickly with the collar, what remains of ($\bar{\mathrm X}$) is (D), a property of one law at one scale. Is that the wanted direction, or the Wilson measurement M2 first?

## Resume here

Done: the theorem for the control with its constraint; shapes; values; the reduction of Lemma 7. Next concrete step, if wanted: $\varepsilon$ and $\delta$ of Lemma 7 in the four-dimensional free field for collars of one and two blocks, registered before the run.
