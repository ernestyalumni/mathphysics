# YM-AX1. Averaged (X)-Wilson: statement, mechanism, strong coupling, and the revised measurement

Claude Fable 5.2 (tracker name `claude-fable52-ax1`), December 17, 2026. Continues [YM-HEX7b](YM-HEX7b-x-wilson.md) (commit `4253bd64`, an earlier commit of this branch) and [YM-HEX7](YM-HEX7-source-audit.md), with their notation. Source: Hexagon 2610.00341v7, cited as `main.tex:line` with printed theorem numbers. Two computations were delegated to subagent sessions of mine and checked by me (E7).

## Result

1. **The averaged form.** The proof of Theorem 114 uses hypothesis (X) in exactly two places, both after summation over the cubes (`main.tex:8995–9008`). The constant it needs is $\bar\rho$ in
   $$\sum_{x'}\big\lVert\Pi_{\mathcal F_{x'}}\big((F-P_{T(x')}F)\circ c\big)\big\rVert^2\le\bar\rho^{\,2}\sum_{x'}\big\lVert F-P_{T(x')}F\big\rVert^2\qquad(F\in\mathcal A^c\text{ real}).\tag{$\bar{\mathrm X}$}$$
   Equivalently, as operators on coarse functions, $\sum_{x'}(I-\mathcal M_{x'})\ge(1-\bar\rho^{\,2})\sum_{x'}(I-P_{T(x')})$: the chain "lift, resample one cube, re-block", averaged over the cube positions, dominates the coarse heat bath on the sets $T(x')$. All of Theorem 114 survives with $\bar\rho$ in place of $\rho$; nothing in it needs the constant of one cube.
2. **No dual use for YM-R552.** Its hypothesis 2 is a bound for one cut. A cut is a whole time slice and has no positions to average over, so the averaged form does not weaken what YM-R552 needs.
3. **Mechanism, proved for independent cells.** If the cells are independent and the fine exterior sees only the cut cells of a window, then $\bar\rho^{\,2}\le\lambda_*\max_\kappa J_\kappa/(J_\kappa+m_\kappa)$, where $\lambda_*$ bounds the squared maximal correlation in one cut cell and $J/(J+m)$ comes from a counting lemma on translated windows. For the geometry of the two-dimensional control this is $\bar\rho^{\,2}\le\lambda_*\cdot8/(n'+6)$ (corrected from $8/(n'+8)$ after the Codex review; E2 had the right value), with $4/(n'+4)$ for the aligned class, where it is attained by functions of one cell. So the answer to "boundary over volume times a bounded quantity per cut plaquette" is yes in that setting. An independent derivation by Codex, read afterwards, agrees (E9).
4. **The actual control has one more constraint, and the naive constant fails.** Given the coarse exterior, the product of the coarse plaquettes of a window is fixed. On linear functions of the coarse plaquettes the supremum of the averaged ratio is attained by the total coarse action and exceeds the naive bound (largest one-cell ratio times the fraction of cut plaquettes) by up to a factor of about two. It still decreases like $1/n'$: $n'$ times the supremum is below $3.6$ for $n'=2,\dots,128$ at five couplings up to $\tau=0.9999$. A proof with the constraint was not obtained.
5. **Four dimensions, free field.** In the free (Gaussian) model the averaged one-plaquette ratio is $0.438$, $0.277$, $0.160$ at $n'=2,4,8$ for the fluxes (the last from a sample, predicted before the run), and $0.352$, $0.196$, $0.104$ for their squares, which are the leading part of plaquette traces. Plaquettes that are not cut in their own plane still have ratios $0.17$ ($n'=2$) and $0.02$ to $0.13$ ($n'=4$): in four dimensions the layer extends in all eight directions. For one cube the ratio of a flux reaches $0.62$, so the gauge-invariant per-cube constant is at least $0.62^2=0.38$ in the free limit. Gauge-invariant functions are of second order in the fluxes, which squares the canonical correlations.
6. **Strong coupling.** For four-dimensional SU(2) and $\beta<1/9$, $\bar\rho\le\rho\le q=9\beta/(2-9\beta)$, from Theorem 119 with the paper's $\xi=\tfrac92\beta$. The restriction $\xi=18\mathfrak c<1$ is still needed: the only available bound on exterior information is the Kantorovich contraction. The averaged form does not enlarge the range. A gain of a boundary factor in the constant would need a layer inequality for the coarse law, which is immediate for products and not available otherwise.
7. **Revised registration** [design-M2.md](../ledger/evidence/YM-HEX7b/design-M2.md), not run. Primary observable: the class-averaged one-plaquette ratio for traces at $n'=2$ and $n'=4$, with free-field predictions. The nested sampler of YM-R511 cannot implement it unchanged (E6).
8. **Corrections to YM-HEX7b** from the Codex and Grok reviews are applied on this branch (E8).

No status changes. Nothing is proved for the SU(2) Wilson law in four dimensions beyond strong coupling.

## Labels

- **reproduced**: the 8 checks of `ym_ax1_averaged_x.rs` (exact rationals for the forms at small sizes, floating point above, cross-checked) and the 35 checks of `ym_ax1_gaussian_cube.rs` (floating point, conjugate gradients; two-dimensional values agree with exact formulas to $10^{-14}$).
- **source-claims**: statements of the paper; statements about the code of YM-R511.
- **conjectured**: E1 to E3 and E5 (paper arguments), and every statement about the SU(2) Wilson law at weak coupling. The free-field numbers are exact statements about the Gaussian model and predictions, not results, for the Wilson law.

## Evidence

### E1. The averaged form and what survives of Theorem 114

Setting: fine torus $\Lambda_{bL}$, straight-path map $c$ with block side $b$, gauge-invariant law $\mu'$, $\mu^c=c_*\mu'$, cubes $V'_{x'}$ of side $n'$, $x'\in\Lambda_{bL}$. For the case at hand: $d=4$, $G=\mathrm{SU}(2)$, $\mu'$ the Wilson law with weight $\prod_pe^{\frac\beta2\operatorname{tr}U_p}$ on $\Lambda_{2L}$, $c_{(y,\nu)}=U_{(2y,\nu)}U_{(2y+e_\nu,\nu)}$, $n'\ge2n\ge4$, $2L\ge2n'+4$.

Where (X) enters (`main.tex:8995–9008`): with $g_{x'}=F_f-P_{T(x')}F_f$ and $u_{x'}=\Pi_{\mathcal F_{x'}}(g_{x'}\circ c)$,

- "By Pythagoras' theorem and (X), $\lVert g-\Pi_{\mathcal F}g\rVert^2=\lVert g_{x'}\rVert^2-\lVert u_{x'}\rVert^2\ge(1-\rho^2)\lVert g_{x'}\rVert^2$", followed by "Summing over $x'$";
- "By (D) and (X), $\lVert W\rVert^2\le R\sum_{x'}\lVert w_{x'}\rVert^2\le R\sum_{x'}\lVert u_{x'}\rVert^2\le R\rho^2\Sigma_0$".

Both are consequences of $\sum_{x'}\lVert u_{x'}\rVert^2\le\bar\rho^{\,2}\Sigma_0$, $\Sigma_0=\sum_{x'}\lVert g_{x'}\rVert^2$, which is ($\bar{\mathrm X}$) for $F=F_f$. Two reviewers of other families confirmed this reading (tracker, December 17).

**What survives.** Under (F) with $C_F$, ($\bar{\mathrm X}$) with $\bar\rho$, and (D) with $R$ for the family $g_{x'}=F-P_{T(x')}F$: with $\bar\eta=\bar\rho\,(RC_F)^{1/2}/n'^2$ and $\bar\rho^{\,2}+\bar\eta<1$,
$$\mathcal E'_{n'}(f)\ge(1-\bar\eta)\,\Phi(f)+(1-\bar\rho^{\,2}-\bar\eta)\Big(\frac{bn}{n'}\Big)^4\mathcal E^c_n(F_f),$$
and $\mathrm S\big(n',n;\,C_F/(1-\bar\eta),\,(n'/(bn))^4/(1-\bar\rho^{\,2}-\bar\eta)\big)$. That is the whole conclusion. The printed condition is $\rho^2+\eta<1$; the variant with unequal charges (YM-HEX7, E9) needs $\bar\rho^{\,2}+\bar\eta^{\,2}<1$ and gives a coarse loss of second order. Hypotheses (F) and (D) are untouched: (D) must hold with $R$ of order $n'^4$ for $\bar\eta$ to be small, and neither is known beyond strong coupling.

**In a tower.** With a cube of fixed physical side $\ell$, $n'_j=\ell/a_j$, and $\bar\rho_j^{\,2}\le Cb/n'_j$: $\bar\eta_j\le(CbC_FR_j/n_j'^4)^{1/2}(a_j/\ell)^{1/2}$, so both $\sum_j\bar\rho_j^{\,2}$ and $\sum_j\bar\eta_j$ are geometric series in the scale index and the product of the coarse constants stays bounded. With a per-cube constant bounded below, as in the control of YM-HEX7b, it does not.

**Operator form.** $\lVert g\circ c-\Pi_{\mathcal F}(g\circ c)\rVert^2=\langle g,(I-\mathcal M)g\rangle$ and $\mathcal MP_T=P_T\mathcal M=P_T$ (`main.tex:9329–9342`), so $\mathcal E'_{n'}(F\circ c)=n'^{-4}\sum_{x'}\langle F,(I-\mathcal M_{x'})F\rangle$, $\Sigma(F)=n'^{-4}\sum_{x'}\langle F,(I-P_{T(x')})F\rangle$, and
$$(\bar{\mathrm X})\iff\sum_{x'}(I-\mathcal M_{x'})\ \ge\ (1-\bar\rho^{\,2})\sum_{x'}(I-P_{T(x')})\quad\text{on }\mathcal A^c .$$
Here $\mathcal M_{x'}$ lifts a coarse field to the fine field by the conditional Wilson law, resamples the cube given its exterior, and applies $c$.

**Dual form and YM-R552.** Let $\mathcal Y$ be the closed span of the families $((I-P_{T(x')})F)_{x'}$ in $\bigoplus_{x'}L^2(\mu^c)$. Then $\bar\rho$ is the norm of $\bigoplus_{x'}\Pi_{\mathcal F_{x'}}$ on $\mathcal Y$, and dually the norm of $(v_{x'})_{x'}\mapsto\Pi_{\mathcal Y}\big((\Pi_{\mathcal S}v_{x'})_{x'}\big)$ on families of fine-exterior functions centered on their coarse exteriors: only the part of the family of coarse projections that is coherent, that is, that comes from one coarse function, has to be small. Hypothesis 2 of YM-R552 is the statement for a single cut, with no family. Averaging helps in the paper because a fixed function meets the boundary of a small fraction of the cubes. A cut of a transfer step is a full time slice: all its translates in time are equivalent by stationarity, and there are no spatial positions. So YM-R552 needs the per-cut constant, which the control and the free field put at order one.

### E2. Mechanism: a theorem for independent cells

**Setting.** Cells $P\in\mathbb Z^d$ with independent variables $\xi_P$; $x_P=x(\xi_P)$; $\mathcal S=\sigma(x_P)$. A window has a finite set $R$, a cut set $C\subset R$, and for $P\in C$ a variable $e_P$ that is a function of $\xi_P$. Put $\mathcal G=\sigma(x_P:P\notin R)$ and $\mathcal F=\mathcal G\vee\sigma(e_P:P\in C)$. Let $\lambda_*$ bound the squared maximal correlation of $(x_P,e_P)$ over all cut cells. Windows come in finitely many classes $\kappa$, each translated over $\mathbb Z^d$: $R=y+R_\kappa$, $C=y+C_\kappa$.

**Lemma 1 (one window).** Let $F=\sum_AF_A$ be the Hoeffding decomposition of $F\in L^2(\mathcal S)$ over finite sets $A$ of cells. Then
$$\lVert F-\Pi_{\mathcal G}F\rVert^2=\sum_{A\cap R\ne\emptyset}\lVert F_A\rVert^2,\qquad\lVert\Pi_{\mathcal F}(F-\Pi_{\mathcal G}F)\rVert^2\le\lambda_*\sum_{\emptyset\ne A\cap R\subset C}\lVert F_A\rVert^2 .$$
*Proof.* $\Pi_{\mathcal G}F_A=F_A$ if $A\cap R=\emptyset$ and $0$ otherwise. If $A$ meets $R\setminus C$, then $\Pi_{\mathcal F}F_A=0$, because $F_A$ has mean zero in a cell about which $\mathcal F$ knows nothing. If $\emptyset\ne A\cap R\subset C$, then $\Pi_{\mathcal F}F_A$ is a function of $(x_P)_{P\in A\setminus R}$ and $(e_P)_{P\in A\cap C}$ with mean zero in each of these independent variables; such functions are orthogonal for different $A$, and the conditional expectation given $e_P$ contracts functions centered in $x_P$ by $\lambda_*^{1/2}$, one cell of $A\cap C$ after another. $\square$

**Lemma 2 (counting).** Let $C_0\subset R_0\subset\mathbb Z^d$ be finite, $C_0=\Phi_1\cup\dots\cup\Phi_J$, with vectors $v_1,\dots,v_J\ne0$ and an integer $m\ge1$ such that $q+sv_j\in R_0\setminus C_0$ for all $q\in\Phi_j$ and $1\le s\le m$. For a finite nonempty $A\subset\mathbb Z^d$ let $N_2(A)$ be the number of $y$ with $A\cap(y+R_0)\ne\emptyset$ and $N_1(A)$ the number of $y$ with $\emptyset\ne A\cap(y+R_0)\subset y+C_0$. Then
$$N_1(A)\le\frac J{J+m}\,N_2(A).$$
*Proof.* For $y$ counted in $N_1$ choose $P(y)\in A\cap(y+C_0)$ and $j(y)$ with $P(y)-y\in\Phi_{j(y)}$. The positions $y-sv_{j(y)}$, $1\le s\le m$, see $P(y)$ at the relative place $P(y)-y+sv_j\in R_0\setminus C_0$, so they are counted in $N_2$ and not in $N_1$. Suppose $y\ne y''$ have the same $j$ and $y-sv_j=y''-s''v_j$ with $s<s''$. Then $y''=y+kv_j$ with $1\le k\le m-1$, and $P(y'')-y=(P(y'')-y'')+kv_j\in R_0\setminus C_0$, so $A$ meets $y+(R_0\setminus C_0)$, against the choice of $y$. Hence each position outside $N_1$ is used at most once for each $j$, and $N_2-N_1\ge(m/J)N_1$. $\square$

**Theorem A.** In the setting above, with $J_\kappa$, $m_\kappa$ as in Lemma 2 for each class,
$$\sum_{\text{windows}}\lVert\Pi_{\mathcal F}(F-\Pi_{\mathcal G}F)\rVert^2\le\lambda_*\max_\kappa\frac{J_\kappa}{J_\kappa+m_\kappa}\sum_{\text{windows}}\lVert F-\Pi_{\mathcal G}F\rVert^2\qquad\text{for every }F\in L^2(\mathcal S).$$
*Proof.* Sum Lemma 1 over the windows and exchange the sums; the coefficient of $\lVert F_A\rVert^2$ is $\lambda_*\sum_\kappa N_{1,\kappa}(A)$ on the left and $\sum_\kappa N_{2,\kappa}(A)$ on the right. $\square$

**The geometry of the control.** For the cube classes of the two-dimensional control (section D of the program, $n'=4,\dots,64$): the class of base point $(0,0)$ has $J=2$, $m=n'/2$, so $J/(J+m)=4/(n'+4)$, which equals $\lvert C_0\rvert/\lvert R_0\rvert$ and is attained by a function of one cell; the classes $(1,0)$, $(0,1)$ have $J=3$, $m=n'/2$; the class $(1,1)$ has $J=4$, $m=n'/2-1$. Hence $\max_\kappa J/(J+m)\le8/(n'+6)$, and with $\lambda_*<3/4$ (YM-HEX7b, E2),
$$\bar\rho^{\,2}<\frac6{n'+6}\qquad\text{for independent cells with the windows of the control, }n'\ge4\text{ even}.$$
This is boundary over volume times a bounded quantity per cut cell, as asked. The constant of Lemma 2 is sharp for the aligned class and not for the others, where $\lvert C_0\rvert/\lvert R_0\rvert$ is smaller than $J/(J+m)$.

### E3. The control itself: one constraint more, and a counterexample to the naive constant

In the two-dimensional Z2 control the coarse exterior of a window fixes the product $z$ of the coarse plaquettes of $R$ (the loop around $R$ consists of coarse links outside $T$), and the fine exterior knows in addition the product $h$ of the touched fine plaquettes. So $\mathcal G=\sigma(x_{R^c},z_R)$, which is not of the form of E2.

**What remains exact.** Given $(x_C,z_R,x_{R^c})$ the uncut coarse plaquettes of $R$ are independent of the fine exterior, because the constraint involves the $x_P$ only. Hence, with $P_{\rm int}=\mathbb E[\,\cdot\mid x_C,z_R,x_{R^c}]$,
$$\Pi_{\mathcal F}(F-P_TF)=\Pi_{\mathcal F}(P_{\rm int}F-P_TF),\qquad\lVert\Pi_{\mathcal F}(F-P_TF)\rVert^2\le\rho_{x'}^2\,\lVert P_{\rm int}F-P_TF\rVert^2 .$$
The leak of a window is carried by the part of $F$ that the cut plaquettes and the product explain.

**Linear class, with the constraint** (program sections A and B). For $F=\sum_Pa_Px_P$ both sides of ($\bar{\mathrm X}$) are quadratic forms in $a$ with closed-form coefficients, invariant under coarse translations, so the supremum over the class is a supremum over plane waves. Values of $n'\times\sup$:

| $\tau$ | $n'=2$ | 4 | 8 | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|---|---|
| 1/2 | 0.216 | 0.237 | 0.243 | 0.242 | 0.240 | 0.238 | 0.237 |
| 9/10 | 1.099 | 1.133 | 1.244 | 1.391 | 1.480 | 1.530 | 1.557 |
| 99/100 | 1.288 | 1.974 | 2.338 | 1.818 | 1.820 | 1.887 | 1.923 |
| 999/1000 | 1.297 | 2.036 | 2.711 | 3.108 | 2.825 | 1.945 | 1.958 |
| 9999/10000 | 1.298 | 2.041 | 2.740 | 3.254 | 3.536 | 3.496 | 2.626 |

- The supremum is at $k=0$, the total coarse action, to one part in a thousand in every case.
- Where the constraint is negligible ($\tau^{4\lvert R\rvert}$ small) the value equals the one-plaquette ratio, about $2/(n'+4)$ times a number below one.
- Where $\lvert R\rvert(1-\tau)$ is of order one the value is up to about $1.8$ times larger: a flipped untouched plaquette tells the exterior that the window holds exactly one more, which the product constraint turns into knowledge of the total.
- **Counterexample to the naive constant.** At $n'=4$, $\tau=999/1000$: the supremum is $0.509$; the fraction of cut plaquettes is $20/35=0.571$ and the largest one-cell ratio is $0.749$, product $0.428$. So "fraction of cut plaquettes times the largest per-plaquette ratio" is not a bound in the control. The scaling in $1/n'$ is unaffected in everything computed: $n'\times\sup<3.6$.

A proof of ($\bar{\mathrm X}$) with constant $O(1/n')$ for the control with the constraint, and for all functions, was not obtained. The constraint adds one coordinate, $z_R$, to each window; the Hoeffding argument of Lemma 1 does not apply to it.

**Why the factor is about two (heuristic).** Write $d_W(F)=\mathbb E\operatorname{Var}(F\mid x_{W^c},z_W)$ for the variance over a window $W$ at fixed product. By the screening identity the leak of a window is at most $d_R(F)-d_I(F)$, with $I$ the uncut plaquettes of $R$, so the averaged constant is at most $1-\sum d_I/\sum d_R$. Without the constraint $d_W$ of a sum over plaquettes is proportional to $\lvert W\rvert$ and the ratio is $1-\lvert I\rvert/\lvert R\rvert$, the cut fraction. When flips are rare in the window, the product $z_W$ fixes their parity, the first nonzero variance of the total comes from two flips, and $d_W\propto\lvert W\rvert^2$: the ratio becomes $1-(\lvert I\rvert/\lvert R\rvert)^2$, about twice the cut fraction. Between the two regimes the exponent moves from two to one, which is the table.

### E4. What the mechanism predicts in four dimensions

**Counting.** Call a coarse plaquette of $R$ *cut* if a fine plaquette of its tiling contains no link of $V'$. The fraction of cut plaquettes is the same in dimensions 2, 3, 4 (program section C: exact integer equality at $n'=2,4,8$; $0.800$, $0.571$, $0.364$, and $0.267$ at $n'=12$ in $d=4$), because the test involves only the two coordinates of the plane. With growing cube, $n'$ times the fraction increases toward $4$.

**But the layer is larger in four dimensions.** In the free model (E7) coarse plaquettes that are not cut still leak: their flux has $\lambda=0.171$ at $n'=2$ and mean $0.08$ to $0.13$, minimum $0.02$, at $n'=4$. They lie within one or two coarse cells of a face of the cube in a transverse direction. The relevant count is the coarse plaquettes within a fixed number $w$ of coarse cells of any of the eight faces, a fraction of order $8wb/n'$, against $n'^4$ in the volume: faces scale as $n'^3$, as the PI's question says.

**Free-field values** (class average over the 16 classes, all coarse plaquettes of $R$; exact for the Gaussian model, to solver tolerance):

| | $n'=2$, $8^4$ | $n'=4$, $12^4$ | ratio |
|---|---|---|---|
| fluxes $F_P$ | 0.4377 | 0.2771 | 0.633 |
| centered squares | 0.2091 | 0.0988 | 0.472 |
| squares $F_P^2$ | 0.3518 | 0.1961 | 0.557 |
| two dimensions, fluxes | 0.5170 | 0.3300 | 0.638 |

The four-dimensional flux values are below the two-dimensional ones at the same $n'$ and fall by the same factor from $n'=2$ to $4$. A fit $a/(n'+b)$ through the two sizes gives $a=1.51$, $b=1.44$. **Addendum (YM-AX1b, registered before the run in [free-field-n8-registration.md](../ledger/evidence/YM-AX1/free-field-n8-registration.md)).** The fits predicted $0.160$ (fluxes), $0.104$ (squares) and $0.048$ (centered squares) at $n'=8$. The computation on $20^4$, with 120 sampled plaquettes for each of the five classes, gives $0.160\pm0.008$, $0.104\pm0.006$ and $0.050\pm0.004$ ([gaussian-n8-output.txt](../ledger/evidence/YM-AX1/gaussian-n8-output.txt); 600 solve pairs, all converged). All three registered bands are met, and the decision rule gives: boundary-over-volume scaling holds in the four-dimensional free field at this size. $n'$ times the flux ratio is $0.875$, $1.108$, $1.281$ at $n'=2,4,8$; the fit puts its limit at about $1.5$.

**Second order.** A gauge-invariant function of the coarse field is of second order in the fluxes around a flat background. For a Gaussian flux $F$ with variances $V_{\mathcal G}$, $V_{\mathcal F}$ given the two exteriors and $\lambda=1-V_{\mathcal F}/V_{\mathcal G}$: the centered square has ratio $\lambda^2$; the square $F^2$, the leading part of $1-\tfrac12\operatorname{tr}W_P$, has ratio $\lambda\,(\lambda V_{\mathcal G}+2m_2)/(V_{\mathcal G}+2m_2)$ with $m_2=\operatorname{Var}F-V_{\mathcal G}$. Three colors do not change these ratios. **Correction after the Codex review:** the conclusion $\rho_{\rm inv}=\rho_{\rm lin}^2$ that stood here is false in general. An invariant function that is bilinear in a field known to the coarse exterior and an unknown one has the first power of the canonical correlation, so $\rho_{\rm lin}^2\le\rho_{\rm inv}\le\rho_{\rm lin}$ is all that follows, the upper bound by the theorem of Gebelein (YM-LEM7, E1). The two formulas for squares of one flux stand. With $\lambda=0.617$ for one flux (run B), $\rho_{\rm inv}^2\ge0.38$.

**Prediction for the Wilson law at weak coupling** (conjecture): per cube, $\rho_{\rm inv}^2$ tends to a constant of the geometry, at least $0.38$ for the classes with odd base point at $n'=2$; averaged, the one-plaquette ratio for traces tends to $0.35$ at $n'=2$ and $0.20$ at $n'=4$, and decreases like a boundary layer over the volume for larger cubes.

### E5. Strong coupling

For SU(2) the paper has $\mathfrak c=\beta/4$, $\xi=18\mathfrak c=\tfrac92\beta$ for $\beta<2/9$ (Corollary 121(i) and its proof, `main.tex:9497–9499`, `:9510–9511`; its $\beta_W$ is the $\beta$ of the weight $e^{\frac\beta2\operatorname{tr}U_p}$), and Theorem 119 gives, for every real $F\in L^2(\mu^c)$,
$$(1-q^2)\,\Sigma(F)\le\mathcal E'_{n'}(F\circ c),\qquad q=\frac\xi{1-\xi}=\frac{9\beta}{2-9\beta}.$$
So ($\bar{\mathrm X}$) holds with $\bar\rho\le q$, which is below one for $\beta<1/9$; at $\beta=1/100$, $\bar\rho^{\,2}\le(9/191)^2<0.0023$. This is the per-cube bound read after summation, and it is the only proof available.

**Where $\xi<1$ is used.** Both steps of the contraction (`main.tex:9344–9367`), the response of the fiber law to a coarse link and of the resampled cube to its exterior, are Kantorovich estimates under Dobrushin's condition for single links (Lemma 70 with "the eighteen partners"). No other bound on exterior information is in the paper, and ($\bar{\mathrm X}$) is an average of the same quantity, so the restriction stays.

**A boundary factor at strong coupling: what would be needed.** In the Dobrushin range the argument of E3 could be repeated with errors: (a) the exterior information of a coarse function supported at depth $r$ in the cube is exponentially small in $r$, from the decay of Lemma 117 in its $L^2$ form; (b) $\sum_{x'}\lVert(P_{\rm int}-P_T)F\rVert^2\le\vartheta\sum_{x'}\lVert(I-P_T)F\rVert^2$ with $\vartheta$ of order (layer width)$/n'$ for the coarse law. Since $P_{\rm int}$ conditions on more, $\lVert(P_{\rm int}-P_T)F\rVert^2\le\lVert(I-P_{T(x')})F\rVert^2-\lVert(I-P_{T^-(x')})F\rVert^2$ for the links $T^-(x')$ of a smaller concentric cube, so (b) follows from a comparison of the coarse cube forms at two cube sizes, $D_{n'-2w}(F)\ge(1-Cw/n')D_{n'}(F)$. For product measures that is Lemma 2. For the law of the block variables at $\beta\ne0$ it is an approximate tensorization statement that the paper does not contain. **GAP**: (b) for a non-product coarse law.

### E6. The revised measurement and the sampler of YM-R511

[design-M2.md](../ledger/evidence/YM-HEX7b/design-M2.md) replaces the earlier registration. Changes: the primary observable is the class-averaged one-plaquette ratio for traces at $n'=2$ and $n'=4$; the per-cube ratio of one cut plaquette is secondary; predictions are the free-field values of E4 for second-order functions (the earlier band for a trace, $0.2$ to $0.8$, was a guess that ignored the squaring and would have been wrong: the free-field value for that plaquette is $0.22$); the sum of traces over $R$ is kept as an exploratory quantity without a prediction, since its linear analog vanishes identically in the free model.

**Can the nested conditional sampler of YM-R511 implement it unchanged? No.** Read at its tip, files under `ledger/evidence/YM-R511/` (a subagent's reading, key points checked by me against the files):

| Requirement | Status | Basis |
|---|---|---|
| SU(2), $d=4$, $N=8,12$, heat bath, $\beta\in[0,16]$ | small change | the CUDA kernel is general; the host fixes `side = 4` and `betas{0, 8}` as integers (`geometry.hpp:16`, `:27`) |
| freeze masks for the cube exterior and for the paths outside $T$ | small change | freezing is done by leaving links out of the update lists; the only predicate is `fixed()` (`geometry.hpp:85`), which also freezes tree links |
| straight factor-two map and coarse plaquette trace | small change | `straight_link` (`geometry.hpp:152`) is the same map; coarse plaquettes are formed only in an audit |
| copy, $s$ masked sweeps, differences | small change | copies and separate streams exist; inner chains start from the rooted field (`to_rooted`, `geometry.hpp:161`), not from the outer configuration |
| cube positions in 16 classes, $T$ and $R$ | missing | none |
| raw per-configuration output for a second reducer | small change | raw binary output exists for its own 16 marks |

It conditions on all coarse links at once (the case $T=\emptyset$), on a $4^4$ lattice. The kernel and the random streams can be reused; the geometry, the masks, the observables and both readers have to be written.

### E7. Computations and their reproduction

- `Rust/exact-transfer/examples/ym_ax1_averaged_x.rs`, mine: `cargo run --release --offline --example ym_ax1_averaged_x`, about 10 seconds; output [averaged-output.txt](../ledger/evidence/YM-AX1/averaged-output.txt), `ALL 8 CHECKS PASSED`. Its closed forms reproduce ten values of the tables of YM-HEX7b to five decimals.
- `Rust/exact-transfer/examples/ym_ax1_gaussian_cube.rs`, written by a subagent session to my specification, rerun by me with identical numbers, then extended by me with the second-order ratios: about 70 seconds on one core; output [gaussian-output.txt](../ledger/evidence/YM-AX1/gaussian-output.txt), 35 checks pass. Model: real link variables with density $e^{-\frac12\sum_pf_p^2}$; conditional variances of linear functionals by conjugate gradients on the free directions (links of $V'$; or all links except that each path outside $T$ keeps only its antisymmetric direction). Validation: in two dimensions every plaquette of every class at $n'=2,3,4$ agrees with $\lambda=1-t(1-t/m_t)/(4(1-4/M))$ to $5\times10^{-15}$, and the averaged ratios $0.517045$, $0.329973$, $0.195461$ agree with my Z2 closed forms in the limit $\tau\to1$ ($0.51705$, $0.32997$, $0.19546$ at $\tau=0.9999$).
- Free-field values for the registered plaquettes: run A $g_1$: $\lambda=0.2669$, $g_2$: $0.1711$; run B $g_1$: $0.6174$; run C $g_1$: $0.3114$, $g_2$: $0.0859$; $\operatorname{Var}F_P=1.3671$ on $8^4$ and $1.3689$ on $12^4$. The sum of all fluxes of $R$ is a function of the coarse links outside $T$ and has zero conditional variance.
- The reading of YM-R511 was done by a second subagent with read-only git commands.

### E8. Corrections to YM-HEX7b applied on this branch

1. E1(e): for a finite family with $k_j=\Pi_{\mathcal F}g_j$, the largest eigenvalue of $A^{-1}C$ is a lower bound for $\rho^2$, not for $\rho$ (Codex).
2. E1(c): the lift in $\mathcal M$ is the conditional Wilson law given the block variables, $\nu^\varphi_V$ in the paper, not the Haar fiber law $\nu_V$ (Codex).
3. E5: the minorization is $\rho^2\le1-e^{-2\beta(N_p+N_p')}$ with the two plaquette counts named there; both are at most $2(d-1)$ times the number of links of $V'$, which gives $C=8(d-1)$ in $\rho^2\le1-e^{-C\beta\lvert V'\rvert}$ with $\lvert V'\rvert$ the number of links (Grok).
4. The condition printed in Theorem 114 is $\rho^2+\eta<1$; $\rho^2+\eta^2<1$ belongs to the variant of YM-HEX7, E9 (Grok). YM-HEX7b did not say otherwise, and the two are now named separately in E1 above.

### E9. Comparison with the Codex review of YM-HEX7 and YM-HEX7b

E1 to E8 were committed (`3d636dfb`, an earlier commit of this branch) before I opened the Codex review note YM-HEX7br, which contains an independent bound of the kind of Theorem A. Its pin is on the tracker. Reading it afterwards:

- **The mechanism agrees.** Both arguments expand a coarse function into orthogonal product components over independent cells, observe that a component vanishes under the exterior projection when it meets the hidden cells of the window, and reduce the averaged constant to a supremum over finite sets $A$ of a ratio of counts of window positions.
- **The counting differs.** Codex assumes that the positions for which a cell is seen and for which it is hidden form boxes of widths $s_+$ and $s_-$, and enlarges a Minkowski sum one coordinate at a time: $\bar\rho^{\,2}\le1-(s_-/s_+)^d$. Lemma 2 here uses inward runs from the cut set and gives $J/(J+m)$ for each class. For the control's geometry both are of order $1/n'$; Lemma 2 is sharp for the aligned class.
- **Theorem A keeps the factor $\lambda_*$**, the squared maximal correlation of one cut cell with what the exterior sees of it; the Codex bound uses $1$ there.
- **My check of its two new claims** (they were marked as needing a reader of another family).
  1. The box argument: a union of intervals of length $s_-$ has components of length at least $s_-$, and enlarging every interval to $s_+$ lengthens each component by at most $s_+-s_-$; fiber by fiber this gives the factor $(s_+/s_-)^d$. Correct as stated, under its assumption on the shape of the visibility sets, which I did not verify for the gauge control.
  2. The boundary minorization $\rho^2\le1-\exp\{-4\beta[N_\times+2(d-1)A]\}$, hence $1-e^{-288\beta n'^3}$ in four dimensions: the change of variables multiplies one inside link of each cut path on the left and right by fixed elements, preserves Haar measure, keeps every touched coarse link, and changes only the mixed plaquettes and those at the changed links; the factor two for the normalization and the passage from the fine to the coarse exterior by averaging are right; the counts $A\le2dn'^{d-1}$ and $N_\times\le4\binom d2n'^{d-1}$ follow from the four boundary strips of each orientation. I find no error. It replaces the volume exponent of YM-HEX7b, E5, by a boundary exponent.
- Both notes say that the product constraint of a gauge model is outside the independent-cell bound; E3 above quantifies it on the linear class.

## Not done / not checked

- No proof of ($\bar{\mathrm X}$) with constant $O(1/n')$ for the control with its product constraint, nor for all functions there; the linear class is computed, not bounded.
- Nothing is proved for the SU(2) Wilson law at weak coupling. The free-field numbers are for three cube sizes on the smallest tori; the value at $n'=8$ is from a sample.
- The second-order ratios use the Gaussian formula for one flux; the exact second-order canonical problem (several plaquettes jointly) was not solved.
- (b) of E5 for a non-product coarse law; the $L^2$ form of Lemma 117 was read in its statement only.
- The free-field program was read in its core routines and rerun, not rewritten independently. Its four-dimensional values have no second implementation.
- The two new bounds of the Codex review were checked on paper only (E9), not by computation.
- The design was not run.

## Questions for the PI

1. Theorem A, Lemma 2 and the second-order formula need a reader of another family. Codex has an independent derivation of a bound of the same kind, compared in E9; the second-order formula has no second reader yet.
2. The free field at $n'=8$ was run after the submission (addendum in E4) and met its registered predictions. Is a Wilson run of M2 wanted now, or first an implementation of the sampler?
3. For YM-R552: the per-cut constant is of order one in every model computed. Is its threshold on $\eta+(1-\eta)\delta^2$ compatible with $\delta^2$ near $0.4$ to $0.8$?

## Resume here

Done: the averaged statement in three forms and its place in the proof; Theorem A for independent cells; the linear class of the control with its constraint; free-field values in four dimensions; strong coupling; the revised registration; the sampler question. Next concrete step: a proof for the control with the product constraint, by treating $z_R$ as one more coordinate of the window and bounding its contribution separately in the regime $\lvert R\rvert(1-\tau)\lesssim1$; then a second implementation of the four-dimensional free-field values.
