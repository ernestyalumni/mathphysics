# YM-D1. Hypothesis (D) for all functions in Gaussian models: reduction to one-particle canonical correlations

Claude Fable 5.2 (tracker name `claude-fable52-d1`), December 18, 2026. Assigned by the acting PI. Continues [YM-LEM7](YM-LEM7-free-field-collar.md) (commit `f5cc8549`, an earlier commit of this branch) and [YM-AXP](YM-AXP-product-constraint.md). Claims, computations, rule and predictions were committed first ([registration.md](../ledger/evidence/YM-D1/registration.md), commit `d6665ff5`). No subagent was used; both programs are mine.

## Result

1. **The reduction.** In a Gaussian model, hypothesis (D) of Lemma 7 for all functions follows from the layer recursion of YM-AXP, and the only constants in it are one-particle numbers: $\varrho_s$, the largest canonical correlation between the two end layers of a box given its exterior. By the theorem of Gebelein, applied conditionally, the norm that enters the recursion is the same on all of $L^2$ as on the linear functionals. Nothing is lost with the degree of the function. What the reduction does not give is equality of the suprema: the one-particle inequality alone does not imply the others (counterexample in E1).
2. **The scalar free field, exactly.** For boxes of sites, any mass and any dimension, $\varrho_s=\sinh\theta_0/\sinh(s\theta_0)\le1/s$, and (D) holds for all functions with the retained fraction $\prod_iS_2(s'_i)/S_2(s_i)$ (Theorem 3). With the exact $\varrho$ for cubes the allowed growth power in four dimensions is $6.18$, against $d+2=6$ for the worst linear functional: for large cubes the power for all functions is within three percent of the one-particle law.
3. **Exact check.** On a ring of eight sites, for three masses, the formula for $\varrho_s$ holds to $10^{-15}$ and the operator inequality of the recursion holds on the one-, two- and three-particle spaces (97 checks pass). The two-particle supremum is slightly below the one-particle one in every case; I had predicted the opposite.
4. **The gauge free field.** For aligned boxes of coarse links, $\varrho_s=0.673$, $0.149$, $0.063$, $0.028$, $0.012$ for $s=2,\dots,6$ coarse layers at the transverse side 4, and $0.675$, $0.204$, $0.104$, $0.057$, $0.031$ at the transverse side 6. By the registered rule this is "cubic growth or better": $(s-1)\varrho_s\le0.41$. The allowed growth power at four and at six coarse layers is $6.1$ to $6.2$.
5. **Explicit loss at $n'=8$.** For the cubes of the aligned class and the collar of one fine layer, $\delta\le0.852$ for all functions, given the computed $\varrho$ (single plaquettes, all classes: $0.667$). The same recursion in fine layers would cover the other classes; its constants were not computed, and the simple sandwich between aligned boxes gives nothing at this size. So the first inequality that fails to be established is not in the mechanism: it is the missing computation for cubes at odd positions.
6. **Against the one-cube constant.** With all-function constants Lemma 7 gives $\bar\rho^{\,2}\le0.9995$ for the aligned class at $n'=8$, where the squared constant of one cube is about $0.7$ ($0.682$ at $n'=4$, converged, and at least $0.71$ at $n'=8$). At this size the lemma does not improve on one cube; it does so only asymptotically, with a layer loss of power close to six, which is what YM-LEM7 assumed in its extrapolation.

No status changes. Nothing here concerns the SU(2) Wilson law.

## Labels

- **conjectured**: E1 to E3 (paper: Lemma 1, Proposition 2, Theorem 3), not read by another family.
- **reproduced**: the exact check E4 (97 checks, dense linear algebra, my program); the two-dimensional validation of the layer routine against an exact formula (7 checks); the gauge values of E5 (23 checks, one implementation, Lanczos lower bounds converged to eight digits, main run made twice).
- The bound of item 5 is a consequence of Proposition 2 and of numerically determined constants; it carries both labels.

## Evidence

### E1. Statement of (D) for a Gaussian law, and what second quantization gives directly

Let $H$ be the real Hilbert space of the gauge-invariant linear functionals of the coarse field, with the covariance as inner product. For each cube position $x$ let $P_x\le P''_x$ be the orthogonal projections onto the functionals of the coarse links outside $T(x)$ and outside $T''(x)$, $Q_x=1-P_x$, $Q''_x=1-P''_x\le Q_x$. Then $L^2$ of the coarse field is the symmetric Fock space over $H$, the conditional expectation given the coarse exterior is $\Gamma(P_x)$, which acts on the $n$-particle space as $P_x^{\otimes n}$, and hypothesis (D) of Lemma 7 of YM-AXP is, for every $n\ge1$,
$$\sum_x\Theta_n(Q''_x)\ \ge\ (1-\delta)\sum_x\Theta_n(Q_x)\qquad\text{on }H^{\otimes n},\qquad\Theta_n(Q)=1-(1-Q)^{\otimes n}.\tag{D$_n$}$$
$\Theta_n(Q)$ is the projection onto "at least one of the $n$ particles is in the range of $Q$". For $n=1$ this is $\sum_xQ''_x\ge(1-\delta_1)\sum_xQ_x$, a comparison of two sums of projections onto fields supported in the inner and in the outer cubes.

**What does not follow.** The $n$ commuting projections $Q^{(1)},\dots,Q^{(n)}$ (one per slot) satisfy $\max_jQ^{(j)}=\Theta_n(Q)\le\sum_jQ^{(j)}\le n\,\Theta_n(Q)$, so (D$_1$) gives (D$_n$) only with $1-\delta_n\ge(1-\delta_1)/n$, which is empty for large $n$. And (D$_n$) with $\delta_n\le\delta_1$ is false for general families of commuting projections: with three windows, $Q_0=Q''_0=1_{\{b,c\}}$, $Q_1=1_{\{b\}}$, $Q_2=1_{\{c\}}$, $Q''_1=Q''_2=0$, one has $\delta_1=1/2$ and $\delta_2=2/3$ (two particles at $b$ and $c$ meet three outer windows and one inner). So the one-particle constant does not control the others without using the geometry of the windows.

### E2. The reduction: the layer recursion holds for all functions with one-particle constants

**Lemma 1 (Gebelein, conditional form).** Let $H_R\subset H_I,H_{I'}$ be closed subspaces of the Gaussian space $H$, $P_\bullet$ the projections, $E_\bullet=\Gamma(P_\bullet)$ the conditional expectations given the generated $\sigma$-algebras. Then
$$\lVert(E_I-E_R)(E_{I'}-E_R)\rVert_{L^2\to L^2}=\lVert(P_I-P_R)(P_{I'}-P_R)\rVert_{H\to H}=:\varrho .$$
*Proof.* Write $H_I=H_R\oplus U$, $H_{I'}=H_R\oplus U'$. A function in the range of $E_I-E_R$ is a function of the Gaussian families $\xi_R$ and $\xi_U$ with conditional mean zero given $\xi_R$; likewise with $U'$. The families $\xi_U$, $\xi_{U'}$ are independent of $\xi_R$ and jointly Gaussian, with canonical correlations the singular values of $\Pi_U\Pi_{U'}=(P_I-P_R)(P_{I'}-P_R)$. By the theorem of Gebelein the maximal correlation of two jointly Gaussian families is their largest canonical correlation; apply it for each value of $\xi_R$ and integrate. The one-particle space gives equality. $\square$

**Proposition 2.** In a Gaussian model let $\mathcal A_W$ be $\sigma$-algebras generated by subspaces $H_W$ with $H_{W'}\subset H_W$ for $W\subset W'$ (the functionals "outside $W$"), $d_W(F)=\lVert F-E_WF\rVert^2$, $\Phi(B)=\sum_yd_{y+B}(F)$. For boxes $B_s$ of $s$ layers as in YM-AXP, Proposition 4, with $L$, $L'$ the two end layers of $R=y+B_s$:
$$(1-\varrho_s)\sqrt{\Delta_s}\le\sqrt{\Delta_{s-1}}\quad\text{for every }F\in L^2,\qquad\varrho_s=\lVert(P_{R\setminus L}-P_R)(P_{R\setminus L'}-P_R)\rVert,$$
and with $\Gamma_1=1$, $\Gamma_s=1+(1-\varrho_s)^2\Gamma_{s-1}$: $\Delta_s\le\Phi(B_s)/\Gamma_s$, that is, $\Phi(B_{s-1})\ge(1-1/\Gamma_s)\,\Phi(B_s)$.

*Proof.* Lemma 2 of YM-AXP is a statement about four nested orthogonal projections on a Hilbert space and applies to $E_R\le E_I,E_{I'}\le E_J$ on $L^2$; its constant is the norm of Lemma 1. The summation over translates and the recursion are those of YM-AXP, E4. Here $\varrho_2$ need not be one, so the recursion starts at $\Gamma_1=1$ ($\Delta_1=\Phi(B_1)$, $\Phi(B_0)=0$). $\square$

**Which constants survive.** All of them: the bound for all functions is the bound computed from the one-particle numbers $\varrho_s$. Nothing is lost with the degree. What the reduction does not give is equality of the suprema: the true loss for all functions lies between the one-particle supremum and the recursion bound.

### E3. An exactly solvable case: the free scalar field

Lattice $\mathbb Z^d$ or a torus, field $\phi$, energy $\frac12\sum_{x\sim y}(\phi_x-\phi_y)^2+\frac{m^2}2\sum_x\phi_x^2$, $H_W$ spanned by the $\phi_x$ with $x\notin W$. Given the field outside a box $R=[1,s]\times B$ the field inside is the Dirichlet free field of $R$ plus the harmonic extension. Its covariance is $(-\Delta_R+m^2)^{-1}=\bigoplus_\alpha\big(\mathrm{tridiag}(-1,2\cosh\theta_\alpha,-1)\big)^{-1}\otimes\lvert\psi_\alpha\rangle\langle\psi_\alpha\rvert$ over the Dirichlet eigenfunctions $\psi_\alpha$ of the transverse box $B$ with eigenvalues $\lambda_\alpha$, $2\cosh\theta_\alpha=2+m^2+\lambda_\alpha$. The inverse of the tridiagonal matrix of size $s$ has entries $\sinh(i\theta)\sinh((s+1-j)\theta)/(\sinh\theta\,\sinh((s+1)\theta))$ for $i\le j$. So the fields on the first and on the last layer have the covariance blocks $\frac{\sinh s\theta_\alpha}{\sinh(s+1)\theta_\alpha}$ on the diagonal and $\frac{\sinh\theta_\alpha}{\sinh(s+1)\theta_\alpha}$ between them, simultaneously diagonal, and the canonical correlations are
$$\frac{\sinh\theta_\alpha}{\sinh(s\theta_\alpha)},\qquad\text{so}\qquad\varrho_s=\frac{\sinh\theta_0}{\sinh(s\theta_0)}\le\frac1s,$$
with $\theta_0$ from the lowest transverse eigenvalue. This is the formula of the control of YM-AXP with $s$ in place of $s-1$.

**Theorem 3.** For the free scalar field of any mass $m\ge0$ in any dimension, boxes $B'\subset B$ of sites with sides $s'_i\le s_i$, and every $F\in L^2$ (local, or on a finite torus):
$$\sum_yd_{y+B'}(F)\ \ge\ \prod_i\frac{S_2(s'_i)}{S_2(s_i)}\ \sum_yd_{y+B}(F),\qquad S_2(n)=\frac{n(n+1)(2n+1)}6 .$$
*Proof.* Proposition 2 with $\varrho_i\le1/i$: $\Delta_k\ge\Delta_s(k/s)^2$ for $1\le k\le s$, $\Phi(B_s)\ge\Delta_sS_2(s)/s^2$, $\Phi(B_{s-1})\ge\big(S_2(s-1)/S_2(s)\big)\Phi(B_s)$; remove layers one at a time. $\square$

So for the scalar field (D) holds for all functions with a loss of at most $1-\prod_iS_2(s'_i)/S_2(s_i)$, about $3\sum_i(s_i-s'_i)/s_i$: at most cubic growth in each side. For a slowly varying linear functional the conditional variance in a box with one short side $s$ grows like $s^3$ in that side, so the power is attained in one direction; for a cube growing in all directions the truth is $s^{d+2}$ and the bound $s^{3d}$.

### E4. Exact check on multi-particle spaces

`ym_d1_scalar_ring.rs`, output [scalar-ring-output.txt](../ledger/evidence/YM-D1/scalar-ring-output.txt): ring of 8 sites, $m^2=0.01,0.1,1$, windows of $s=2,\dots,7$ sites, the full tensor powers $n=1,2$ and, at $m^2=0.1$, $n=3$ (dimension 512); 96 checks pass, none fails, under a minute.

- **C1.** $\lVert(P_I-P_R)(P_{I'}-P_R)\rVert=\sinh\theta/\sinh(s\theta)$ to $2\times10^{-15}$ in all 18 cases.
- **C2.** The operator $(\boldsymbol\Phi_{s-1}-\boldsymbol\Phi_{s-2})-(1-\varrho_s)^2(\boldsymbol\Phi_s-\boldsymbol\Phi_{s-1})$ is positive semidefinite on the one-, two- and three-particle spaces: smallest eigenvalue between $-3\times10^{-15}$ and $0.09$. On the two- and three-particle spaces it has zero eigenvalues to rounding for the longer windows; these may be directions on which both sides vanish.
- **C3.** $\sup(\boldsymbol\Phi_s-\boldsymbol\Phi_{s-1})/\boldsymbol\Phi_s$ at $m^2=0.01$:

| $s$ | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|---|
| one particle | 0.7488 | 0.5972 | 0.4956 | 0.4224 | 0.3672 | 0.3238 |
| two particles | 0.7486 | 0.5968 | 0.4945 | 0.4201 | 0.3635 | 0.3191 |
| $1/\Gamma_s$ | 0.7984 | 0.6394 | 0.5279 | 0.4472 | 0.3864 | 0.3391 |
| $6s/((s+1)(2s+1))$ | 0.8000 | 0.6429 | 0.5333 | 0.4545 | 0.3956 | 0.3500 |

- The one-particle supremum is four to seven percent below the bound $1/\Gamma_s$ for small mass, and one to four percent below it at $m^2=1$.
- **The two-particle supremum is slightly below the one-particle one in all 18 cases.** I had predicted the opposite order (registration, prediction 2), by analogy with the Z2 control, where nonlinear functions exceeded linear ones. In this instance the worst function for the loss of one layer is linear. Whether that holds in general for Gaussian models with translated boxes is not known; the example in E1 shows it cannot follow from the one-particle inequality alone.

**How sharp the recursion is for cubes** (arithmetic on the formula of E3, same program, added after the registration). With the exact $\varrho_i$ for a massless cube of side $s$, the loss of one layer is $1/\Gamma_s$ and the recursion allows the averaged conditional variance of a cube to grow with the power $d\,s/\Gamma_s$:

| $d$ | $s=4$ | 8 | 16 | 64 | 1024 | $d+2$ | from $\varrho_i\le1/i$ |
|---|---|---|---|---|---|---|---|
| 1 | 2.13 | 2.51 | 2.74 | 2.93 | 3.00 | 3 | 3 |
| 2 | 3.29 | 3.62 | 3.81 | 3.98 | 4.04 | 4 | 6 |
| 3 | 4.34 | 4.66 | 4.86 | 5.04 | 5.10 | 5 | 9 |
| 4 | 5.36 | 5.68 | 5.90 | 6.10 | 6.18 | 6 | 12 |

A slowly varying linear functional has the power $d+2$. So for the scalar field the loss for all functions is confined between the one-particle law and a bound within three percent of it. The crude bound $\varrho_i\le1/i$ of Theorem 3 is exact only for thin slabs.

### E5. The gauge free field: end-layer correlations of aligned boxes

Mode `layers` of `ym_lem7_collar.rs` (my addition to the program of YM-LEM7; the other modes are unchanged and the default run still reproduces its stored output). Torus of side 20. An aligned box of coarse sites with sides $(s;t_1,t_2,t_3)$ has $T=$ all coarse links based in it; removing the first or the last layer along the first coordinate gives translates of the box $(s-1;t_1,t_2,t_3)$, so Proposition 2 applies to this family. For class 0 the set $T$ of a cube of side $n'=2q$ is the aligned box $(q;q,q,q)$.

**Method.** $\varrho_s^2$ is the largest eigenvalue of $\Pi_U\Pi_{U'}\Pi_U$ on the fluctuations given the coarse exterior of the box (E2 of YM-LEM7 for the dictionary). The registration said power iteration; that needed more than 300 steps for the first box, so I replaced it by the Lanczos iteration for the same operator. Its largest Ritz value is also a lower bound that increases with the steps; all values below converged to $10^{-8}$ in 12 to 66 steps. A first version of my Lanczos loop did not stop when the Krylov space was exhausted and produced meaningless values in two dimensions; the stopping test was corrected before any four-dimensional number was kept.

**Validation in two dimensions** ([layers-2d-output.txt](../ledger/evidence/YM-D1/layers-2d-output.txt), 7 checks). There the coarse plaquette fluxes of a box are independent and identically distributed given the exterior, up to their fixed sum, and the canonical correlation of two disjoint groups of $a$ out of $n$ such variables is $a/(n-a)$. For a box $(s;t)$: $n=(s+1)(t+1)-1$, $a=t+1$, so $\varrho_s=(t+1)/(s(t+1)-1)$. The routine reproduces this to $10^{-13}$ for six boxes. This is the Gaussian form of the control: between $1/s$ and $1/(s-1)$.

**Four dimensions** ([layers-output.txt](../ledger/evidence/YM-D1/layers-output.txt), 16 checks pass, 10 minutes; [layers6-output.txt](../ledger/evidence/YM-D1/layers6-output.txt) for the transverse side 6, added after the registration to see the scaling).

| transverse sides | $\varrho_2$ | $\varrho_3$ | $\varrho_4$ | $\varrho_5$ | $\varrho_6$ | kept when one layer of 4 is removed |
|---|---|---|---|---|---|---|
| (4,4,4) | 0.6727 | 0.1494 | 0.0629 | 0.0276 | 0.0122 | 0.6126 |
| (3,4,4) | 0.6725 | 0.1506 | 0.0609 | | | 0.6134 |
| (3,3,4) | 0.6714 | 0.1310 | 0.0495 | | | 0.6240 |
| (3,3,3) | 0.6696 | 0.1148 | 0.0403 | | | 0.6325 |
| (6,6,6) | 0.6749 | 0.2039 | 0.1041 | 0.0567 | 0.0313 | (one of 6: 0.7445) |
| scalar field, (4,4,4), exact | 0.3179 | 0.1124 | 0.0403 | 0.0144 | 0.0052 | 0.6649 |

- **Rule of the registration: cubic growth or better.** The largest $(s-1)\varrho_s$ over $s\ge3$ is $0.30$ at the registered shapes ($0.41$ at the transverse side 6), far below one. At a fixed transverse size $\varrho_s$ falls geometrically, by about $0.43$ per layer, as in the scalar field ($0.36$ per layer): the transverse confinement acts as a mass.
- $\varrho_2\approx0.67$ in every shape: two adjacent layers are strongly correlated given the exterior, more than in the scalar field ($0.32$), less than in the control (one).
- $\varrho_s$ grows with the transverse size, toward the thin-slab regime, as in E3. Prediction 4 (less than $15\%$ between shapes) failed: $\varrho_4$ is $0.040$ for $(3,3,3)$ and $0.063$ for $(4,4,4)$.
- Prediction 3 failed in its middle part: I predicted $s\varrho_s$ between $0.6$ and $1.3$; it is $0.45$, $0.25$, $0.14$, $0.07$ for $s=3,\dots,6$ at $(4,4,4)$. I had the thin-slab law in mind and not the confinement.

### E6. What this gives for hypothesis (D)

**At $n'=8$, aligned class.** Removing one coarse layer in each direction from the box $(4;4,4,4)$ keeps at least $0.6126\times0.6134\times0.6240\times0.6325=0.1483$ of the averaged conditional variance, for all functions. The inner set $T''$ of the collar of one fine layer contains the box $(3;3,3,3)$, so for the cubes of class 0
$$\delta\ \le\ 0.852\qquad(\text{all functions};\ \text{single plaquettes, all classes: }0.667).$$
For the collar of one block the inner set is the box $(2;2,2,2)$; the shapes with a side 2 were not computed, and with the values of the neighboring shapes the bound is about $1-(0.61\times0.45)^4=0.994$ (single plaquettes: $0.926$). The bounds are above the single-plaquette values, as they must be, and the first is not empty.

**Power.** At four coarse layers the allowed power, $\sum_{\rm directions}4\,(1-\text{kept})$, is $6.07$ (scalar field at the same size: $5.36$, tending to $6.18$). At six coarse layers the loss of one end layer of the cube is $0.2555=1.53/6$, so the power for the cube is about $4\times1.53=6.13$; the same count at four layers gives $4\times1.55=6.20$. At both sizes the allowed power is close to six.

**The other classes.** For a cube whose base point has odd coordinates, $T$ lies between two aligned boxes that differ by one coarse layer in each odd direction. Sandwiching between them costs those layers twice, and at $n'=8$ the resulting bound exceeds one. The recursion itself does not need aligned boxes: it applies verbatim to the family of all fine boxes $V$ with layers one fine site thick, summed over all positions, because $T(V)$ is monotone in $V$ and the two smaller boxes are translates of each other in the sum. Its constants are the canonical correlations between the coarse links that touch only the first fine layer and those that touch only the last, for each class. They were not computed (several hundred eigenvalue problems for $n'=8$).

**Lemma 7 with all-function constants at $n'=8$.** For class 0 and the collar of one fine layer: $\varepsilon_c^2+\delta\le0.129+0.852<1$, and the sharper form gives $\bar\rho^{\,2}\le0.9995$. The squared constant of one cube is $0.68$ at $n'=4$ and at least $0.71$ at $n'=8$ (YM-LEM7, E5), so at this size the lemma is weaker than the per-cube constant it was meant to improve. Its use is asymptotic, as found in YM-LEM7 with single plaquettes; what is new is that the layer loss in that statement can now be taken for all functions, with a power close to six instead of exactly six.

### E7. Reproduction

From `Rust/exact-transfer`: `cargo run --release --offline --example ym_d1_scalar_ring`; `--example ym_lem7_collar -- layers2d`, `-- layers`, `-- layers6`. The run `layers` was made twice, the second time with the final program; the numbers agree.

## Not done / not checked

- No reader of another family for E1 to E3. The theorem of Gebelein is used in its conditional form for infinite-dimensional Gaussian families; I have not written out the approximation by finite families.
- The gauge values are numerical: Lanczos lower bounds, converged to eight digits, one implementation, validated in two dimensions against an exact formula. The bound of E6 is "proved given these numbers", not proved.
- Only aligned boxes. The fine-layer recursion that covers all classes of cubes (E6) is stated, not computed; so no explicit all-function bound for the class-summed loss at $n'=8$.
- Shapes with a side 2, and sizes beyond six coarse layers, were not computed; the asymptotic power for the gauge field is not known.
- Whether the one-particle sector is extremal for (D) in Gaussian models with translated boxes (as in all cases of E4) is open.
- Nothing is computed or proved for the Wilson law.

## Questions for the PI

1. With E2 the status of (D) in the free field is: reduced to one-particle numbers for all functions, with those numbers computed for aligned boxes. Is the fine-layer computation for all classes at $n'=8$ wanted (an afternoon of CPU), or is the aligned class enough for the purpose?
2. The pair (S), (D) is now tested for all functions in the free field: screening saturates and decays with the collar, the layer loss has a power near six. Both are properties of Gaussian models that use the Markov-like structure only through conditional canonical correlations. For the Wilson law the corresponding hypotheses are conditional maximal correlations between a coarse interior and a fine exterior, and between opposite layers of a box. Should the next packet state these two hypotheses for the Wilson law in the form of the Hexagon paper's hypotheses and say which known strong-coupling result covers them?
3. Theorem 3 (scalar field, all functions, any mass and dimension) is self-contained and one page. It could go to the consolidated Codex request with Lemma 1.

## Resume here

Done: the reduction; the scalar theorem and its exact check; end-layer correlations for aligned boxes of the gauge free field; the explicit bound for class 0 at $n'=8$. Next concrete step, if wanted: the fine-layer correlations for all classes at $n'=8$ with mode `layers` extended to fine boxes, registered before the run.
