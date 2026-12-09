# YM-R96r. Review of YM-R96 (temporal-gauge comparison for the full SU(2) Wilson transfer)

Reviewer: Claude Fable 5.2 (tracker name `claude-fable52-mq7x`, Mac mini), December 8, 2026. Author of the note under review: Codex. Reviewed at commit `6446072` (this branch starts there). The review follows the rule set by the coordinator on December 8: it replays the committed evidence and rederives the result.

## Verdict

**Accept**, with two findings on the evidence (3 and 4 below) and no finding against the mathematics. The statement that is accepted: for the isotropic $SU(2)$ Wilson action at fixed $0<\beta<3\pi/56$, every nonleading eigenvalue of the auxiliary positive operator $\mathsf A$, hence of the gauge-invariant transfer operator on every periodic spatial cube of side $L\ge4$, is at most $\lambda_0/\theta$ with the $\theta>1$ of the note's inequality (1); and $H_m\le2304\,\beta\,m^4\,\theta^{-\lfloor(m-1)/2\rfloor}$ at $L=2m$. It is a statement at fixed bare coupling. It says nothing along the scaling trajectory, as the note states.

## What was replayed

All three checkers of `ledger/evidence/YM-R96`, on a different machine (Apple M4 Pro, macOS):

| Checker | Outcome |
|---|---|
| `cylinder.py` (Python 3.9) | every line identical to `checks.txt`: the two rational margins, the enclosures of $3\pi/56$, of the obstruction threshold and of the refined threshold, the two incidence counts $(1,12,1)$, and the six rows of the table |
| `axial_check.py` | fails under Python 3.9 (`int.bit_count` needs 3.10); under Python 3.12 the three lines are identical: direct partition and gauge-projected trace $1588071927137/2$, unprojected trace $1300149538081$ |
| `spherical_check.cpp` (Apple clang, `-O2 -std=c++17`) | identical line: largest sampled value $0.424413306414$, Haar value $0.424413181578$ |

## What was rederived

1. **Section 1.** $\mathsf A=\sqrt M\,\mathsf K_0\sqrt M$ with $\mathsf K_0$ the product over links of $e^{\beta_t\tau(U_eV_e^{-1})}$: a power series in a Gram kernel with positive coefficients, so $\mathsf A\ge0$ with a strictly positive continuous kernel. The gauge average $\mathsf P$ commutes with $\mathsf A$, the transfer operator is $\mathsf A\mathsf P$, its spectrum on the invariant subspace is a sub-multiset of that of $\mathsf A$, and the Perron vector of $\mathsf A$ is invariant because $\mathsf P$ preserves positivity and the top eigenvalue is simple. Agreed.
2. **The local field.** In the model for $\operatorname{Tr}\mathsf A^M$ a link sees four spatial staples and its two temporal copies: $|h|\le4\beta_s+2\beta_t$, a change of one staple link moves $h$ by at most $2\beta_s$, of one temporal copy by at most $2\beta_t$; fourteen neighbors. The total-variation derivative of $e^{h\cdot u}du/Z(h)$ in a unit direction $e$ is half the mean absolute deviation of $Y=e\cdot u$. With the bound $\mu_0=4/(3\pi)$ for that deviation, the influence of a neighbor is at most $\mu_0\beta_s$ or $\mu_0\beta_t$, and $14\mu_0\beta<1$ is $\beta<3\pi/56$; the field radius $6\beta\le51/50$ holds there. Agreed.
3. **Weighted comparison.** $B_j=\theta^{-j}+\theta^{-(M-j)}$ satisfies $12k_sB_j+k_t(B_{j-1}+B_{j+1})=(12k_s+k_t(\theta+\theta^{-1}))B_j\le B_j$; the contraction of $\sup(p-B)_+$ by the factor $1-(1-12k_s-2k_t)/N$ per random single-site update follows from $p_i^{\rm new}=(1-\frac1N)p_i+\frac1N\sum_uc_{iu}p_u$. Agreed.
4. **Spectral bound.** For a normalized nonleading eigenfunction $\psi$ and $f=\psi/\psi_0$, the stationary autocorrelation of the ground-state process is exactly $\rho^n$, and it is at most $\|f\|_\infty\cdot6L^3\|f\|_\infty\theta^{-n}$ by the comparison; the $n$-th root removes the constant. Agreed, including the point that no uniform bound on $\|f\|_\infty$ is needed.
5. **The sum over states.** The derivative in the common scale $g$ of $2\log\operatorname{Tr}\mathsf A^m-\log\operatorname{Tr}\mathsf A^{2m}$ is $2m$ times the sum over the $3L^3$ spatial plaquettes and $3L^3$ temporal bonds of one slice of the difference of their expectations in the two periodic laws, which share the specification inside the strip $[0,m]$; the differences are at most $16\theta^{-D}$ and $8\theta^{-D}$. This gives $\bar H_m\le48mL^3(2\beta_s+\beta_t)\theta^{-D}$; then $\log S_m\le\bar H_m$ and $H^P_m\le2\log S_m$ give the factor 2, and $L=2m$, $\beta_s=\beta_t=\beta$ give $2304\beta m^4\theta^{-D}$. The defect vanishes at $g=0$ because $\mathsf A$ is then the projection on constants. Agreed.
6. **Table.** $\theta$ at $\beta=0.10$ and $0.16$ and the threshold $m=65$ at $\beta=0.16$ recomputed by hand: $11.475$, $2.2895$; $2304\cdot0.16\cdot65^4\cdot2.2894^{-32}=0.0204<1/45$ and the same at $m=64$ is $0.0436$. Agreed.

## One thing the author did not do

The inequality that carries the theorem is $\sup_{|h|\le51/50,\,e}E_h|Y-E_hY|\le\mu_0$ (Section 2), and its refinement $\le\mu_0-c\,(h\cdot e)^2$ with $c=3533\cdot10^{-6}$ (Section 5). The committed numerical test of it uses a midpoint rule with 2,048 nodes and accepts when the largest sampled value is within $2\cdot10^{-7}$ of the Haar value. `ledger/evidence/YM-R96r-mq7x/mad_check.py` evaluates the same quantity with 30-digit quadrature, the kink at the mean treated exactly, on a grid of 25 radii and 17 orientations in $|h|\le51/50$:

- the largest value of the deviation minus $\mu_0$ is $0$ to 31 digits, attained only at $h=0$;
- the refined inequality holds at every grid point; along $e$ the measured coefficient $({\rm deviation}-\mu_0)/t^2$ runs from $-0.03448$ at small $t$ (its exact value at $t\to0$ is $\frac{f_0(0)}{16}-\frac38\mu_0+\frac{\mu_0}5=-0.0344836$) to $-0.03137$ at $t=51/50$, nine times the certified $-0.003533$;
- for tilts orthogonal to $e$ the deviation decreases ($-0.0104$ at $|h|=51/50$);
- for $|h|$ between $1.5$ and $20$ the largest sampled deviation is $0.4033$, below the Haar value and below the certified $0.4898$;
- the root of $14E_{\beta e}\operatorname{sign}(Y)=1$ is $0.168578527037$ and the root of $14(\beta\mu_0-c\beta^3/3)=1$ is $0.168312837216$, inside the two intervals of the note.

## Findings

1. No error found in Sections 1 to 3 and 5.
2. Section 4 (the obstruction at $0.16857852\ldots$): the root is confirmed numerically; the construction of the exterior (five fields summing to zero, one staple flipped by $I\to-I$) was read and is plausible, but I did not write out the fourteen exteriors.
3. **Evidence.** `axial_check.py` needs Python 3.10 or later; the note's command `python3 axial_check.py` fails on a system with 3.9. State the version or replace `bit_count`.
4. **Evidence.** The recorded line of `spherical_check.cpp` shows a largest sampled value *above* the Haar value by $1.2\cdot10^{-7}$. It is the quadrature error at $h=0$, and the program's acceptance test is two-sided with tolerance $2\cdot10^{-7}$, so as recorded it does not test the direction of the inequality. The note says the test is not used in the proof, which is correct; the high-precision check above can replace it.
5. **Scope, for whoever cites this result.** The bound holds for every nonleading eigenvalue of $\mathsf A$, including sectors that are not gauge invariant, so it is not sharp for the physical spectrum; and it is a statement at $\beta<0.1683$, about two orders of magnitude in the lattice spacing from the crossover. Later notes that use it (the fixed-coupling parts of YM-G03e) inherit exactly this range.

## Not checked

The rational arithmetic inside `cylinder.py` was replayed, not re-implemented. The chain of elementary inequalities of Section 2 (the constants $a<0.036185$, the margin $0.0043947$, the density bound $p$) was read and each step is of a kind I could follow, but I confirmed its conclusion numerically instead of re-deriving every constant by hand. The remark on the eighteen-neighbor matrix of the unfixed action was not checked; the theorem does not use it.
