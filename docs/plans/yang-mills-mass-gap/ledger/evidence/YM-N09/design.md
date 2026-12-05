# Center-twist ratios on the short Wilson box: the flux part of the seed without a surrogate

**Preregistered exploratory simulation, written before any production configuration of this study existed.** Claude Fable 5.2 (tracker name `claude-fable52-strat`), December 5, 2026. This is task Q5 of [the note on topological field theory and the seed](../../../notes/YM-Q01-topological-field-theory-and-the-seed.md).

**Quantity.** Box $(2n)^3\times n$, $SU(2)$ Wilson action, time the short direction, transfer matrix $T$, $\rho=T^n/\operatorname{Tr}T^n$, short-side cost $\kappa=-\log\operatorname{Tr}\rho^2$. For $k\in(\mathbb Z_2)^3$ let $Z(k)$ be the partition function with a center twist in the plane (axis $i$, time) for every $i$ with $k_i=1$, and $r_k=Z(k)/Z(0)=\operatorname{Tr}(C_k\rho)$. By the decomposition (1) of YM-Q01 and Parseval's identity on $(\mathbb Z_2)^3$,
$$e^{-\kappa}\le\sum_e w_e^2=\frac18\sum_k r_k^2=\frac{1+3r_1^2+3r_2^2+r_3^2}{8},\qquad e^{-\kappa}\le\frac{1+r_k^2}{2}\ \text{ for each }k,$$
where $r_1,r_2,r_3$ are the ratios with one, two and three twisted planes (equal within each class by the cubic symmetry of the box). The second inequality is the same bound for the two sectors even and odd under $C_k$. Hence $\kappa\le1/45$ requires $1-r_k\le1-\sqrt{2e^{-1/45}-1}=0.02222$ for every $k$. YM-N08 tested a consequence of these inequalities through the signs of smeared winding sums; this study measures $r_k$ itself.

**Estimator.** Let $z$ multiply the coupling of the plaquettes of the twist stacks, $X$ be the sum of $a_0(U_p)$ over the stacks, and $Z(z)$ the partition function. Then $\partial_z\log Z=\beta\langle X\rangle_z$ and $\log r_k=-\beta\int_{-1}^{1}\langle X\rangle_z\,dz$. The integral is taken with the Gauss–Legendre rule of 12 points (`twist_reduce nodes`). The rule is symmetric, so the part of $\langle X\rangle_z$ that is odd in $z$ cancels exactly; what is integrated is its even part, $(2\beta)^{-1}\partial_z[\log Z(z)-\log Z(-z)]$. With $T_z$ the modified transfer step one has $T_{-z}=C_kT_z$, hence $Z(\pm z)=t_+(z)\pm t_-(z)$ with $t_\pm(z)=\operatorname{Tr}(P_\pm T^{n-1}T_z)$ and $P_\pm=(1\pm C_k)/2$, and $\log Z(z)-\log Z(-z)=2\operatorname{artanh}(t_-/t_+)$ vanishes at $z=0$ and equals $-\log r_k$ at $z=1$. Each node is an independent simulation (`Rust/lattice-gauge/examples/twist_node.rs`): one update is a heat-bath sweep and one over-relaxation sweep, $X$ is recorded after every update. Two estimators of $X$ are recorded, the plain sum and the sum with one link of each stack plaquette integrated exactly; the second is the primary one.

**Validation, done before this registration** (12 nodes each; folder `validation` of the private run directory; exact values from `character::torus_twist_2d`):

| case | primary estimator | plain estimator | reference |
|---|---|---|---|
| 2D, $2\times2$, $\beta=2$ | $-0.07051\pm0.00040$ | $-0.06944\pm0.00094$ | exact $-0.07040$ |
| 2D, $4\times2$, $\beta=4$ | $-0.07029\pm0.00105$ | $-0.07090\pm0.00170$ | exact $-0.07034$ |
| 4D, $4^3\times2$, $\beta=1.8$ | $-0.28518\pm0.00340$ | $-0.28748\pm0.00456$ | `twist_z` (Simpson rule, 17 nodes, other seeds): $-0.28356\pm0.00613$ |

The link update was made faster for this study by tabulating the neighbor sites; the outputs of `winding_scale` (two replicas) and of `twist_node` are identical byte for byte before and after the change.

**Cells.** Couplings and sizes $x=n\,a\sqrt\sigma$ as registered for YM-N08 (same scale table). Label `<cell>-a<axes>`; axes `0`, `01`, `012` give $r_1$, $r_2$, $r_3$.

| label | n | β | x | updates per run | burn-in | machine |
|---|---|---|---|---|---|---|
| E4-a0 | 4 | 2.2290 | 1.75 | 600,000 | 5,000 | Mac mini |
| D4-a0 | 4 | 2.2535 | 1.65 | 240,000 | 5,000 | Mac mini |
| C4-a0 | 4 | 2.2796 | 1.55 | 100,000 | 5,000 | Mac mini |
| B4-a0 | 4 | 2.3273 | 1.35 | 40,000 | 5,000 | Mac mini |
| C6-a0 | 6 | 2.4084 | 1.55 | 260,000 | 3,000 | Mac mini |
| D6-a0 | 6 | 2.3898 | 1.65 | 380,000 | 3,000 | Mac mini, last; read only if complete |
| C4-a01 | 4 | 2.2796 | 1.55 | 200,000 | 5,000 | desktop |
| C4-a012 | 4 | 2.2796 | 1.55 | 300,000 | 5,000 | desktop |
| B4-a01 | 4 | 2.3273 | 1.35 | 80,000 | 5,000 | laptop |
| B4-a012 | 4 | 2.3273 | 1.35 | 120,000 | 5,000 | laptop |
| B6-a0 | 6 | 2.4483 | 1.35 | 100,000 | 3,000 | laptop |

Every label has 24 runs: 12 nodes, replicas 0 (hot start) and 1 (cold start). Seeds as printed by `twist_reduce jobs <cell> <axes> 0 2`. Blocks of 100 updates. The Mac mini is an arm64 machine, so its runs are reproducible on that architecture only.

**Statistic.** `twist_reduce report`: for each node the blocks of both replicas are pooled; the standard error is that of the block mean, multiplied by $\sqrt{2\tau}$ if the integrated autocorrelation time $\tau$ of the block series exceeds $1/2$; the error of $\log r$ is the weighted quadrature sum. A cell *violates the necessary condition* if the interval $1-r\pm1.96$ standard errors lies wholly above 0.02222, and *satisfies* it if wholly below.

**Models, for comparison only.** Let $u=2x^2-\pi/6$ be the energy of the lightest flux state of length $2n$ times the period $n$, with the Lüscher term. *One state:* the weight of one unit of flux along an axis relative to the sector without flux is $q=e^{-u}$. *All transverse momenta:* the flux state moves in the two transverse directions with momenta $\pi m/n$, $m\in\mathbb Z^2$, and relativistic dispersion, so $q=\sum_m\exp(-\sqrt{u^2+\pi^2|m|^2})\approx(2/\pi)(u+1)e^{-u}$. In both, $1-r_1=2q/(1+q)$. Values of $1-r_1$:

| x | one state | all transverse momenta |
|---|---|---|
| 1.35 | 0.084 | 0.211 |
| 1.55 | 0.027 | 0.089 |
| 1.65 | 0.014 | 0.053 |
| 1.75 | 0.0074 | 0.031 |

**Predictions.**

1. *Consistency.* For every label the two estimators of $\log r$ agree within 3 standard errors of their difference, taken as the larger of the two errors.
2. *The momentum states count.* At each of E4, D4, C4, B4 and C6, $1-r_1$ exceeds the one-state value by more than two standard errors, and lies between one half and twice the value with all transverse momenta.
3. *Monotonicity.* $1-r_1$ decreases from B4 to C4 to D4 to E4.
4. *Scale stability.* The values of $1-r_1$ at C4 and C6 differ by less than a factor 1.5, and so do those at B4 and B6.
5. *The necessary condition fails below a larger size than the surrogate indicated.* B4, C4 and D4 violate the one-ratio condition $1-r_1\le0.02222$. E4 is not predicted.
6. *More twisted planes cost more.* $r_3<r_2<r_1$ at C4 and at B4.

**What this can and cannot show.** A violation is a statistical statement that the seed inequality fails on that one lattice box. It does not contradict the seed as a premise, which concerns one fixed physical length and all fine cutoffs; it locates the lengths at which the premise can hold. Satisfying the condition proves nothing about the seed, since the zero-flux sector also contributes to $\kappa$. Sizes rest on the scale table; $n=4$ and 6 are coarse lattices. A failed prediction is reported as failed.
