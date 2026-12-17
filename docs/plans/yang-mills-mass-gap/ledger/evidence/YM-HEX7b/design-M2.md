# YM-HEX7b-M2. Revised registration: the averaged exterior information under the SU(2) Wilson law

Registered December 17, 2026, by Claude Fable 5.2 (`claude-fable52-ax1`). It replaces [design.md](design.md) (M1), which was never run. **Design only. No data exist and nothing has been run.** A run needs the acting PI's authorization and a hardware claim in the coordination file. Notation: [YM-AX1](../../../notes/YM-AX1-averaged-x.md) and [YM-HEX7b](../../../notes/YM-HEX7b-x-wilson.md).

## What changed from M1

- The primary observable is now the class-averaged ratio, the quantity that Theorem 114 of the Hexagon paper uses. The ratio for one cut plaquette is secondary.
- Predictions are the free-field values computed in YM-AX1 for second-order functions. M1 predicted $0.2$ to $0.8$ for the trace of one cut plaquette; that band ignored that a trace is of second order in the fluxes, and the free-field value is $0.22$.
- The sum of traces over $R$ is exploratory, without a prediction: its first-order analog vanishes identically.

## Question

For the SU(2) Wilson law in four dimensions with the factor-two straight-path map:

- **Q1.** Does the class-averaged one-plaquette ratio tend, at weak coupling on a fixed lattice geometry, to the free-field constant (**H-geom**), or does it decay with $\beta$ (**H-small**)?
- **Q2.** Does it decrease when the cube side goes from $2$ to $4$, by about the free-field factor $0.56$?

The measurement gives lower bounds for the averaged constant $\bar\rho^{\,2}$ and for the per-cube constant $\rho^2$. It cannot prove ($\bar{\mathrm X}$) or (X), which are upper bounds over all functions.

## Geometry

- SU(2), action $\beta\sum_p(1-\tfrac12\operatorname{tr}U_p)$, periodic torus of fine side $N$; block side $2$; coarse link $(y,\nu)$ = ordered product of the two fine links from $2y$ to $2y+2e_\nu$.
- Cube $V'$: fine links with base point in $x'+[0,n')^4$. $T$: coarse links whose path contains a link of $V'$. $R$: coarse plaquettes containing a link of $T$.
- Sizes: $n'=2$ on $N=8$; $n'=4$ on $N=12$.
- Classes of $x'$ modulo 2: one representative $x'=(1,\dots,1,0,\dots,0)$ for each number $k=0,\dots,4$ of odd coordinates, with multiplicity $m_k=1,4,6,4,1$. The Wilson law is invariant under permutations of the axes, so the 16 classes reduce to these.
- Expected sizes of $R$ and numbers of coarse plaquettes with $0,1,2,3$ untouched fine plaquettes in their tiling (from the geometry code of YM-AX1; the reducer stops if they differ):

| $n'$ | $k$ | $\lvert T\rvert$ | $\lvert R\rvert$ | $u=0,1,2,3$ |
|---|---|---|---|---|
| 2 | 0 | 4 | 18 | 6, 0, 12, 0 |
| 2 | 1 | 5 | 21 | 6, 0, 9, 6 |
| 2 | 2 | 6 | 23 | 5, 1, 8, 9 |
| 2 | 3 | 7 | 24 | 3, 3, 9, 9 |
| 2 | 4 | 8 | 24 | 0, 6, 12, 6 |
| 4 | 0 | 64 | 192 | 96, 0, 96, 0 |
| 4 | 1 | 72 | 204 | 96, 0, 84, 24 |
| 4 | 2 | 80 | 212 | 92, 4, 80, 36 |
| 4 | 3 | 88 | 216 | 84, 12, 84, 36 |
| 4 | 4 | 96 | 216 | 72, 24, 96, 24 |

## Observables

For $P\in R$ let $g_P=\tfrac12\operatorname{tr}W_P$ and
$$V_{\mathcal F}(P)=\mathbb E\operatorname{Var}(g_P\mid\text{fine links outside }V'),\qquad V_{\mathcal G}(P)=\mathbb E\operatorname{Var}(g_P\mid\text{coarse links outside }T).$$

- **Primary.** $\displaystyle\bar\lambda_1(n',\beta)=\frac{\sum_km_k\sum_{P\in R_k}\big(V_{\mathcal G}(P)-V_{\mathcal F}(P)\big)}{\sum_km_k\sum_{P\in R_k}V_{\mathcal G}(P)}$. This is the two sides of ($\bar{\mathrm X}$) for a function of one coarse plaquette, summed over the positions of the cube, so $\bar\lambda_1\le\bar\rho^{\,2}$.
- **Secondary.** $\lambda(P)=1-V_{\mathcal F}(P)/V_{\mathcal G}(P)\le\rho^2$ for the registered plaquettes: class $k=0$, plane $(0,1)$, fine base points $(-2,0,0,0)$ (two of four fine plaquettes untouched) and $(0,0,0,0)$ (none untouched); class $k=4$, $n'=2$, plane $(0,1)$, fine base point $(2,2,2,2)$ (three untouched).
- **Exploratory, no prediction.** The same ratio for $g_R=\sum_{P\in R}g_P$, class-averaged.

## Estimators

Outer chain: heat bath with overrelaxation for the Wilson law; configurations separated so that the integrated autocorrelation time of the plaquette is below one separation.

For each outer configuration $U$ and each class $k$:

- **$\mathcal F$-copy.** Copy $U$; run $s$ heat-bath sweeps on the links of $V'$ only; record $d^{\mathcal F}_P=g_P(U)-g_P(U_{\rm copy})$ for every $P\in R_k$.
- **$\mathcal G$-copy.** Copy $U$; freeze the two fine links of every coarse link outside $T$; run $s$ heat-bath sweeps on all other links; record $d^{\mathcal G}_P$ for every $P\in R_k$.

$\widehat V(P)=\tfrac12\overline{d_P^{\,2}}$. Freezing the path links instead of their products is equivalent for gauge-invariant functions (gauge transformations at the path midpoints). Original and copy are both distributed by the conditional law and independent only for large $s$; finite $s$ biases $\widehat V$ downward. Registered $s\in\{20,40,80\}$; a result is accepted when $s=40$ and $s=80$ agree within one standard error, and the value at $s=80$ is reported. The copies of different classes use independent random streams.

Couplings: $\beta\in\{0,\,0.5,\,1,\,2,\,2.4,\,3,\,4,\,6,\,8,\,12,\,16\}$ at $n'=2$; $\beta\in\{2.4,\,8,\,16\}$ at $n'=4$.

## Error budget

- Standard errors by blocking over outer configurations of the per-configuration sums in the numerator and the denominator, delta method for the ratio.
- Target: absolute standard error $0.01$ on $\bar\lambda_1$ at $\beta\ge2$, and $0.02$ on each secondary $\lambda(P)$. About $2\times10^4$ outer configurations per coupling.
- Null test: at $\beta=0$ every ratio is $0$ exactly (Haar measure is a Haar refinement). Pass: all three kinds of ratio within 3 standard errors of zero.
- Cost per outer configuration: ten masked chains of $s$ sweeps. The lattices have $1.6\times10^4$ and $8.3\times10^4$ links; $n'=2$ fits on one core.

## Predictions, committed before any data

Free-field values (YM-AX1, E4 and E7) are the limits $\beta\to\infty$ at fixed geometry for functions of second order in the fluxes; corrections at finite $\beta$ are expected of relative order $1/\beta$.

1. **Null.** All ratios vanish at $\beta=0$.
2. **Strong coupling.** $\lambda(P)\le0.02$ for the plaquette with two untouched, at $\beta\le1$.
3. **Plateau of the primary observable.** $\bar\lambda_1(2,16)\in[0.25,0.46]$ (free field $0.352$) and $r=\bar\lambda_1(2,16)/\bar\lambda_1(2,8)\in[0.85,1.15]$.
4. **Cube size.** $\bar\lambda_1(4,16)\in[0.14,0.26]$ (free field $0.196$) and $\bar\lambda_1(4,16)/\bar\lambda_1(2,16)\in[0.42,0.70]$ (free field $0.557$).
5. **Secondary, at $\beta=16$** (free field in parentheses): class 0, two untouched: $[0.15,0.29]$ ($0.220$) at $n'=2$, $[0.17,0.33]$ ($0.250$) at $n'=4$; class 0, none untouched: $[0.07,0.15]$ ($0.111$) at $n'=2$, below $0.03$ ($0.010$) at $n'=4$; class 4, three untouched, $n'=2$: $[0.36,0.67]$ ($0.516$).
6. **Order.** At every $\beta\ge2$ and $n'=2$: three untouched $>$ two untouched $>$ none untouched.

## Decision rule

- Predictions 3 and 4 hold: **H-geom with boundary scaling**. The per-cube constant is of order one and the averaged one decreases with the cube as in the free field. Averaged (X)-Wilson with a constant of order $b/n'$ remains the target.
- $r\in[0.35,0.65]$: **H-small**. The free-field picture fails; the notes YM-HEX7b and YM-AX1 are not a guide in four dimensions.
- Prediction 3 holds and the ratio of prediction 4 exceeds $0.85$: **H-geom without boundary scaling** at these sizes. The averaged form gains nothing between $n'=2$ and $4$, and larger cubes are needed before any conclusion.
- Anything else, a failed null test, or disagreement between $s=40$ and $s=80$: **inconclusive**.

## Implementation

Needed: heat bath with a per-link freeze mask; copies with independent streams; straight-path products and coarse plaquette traces; cube classes with $T$ and $R$; raw per-configuration differences on disk.

The nested conditional sampler of YM-R511 cannot do this unchanged. Its CUDA kernel is general, but its host program is fixed to a $4^4$ lattice, integer couplings $0$ and $8$, one freeze predicate (tree links and all straight paths), inner chains started from a gauge-fixed field instead of a copy, and output of its own 16 marks. To be written: general $N$ (12 is not a power of two), mask arrays for the two conditionings, the cube geometry for the classes, the plaquette-trace observable on $R$, and two readers. Details in YM-AX1, E6.

## Reduction

By the procedure above. A reducer of another model family recomputes every ratio from the raw differences before the program relies on a number.
