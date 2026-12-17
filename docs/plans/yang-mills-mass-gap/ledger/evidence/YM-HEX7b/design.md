# YM-HEX7b-M1. Registration: exterior information of one cube under the SU(2) Wilson law

Registered December 17, 2026, by Claude Fable 5.2 (`claude-fable52-hex7b`). **Design only. No data exist and nothing has been run.** The run needs the acting PI's word and a hardware claim in the coordination file. Definitions and notation are those of [YM-HEX7b](../../../notes/YM-HEX7b-x-wilson.md).

## Question

For the ordinary SU(2) Wilson law in four dimensions, with the factor-two straight-path map, does the exterior information of a coarse plaquette cut by the boundary of a cube tend to zero at weak coupling on a fixed lattice geometry, or to a constant of the geometry? And does the averaged exterior information decrease when the cube grows?

- **H-small.** The ratio $\lambda(g_1)$ defined below decreases like $1/\beta$ at large $\beta$.
- **H-geom.** $\lambda(g_1)$ tends to a constant in $(0,1)$ that does not depend on $\beta$. This is what the exact two-dimensional control shows and what the note predicts.

The measurement gives lower bounds for $\rho^2$. It can refute smallness of $\rho$. It cannot prove hypothesis (X), which is an upper bound over all functions and all coarse exteriors.

## Geometry

- Gauge group SU(2), Wilson action $\beta\sum_p(1-\tfrac12\operatorname{tr}U_p)$, periodic torus of fine side $N$ in all four directions.
- Block side $b=2$. Coarse link $(y,\nu)$: the ordered product of the two fine links from $2y$ to $2y+2e_\nu$.
- Cube $V'$: the fine links with base point in $x'+[0,n')^4$.
- Runs: (A) $N=8$, $n'=2$, $x'=(0,0,0,0)$; (B) $N=8$, $n'=2$, $x'=(1,1,1,1)$; (C) $N=12$, $n'=4$, $x'=(0,0,0,0)$. These are the smallest tori allowed by $N\ge2n'+4$.
- $T$: coarse links whose path contains a link of $V'$. $R$: coarse plaquettes that contain a link of $T$.

## Observables

For a gauge-invariant function $g$ of the coarse field,
$$V_{\mathcal F}(g)=\mathbb E\operatorname{Var}(g\mid\text{fine links outside }V'),\qquad V_{\mathcal G}(g)=\mathbb E\operatorname{Var}(g\mid\text{coarse links outside }T),\qquad\lambda(g)=1-\frac{V_{\mathcal F}(g)}{V_{\mathcal G}(g)} .$$
Then $0\le\lambda(g)\le\rho^2$, and for a function $F$ invariant under translations the averaged constant satisfies $\bar\rho^2\ge\lambda$ computed with the class average of the two variances.

Functions for runs A and C:

- $g_1=\tfrac12\operatorname{tr}W_P$ for the coarse plaquette $P$ in the plane $(0,1)$ with fine base point $(-2,0,0,0)$. Two of its four fine plaquettes in that plane contain no link of $V'$.
- $g_2=\tfrac12\operatorname{tr}W_P$ for the coarse plaquette in the plane $(0,1)$ with fine base point $(0,0,0,0)$. All four of its fine plaquettes in that plane contain links of $V'$.
- $g_3=\sum_{P\in R}\tfrac12\operatorname{tr}W_P$, all planes.

Functions for run B: $g_1=\tfrac12\operatorname{tr}W_P$ for the coarse plaquette in the plane $(0,1)$ with fine base point $(2,2,2,2)$, three of whose four fine plaquettes in that plane contain no link of $V'$; $g_3$ as above with the $R$ of run B; $g_2$ is not defined, because no coarse plaquette of that plane has all four fine plaquettes touched.

The reducer first lists, for each registered plaquette, which of its four fine plaquettes contain a link of $V'$, and stops if the counts differ from those stated here.

## Estimators

Outer chain: heat bath with overrelaxation for the Wilson law on the torus; configurations separated by enough sweeps that the integrated autocorrelation time of $g_3$ is below one in units of the separation.

For each outer configuration $U$:

- **$\mathcal F$-pair.** Copy $U$. In the copy, run $s$ heat-bath sweeps over the links of $V'$ only, all other links frozen. Record $d_{\mathcal F}=g(U)-g(U_{\text{copy}})$.
- **$\mathcal G$-pair.** Copy $U$. In the copy, freeze the two fine links of every coarse link outside $T$ and run $s$ heat-bath sweeps over all other links. Record $d_{\mathcal G}=g(U)-g(U_{\text{copy}})$.

$\widehat V=\tfrac12\overline{d^2}$ in each case. Freezing the individual path links instead of their products gives the same conditional law for gauge-invariant functions, because the gauge transformations at the midpoints of the frozen paths preserve the law, the function and the products. The original and the copy are both distributed by the conditional law; they are independent only in the limit of large $s$, and a finite $s$ biases $\widehat V$ downward. Registered values $s\in\{20,40,80\}$; a value of $\lambda$ is accepted when the results at $s=40$ and $s=80$ agree within one standard error, and the reported number is the one at $s=80$.

Couplings: $\beta\in\{0,\,0.5,\,1,\,2,\,2.4,\,3,\,4,\,6,\,8,\,12,\,16\}$ for runs A and B; $\beta\in\{2.4,\,4,\,8,\,16\}$ for run C.

## Error budget

- Standard errors by blocking over outer configurations, with the delta method for the ratio.
- Target: absolute standard error at most $0.01$ on each $\lambda$ at $\beta\ge2$. With the relative error of a variance estimate about $\sqrt{2/n}$ times a kurtosis factor of order one, this needs about $4\times10^4$ outer configurations per coupling.
- Null test: at $\beta=0$ the law is a Haar refinement and $\lambda=0$ exactly for every $g$. The pipeline passes if $\lvert\widehat\lambda\rvert\le3$ standard errors for $g_1,g_2,g_3$.
- Cost: the lattices have $1.6\times10^4$ and $8.3\times10^4$ links. One core suffices for runs A and B; a GPU is optional.

## Predictions, committed before any data

1. **Null.** $\lambda=0$ at $\beta=0$ (exact).
2. **Strong coupling.** $\lambda(g_1)\le0.02$ at $\beta\le1$. Leading order: $\lambda(g_1)\approx u(\beta)^4$ with $u=I_2(\beta)/I_1(\beta)$, about $0.003$ at $\beta=1$.
3. **Weak coupling, the deciding quantity.** $r=\lambda(g_1;\beta=16)/\lambda(g_1;\beta=8)$ in run A. Predicted: $0.85\le r\le1.15$.
4. **Size of the plateau.** $0.2\le\lambda(g_1;\beta=16)\le0.8$ in run A. This band is a guess from the two-dimensional control, where the limit is $1/2$; the Gaussian value for this geometry has not been computed.
5. **Cut against uncut.** $\lambda(g_2)<\lambda(g_1)$ at every $\beta\ge2$ in run A.
6. **Larger cube.** $\lambda(g_3)$ in run C is at most $0.9$ times $\lambda(g_3)$ in run A, at $\beta=8$ and at $\beta=16$.
7. **More of the plaquette outside.** $\lambda(g_1)$ in run B exceeds $\lambda(g_1)$ in run A at $\beta=16$ (control: $3/4$ against $1/2$).

## Decision rule

- $r\in[0.85,1.15]$ and prediction 4 holds: **H-geom**. Hypothesis (X) with a small constant is then excluded at weak coupling for this map in four dimensions, and the per-cube form should not be pursued as an input with a small constant.
- $r\in[0.35,0.65]$: **H-small**. The prediction of the note fails in four dimensions and the control is not a guide.
- Any other $r$, or a failed null test, or disagreement between $s=40$ and $s=80$: **inconclusive**; nothing is concluded.
- Prediction 6 decides only whether the averaged form is worth a dedicated study; its failure does not affect the reading of $r$.

## Requirements on the code

- A heat bath with a per-link freeze mask.
- A copy operation and independent random streams for the copies.
- The straight-path products and the trace of a coarse plaquette.
- Optional cross-check: the same pipeline for the two-dimensional Z2 theory, against the exact values of `Rust/exact-transfer/examples/ym_hex7b_x_wilson.rs`.

Whether the existing lattice code already has a freeze mask was not checked.

## Reduction

By the procedure above. A reducer of another model family repeats the reduction from the raw differences before the program relies on any number.
