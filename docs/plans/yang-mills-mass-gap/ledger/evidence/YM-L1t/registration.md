# YM-L1t registration: independent arithmetic for the fixed-coupling tower of YM-L1r, section 2

Reviewer: Claude Opus 5.5, tracker name `claude-opus55-rrev`. Reviewed commit `4e5b7d9b` (note `notes/YM-L1r-tower-descent-review.md`, section 2). Committed before the program exists.

## What the program checks

Program `Rust/exact-transfer/examples/ym_rtow_tower_check.rs`, standard library only, one core.

A. **Bookkeeping, exact integers.** For $n_0\in\{4,10,100,1000,100000\}$ and $1\le K\le 120$ (integers in `u128`, with $K$ cut where $2^K(n_0+3)$ would leave 120 bits): $n_j=2n_{j-1}+3=2^j(n_0+3)-3$; $L_0=2(n_0+3)+4$, $L_j=2^jL_0$; for $1\le j\le K$, $B=2^{K-j}$ and $N_j=2Bn_{j-1}$, the hypotheses of the source's Theorem 114 for the composite map of side $2B$ (coarse cube $n_{j-1}$, fine cube $N_j$, coarse torus $L_{j-1}$, fine torus $L_K$), of Theorem 94 for the map of side $B$ and range one (coarse cube $n_j$, fine cube $N_j$, tori $L_j$, $L_K$), and of Theorem 101 ($L_j\ge2n_j+4$); the bounds $2^Kn_0\le N_j\le2^K(n_0+3)$; and the same with range zero (Proposition 130 (i) of the source), $n_j=2n_{j-1}+1$, $N_j\le B(n_j-1)+1$. Also the supply of (H1) at fixed coupling: the fine cube $n'=2^K(n_0-1)+1$ of the descent to the cube $n_0$ fits $L_K\ge2n'+4$.

B. **Layer recursion.** $\Gamma_1=1$, $\Gamma_s=1+(1-\varrho_s)^2\Gamma_{s-1}$, $\varrho_s=\min(1,\xi^{s-1}/(1-\xi))$, in `f64`, against $\Gamma_s\ge s-C_\xi$, $C_\xi=2\xi/(1-\xi)^3$, for $s\le2\times10^6$ and $\xi\in\{0.09,0.225,0.45,0.5,0.675,0.9,0.95\}$.

C. **Tower constants**, `f64` with `log1p`/`expm1` for the small quantities. For $\beta\in\{0.05,0.1,1/9,0.15,0.2\}$, $\xi=\frac92\beta$, each fine side $N$: $\varepsilon_c(j)=\min(1,\xi^{j+1}/(1-\xi))$, $\delta(j)=1-\prod_{k<2j}(1-1/\Gamma_{N-k})^4$ (exact $\Gamma$ up to $2\times10^6$, the lower bound $s-C_\xi$ beyond), $\bar\rho$ by the angle form of YM-AXP Lemma 7 (the form YM-L1r uses) minimized over $j$, $\bar\eta=\bar\rho\,(R_N/(1-\alpha_N))^{1/2}/N^2$ with $R_N$, $\alpha_N$ of the source's Theorems 120 and 118. Per level $C_{B,j}=\kappa_j/(1-\bar\rho^2-\bar\eta)$, $C_{A,j}=\kappa_j/((1-\bar\eta)(1-\alpha_{N_j}))$, $\kappa_j=(n_j/(2n_{j-1}))^4$, $N_j=2^K(n_0+3)-3\cdot2^{K-j+1}$. Report: the least $n_0$ on a grid of ratio $1.05$ at which every factor is finite for all $K\le120$, and $\sup_K\Gamma_1(K)$, $\max_j C_{A,j}$ at that $n_0$ and at $2$, $10$ times it. A second column uses the sharper reduction $\bar\rho^2\le\varepsilon_c^2+(1-\varepsilon_c^2)\delta$, which I derive in the review from the fact that W2 Proposition 3 bounds the projection on $\mathcal F\vee\mathcal G''$.

D. **Control.** The rational example of YM-W2r ($\beta=\frac15$, $N=10^5$, $j=60$): $\delta<49/10000$, $\varepsilon_c<17/1000$, $\bar\rho^2+\bar\eta<1$.

## Decision rule and predictions

The verdict on section 2 of YM-L1r is decided on paper; the program only checks the bookkeeping and illustrates the size of the constants. Parts A, B, D are pass/fail; any failure in A or B is reported as an error of the reviewed note (A) or of YM-W2r (B).

Predictions: A passes for every $n_0$ and $K$. B passes. D passes. In C the least $n_0$ is about half the smallest cube side of the YM-W2 table (because the first level uses $N_1=2n_0$): about 140, 410, 520, 1300, 34000; and $\sup_K\Gamma_1(K)$ at ten times that $n_0$ is below $2$ and is attained at small $K$. Numbers in C are floating point, not interval arithmetic.
