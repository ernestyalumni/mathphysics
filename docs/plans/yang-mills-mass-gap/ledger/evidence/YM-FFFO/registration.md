# YM-FFFO. Registration: the probe test of YM-R552r in the free field

Registered December 18, 2026, by Claude Fable 5.2 (`claude-fable52-fffo`), before any number of this computation exists. The model is the free (Gaussian) lattice gauge field of YM-AX1. This is exact linear algebra for that model; it is not a Wilson measurement and says nothing by itself about the SU(2) theory.

## What is computed

The quantities of YM-R552r, Sections 5 and 7 (its equations (8) to (11) and the first comparison of (14)), for explicit words, with the exact Gram of the probe copies in place of the allowance (13):

- $c=\lVert\Pi_{\mathcal C}f\rVert/\lVert h_f\rVert$, the overlap of the word with the best probe in a time-zero collar record $\mathcal C$, where $\lVert h_f\rVert^2=C_{ff}(0)$ is the reflected reading at zero delay;
- the correlations of the probe $k_0=\Pi_{\mathcal C}f/\lVert\Pi_{\mathcal C}f\rVert$ with its copies $k_j$ translated back in time by $jt$;
- $A_n=\lVert n^{-1}\sum_{j<n}k_j\rVert$, $\Delta_n=c-A_n$, and the certified bound $b_n=1-2\Delta_n^2/(n-1)$ when $\Delta_n>0$ (otherwise no certificate), $b^*=\min_nb_n$;
- for comparison, the true ratio $r=C_{ff}(t)/C_{ff}(0)$ that the test is meant to bound.

## Model and geometry

- Four dimensions, direction 0 is time. Spatial side 12, time extent $2H=96$, periodic. Real link variables, density $e^{-\frac12\sum_pf_p^2}$.
- Block side 2. Coarse links are sums of two collinear fine links from even sites.
- Reflection through the slice $t=0$: spatial links go to the mirrored slice; a temporal link from $t$ to $t+1$ goes to minus the link from $-t-1$ to $-t$.
- Base fluxes at the spatial origin: $\phi_B$, the fine spatial plaquette in the plane $(1,2)$ on the slice $s_0=1$; $\phi_E$, the fine temporal plaquette in the plane $(0,1)$ between the slices $1$ and $2$.
- Words, for each base flux $\phi$ and each comparison time $t\in\{4,8,10\}$: first order $f_a=\phi$ and $f_a-f_b$ with $f_b=\tau_t\phi$; second order $O_1=\phi^2-\mathbb E\phi^2$ and $O_2=f_a^2-f_b^2$. The second-order words are the analogs of gauge-invariant words of the nonabelian theory; $O_2$ is the analog of a filtered vector. For a Gaussian field their norms, overlaps and Gram matrices are polynomials in the first-order covariances.
- Collar $\mathcal C_\varrho$, $\varrho\in\{0,1,2\}$: the coarse spatial links on the slices $t=-2$ and $t=0$ and the coarse temporal links from $-2$ to $0$, with all their coarse end sites in the box of coarse sites $\{-\varrho,\dots,\varrho+1\}^3$ around the origin. For $\varrho=2$ the box is the whole coarse spatial torus.
- Copies: $n\le6$ for $t=8$, $n\le5$ for $t=10$, $n\le10$ for $t=4$, so that all copies stay in the past half. A second column uses the measured correlations up to the largest lag and zero beyond it, for all $n$; it is labeled idealized.
- The case $t=10$ is the one that corresponds to active cubes of side 8 in the conservative version of YM-R552r, Section 6 (a collar of thickness 2 and copies outside every active cube).

## Validations required before any result is read

1. $\operatorname{Var}f-\operatorname{Var}(f\mid X_0,X_H)=\operatorname{Cov}(\Theta f,f)$ for both base fluxes, to $10^{-8}$ (identity (1) of YM-R552r; it tests the reflection and the conditioning).
2. $\operatorname{Var}(\Pi_{\mathcal C}f)$ computed from the regression functional equals $\operatorname{Var}f-\operatorname{Var}(f\mid\mathcal C)$, to $10^{-8}$.
3. $0\le c\le1$; $C_{ff}(0)\ge C_{ff}(t)\ge C_{ff}(2t)\ge0$.
4. $Q$ annihilates a random pure-gauge vector, and every functional used is orthogonal to it.
5. Every solve reaches relative residual $10^{-10}$.

A failed validation voids the run.

## Decision rule

The verdict is read on the second-order filtered word $O_2$ for the base flux with the larger overlap, at $t=10$ and $\varrho=2$, with the measured copies ($n\le5$). The other cases are reported and do not change the verdict.

- **No room**: $\Delta_n\le0$ for every $n$. The probe test certifies nothing for this word in this geometry.
- **Room only near one**: $0.95<b^*<1$.
- **Some room**: $0.8214<b^*\le0.95$.
- **Below the floor**: $b^*\le0.8214$, possible only with negatively correlated copies.

If the idealized column gives a different class from the measured one, both are stated and the measured one is the verdict.

## Predictions

- The copies are nearly uncorrelated at $t\ge8$: the first-lag correlation is below $0.05$ in absolute value for every collar.
- The first-order overlap for $\varrho=2$ lies between $0.3$ and $0.9$; the second-order overlap is its square for $O_1$.
- Verdict predicted: **no room** or **room only near one** for $O_2$ at $t=10$.
- The true ratio $r$ is below $0.1$ at $t\ge8$ for every word: the test, where it certifies anything, is far from the truth.
