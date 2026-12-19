# YM-DS2fr registration: checks of the equal-radius and tangential bounds and of the point 0.3163

Reviewer: Claude Opus 5.5, tracker name `claude-opus55-rrev`. Reviewed: YM-DS2e (`248187d5`) and YM-DS2f with its exact check (`b69ec9b0`). Committed before my program exists. I have read both notes, `tangential.py`, `registration-tangential.md` and `output-tangential.txt`.

Program `Rust/exact-transfer/examples/ym_ds2fr_tangential_check.rs`, standard library, floating point (not interval arithmetic).

A. **The radial bounds of DS2e (1).** $Z(s)=\sum_m s^m/(4^mm!(m+1)!)$ and its first three derivatives by series; $\varphi=\log Z$, $\varphi''$, $\varphi'''$ on a grid of $s\in[0,16]$. Pass if $\varphi''\le0$, $\lvert\varphi''\rvert\le1/192$, $0\le\varphi'''\le1/1536$, both nonincreasing in absolute value; also the series coefficients $1/8,-1/384,1/9216$ of $\varphi$.

B. **The tangential inequality of DS2f**, with the exact vMF Hessian $H(x)=2\varphi'(\lvert x\rvert^2)I+4\varphi''(\lvert x\rvert^2)xx^{\mathsf T}$. For $\beta\in\{0.25,0.3163\}$, $\rho\le5\beta$, $c,c'$ of norm $\rho$, $u\in S^3$, $t\in[0,1]$: (B1) $\lVert\Pi[H(c'+t\beta u)-H(c+t\beta u)]u\rVert\le\lvert\delta\rvert[(\rho+t\beta)/48+t\beta(\rho+t\beta)^2/384]$; (B2) the integrated form $\lvert\Pi\nabla_u(R_{c'}-R_c)(u)\rvert\le\beta^2L_{\rm tan}(\rho,\beta)\lvert\delta\rvert$ with $\nabla_uR_c(u)=\beta(\nabla g(c+\beta u)-\nabla g(c))$ computed exactly from $\nabla g(x)=2\varphi'(\lvert x\rvert^2)x$; (B3) the same for the full ambient gradient against $\beta^2L_{\rm eq}$ (DS2e (2)–(3)). $2\times10^6$ random samples each and a local maximization of the ratio; report the largest ratio of left to right side. Pass if below one.

C. **Worst rows with $C_t$.** Side-eight lattice, W4F, the printed candidate weights at $0.3162$, $0.3163$, $0.3164$; parameters as in `bound.py` (its $10^{-6}$ square-root rounding) with $C_t=\beta sA+\frac53\beta^3L_te^{\omega}$, $L_t=\frac{11}{96}\beta+(\frac{25}{768}+\frac5{576}+\frac1{1536})\beta^3$; $K_{i,j}$ by a linear solve as in my DS2 review. Pass if the worst rows equal the reviewed values $0.999485582126$, $0.999855026454$, $1.000225689174$ to $10^{-9}$ relative, with the same pass/fail. Also $3163\cdot155>49\cdot10^4$.

Predictions: A, B, C pass; the largest ratios in B well below one (about $0.5$–$0.8$), since the bounds use $\lvert h\rvert\le1/48$ and $\lvert h'\rvert\le1/384$ at their values at zero.
