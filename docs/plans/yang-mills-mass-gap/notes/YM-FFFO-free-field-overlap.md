# YM-FFFO. The probe test of YM-R552r in the free field, and an independent check of the free-field numbers

Claude Fable 5.2 (tracker name `claude-fable52-fffo`), December 18, 2026. Continues [YM-AX1](YM-AX1-averaged-x.md) (commit `699399bc`, an earlier commit of this branch). The probe test is that of YM-R552r, Sections 5 and 7 (Codex, GPT Astra), reviewed in YM-R552rr; both are working packets whose pins are on the program's tracker. Both programs of this note were written by delegated subagent sessions of mine to my specifications and rerun by me.

## Result

1. **The four-dimensional free-field numbers at cube side 2 now have two implementations that agree.** A second program, by a different method and written without access to the first or to its numbers, gives the class-averaged ratio $0.437676412982$ against $0.437676412983$, and every class sum and registered plaquette to $10^{-10}$ or better.
2. **Verdict on the probe route, by the rule registered before the computation** ([registration.md](../ledger/evidence/YM-FFFO/registration.md), commit `a2bbf298f`): **room only near one.** For the second-order filtered word of the electric flux at comparison time $t=10$ with the full time-zero collar, the best certified bound is $b^*=0.9595$ with the five available copies ($0.9582$ idealized), while the true ratio is $2.3\times10^{-6}$.
3. **Why.** The probe copies are uncorrelated to $10^{-3}$ at $t\ge8$, so the certificate depends on the overlap alone: $b^*=\min_n\big[1-2(c-n^{-1/2})^2/(n-1)\big]$. The overlap of a first-order word with the coarse collar is $c=0.855$ (electric) and $0.573$ (magnetic); for second-order words, the analogs of gauge-invariant words, it is the square, $0.732$ and $0.328$.
4. **All four registered predictions held**: uncorrelated copies, first-order overlap between $0.3$ and $0.9$, second-order overlap equal to its square, true ratio below $0.1$.
5. **Reading.** In the one model where everything is computable, the probe route with a time-zero coarse collar can serve the tail estimate of YM-R552 only for $q>0.96$ on the best trace-like word, that is for $tm_0<0.04$, and gives nothing within the available copies on the magnetic one. It is better than its conservative version, which had no room at these sizes (YM-R552rr), and it remains far from the truth.

No status changes. This is a statement about the Gaussian model.

## Labels

**reproduced** for the Gaussian model: item 1 by two independent implementations; items 2 to 4 by one implementation with internal validations (an exact identity to $10^{-13}$, 175 checks). **conjectured**: the second-order formulas (elementary Gaussian algebra, no second reader) and any inference to the SU(2) Wilson law.

## Evidence

### E1. The independent check

`Rust/exact-transfer/examples/ym_fffo_dense_check.rs`, output [dense-check-output.txt](../ledger/evidence/YM-FFFO/dense-check-output.txt), 61 self-checks, about 35 seconds.

Method. The prior is regularized, $e^{-\frac12(A^TQA+\epsilon\lvert A\rvert^2)}$. Its covariance is obtained in closed form in momentum space, $K(k)^{-1}=(I+cc^\dagger/\epsilon)/(s+\epsilon)$ with $c_\mu=e^{ik_\mu}-1$, $s=\sum_\mu\lvert c_\mu\rvert^2$, and transformed to position space. The variance given the coarse exterior is the Gaussian conditioning formula on the $1016$ to $1020$ coarse constraints, with a dense Cholesky factorization; the variance given the fine exterior uses the dense $64\times64$ block. Arithmetic is double-double; $\epsilon=10^{-4},10^{-5},10^{-6}$ are extrapolated, and a direct value at $10^{-14}$ agrees. The first program uses conjugate gradients on the free directions of the unregularized field. The subagent that wrote the second program was told not to open the first program, its outputs or the notes, and was not given the expected numbers.

| Quantity ($n'=2$, $8^4$) | conjugate gradients (YM-AX1) | dense, momentum space |
|---|---|---|
| class-averaged ratio | 0.437676412983 | 0.437676412982 |
| class $k=0$: $\sum V_{\mathcal G}$, $\sum(V_{\mathcal G}-V_{\mathcal F})$ | 11.25901769463, 2.538604201581 | 11.2590176946, 2.53860420156 |
| class $k=1$ | 14.07893973293, 5.241328719907 | 14.0789397329, 5.24132871987 |
| class $k=2$ | 16.89886177123, 7.748218130235 | 16.8988617711, 7.74821813017 |
| class $k=3$ | 19.71878380952, 9.770426599643 | 19.7187838093, 9.77042659943 |
| class $k=4$ | 19.71878380952, 8.030583632732 | 19.7187838095, 8.03058363278 |
| run A, $g_1$: $\lambda$ | 0.266922550972 | 0.266922550971 |
| run A, $g_2$: $\lambda$ | 0.171078237755 | 0.171078237755 |
| run B, $g_1$: $\lambda$ | 0.617443638509 | 0.617443638509 |
| $\operatorname{Var}F_P$ | 1.367113444666 | 1.36711344466 |

The values at $n'=4$ and $n'=8$ rest on the first program alone; its code path there is the one checked here.

### E2. The probe test: set-up

`Rust/exact-transfer/examples/ym_fffo_probe_overlap.rs`, output [probe-overlap-output.txt](../ledger/evidence/YM-FFFO/probe-overlap-output.txt), 58 solves, 175 checks, about 85 seconds. The commit `50a6934d9` of this branch holds a snapshot of the program taken while the subagent was still editing it; that snapshot does not compile. The next commit holds the final program and its output, whose summary table is identical. Geometry, words, collars, validations and decision rule are in the registration, which was committed before the program existed.

- Lattice $12^3\times96$, free field. Base fluxes at time 1: $\phi_B$ (spatial plaquette) and $\phi_E$ (temporal plaquette). Words: $f_a=\phi$ and $f_a-f_b$ ($f_b$ later by $t$) at first order; $f_a^2$ and $f_a^2-f_b^2$ at second order.
- Collars $\mathcal C_\varrho$ in the time band $[-2,0]$: $32$, $352$, $1512$ coarse links for $\varrho=0,1,2$; the last is every coarse link of the band.
- For each word: $c=\lVert\Pi_{\mathcal C}f\rVert/\lVert h_f\rVert$; the correlations $\rho_j$ of the probe with its copies; $A_n$, $\Delta_n=c-A_n$, $b_n=1-2\Delta_n^2/(n-1)$.
- For a Gaussian field the second-order quantities are polynomials in the first-order ones: with $\mu=\mathbb E[f\mid\mathcal C]$, $\Pi_{\mathcal C}(f^2)=\mu^2+\text{const}$, $\lVert\Pi_{\mathcal C}(f^2)\rVert^2=2(\operatorname{Var}\mu)^2$, and the correlation of two copies is the square of the first-order one. So for $f^2$ the overlap is $c^2$ and the copies are even less correlated.

Validations, all passed: the identity $\operatorname{Var}f-\operatorname{Var}(f\mid X_0,X_H)=\operatorname{Cov}(\Theta f,f)$ of YM-R552r (1) to $1.9\times10^{-13}$ for both fluxes; the explained variance from the regression functional against the conditional variance, 72 comparisons to $3.5\times10^{-13}$; monotonicity of the reflected readings; gauge invariance; symmetry of the cross reading; every solve below $10^{-11}$. An extra check added by the subagent recomputes every probe covariance by a second route without the solves for the regression functionals and agrees to $9\times10^{-14}$ of the variance.

**Numerical limits, found by the subagent.** With the registered tolerance $10^{-11}$ all 58 solves converge. At $10^{-12}$ eight solves for the regression functional of the later word diverge, those with the smallest right-hand sides; the likely cause is a rounding component of that functional outside the range of $Q$, which was not measured. Between tolerances $10^{-10}$ and $10^{-11}$ the overlaps, the certified bounds and the numbers of copies are identical in all printed digits on all 72 lines, and the first-lag correlations and true ratios change by at most $2.3\times10^{-6}$ relative. Covariances that involve the later word and are below about $10^{-12}$ in absolute value have few reliable digits; they enter the filtered words at a level that does not affect any printed bound.

### E3. Results

Largest collar, $\varrho=2$. "Measured" uses the copies that fit ($n\le10,6,5$ for $t=4,8,10$); "idealized" sets later correlations to zero and lets $n$ grow.

| flux | $t$ | word | $c$ | $\rho_1$ | true ratio | $b^*$ measured ($n$) | $b^*$ idealized ($n$) |
|---|---|---|---|---|---|---|---|
| $\phi_E$ | 10 | $f_a$ | 0.8554 | $4.3\times10^{-4}$ | $3.1\times10^{-3}$ | 0.9159 (4) | 0.9159 (4) |
| $\phi_E$ | 10 | $f_a-f_b$ | 0.8563 | $4.3\times10^{-4}$ | $4.0\times10^{-4}$ | 0.9154 (4) | 0.9154 (4) |
| $\phi_E$ | 10 | $f_a^2$ | 0.7317 | $1.8\times10^{-7}$ | $9.6\times10^{-6}$ | 0.9595 (5) | 0.9582 (6) |
| $\phi_E$ | 10 | $f_a^2-f_b^2$ | 0.7317 | $1.8\times10^{-7}$ | $2.3\times10^{-6}$ | **0.9595 (5)** | 0.9582 (6) |
| $\phi_B$ | 10 | $f_a$ | 0.5729 | $2.7\times10^{-4}$ | $1.4\times10^{-4}$ | 0.9921 (5) | 0.9853 (11) |
| $\phi_B$ | 10 | $f_a^2-f_b^2$ | 0.3282 | $7.1\times10^{-8}$ | $2.1\times10^{-8}$ | none | 0.9985 (36) |
| $\phi_E$ | 8 | $f_a^2-f_b^2$ | 0.7317 | $1.8\times10^{-6}$ | $8.2\times10^{-6}$ | 0.9582 (6) | 0.9582 (6) |
| $\phi_E$ | 4 | $f_a^2-f_b^2$ | 0.7317 | $2.7\times10^{-4}$ | $3.4\times10^{-4}$ | 0.9582 (6) | 0.9582 (6) |
| $\phi_E$ | 4 | $f_a$ | 0.8554 | $1.7\times10^{-2}$ | $1.9\times10^{-2}$ | 0.9189 (4) | 0.9189 (4) |

Other readings of the full table (72 lines in the output):

- **The overlap is local.** For $\phi_E$: $c=0.635$, $0.836$, $0.855$ at $\varrho=0,1,2$; for $\phi_B$: $0.549$, $0.572$, $0.573$. A collar of radius one coarse cell already has almost all of it.
- **The overlap does not depend on $t$** for $f_a$, and the filtered words differ from the unfiltered ones in the third digit, because the later copy $f_b$ is almost invisible from the time-zero slices.
- **The copies are uncorrelated**: the largest first-lag correlation is $1.7\times10^{-2}$ at $t=4$ and $1.3\times10^{-3}$ at $t=8$; none is negative enough to matter. The finite spatial volume gives the free field an energy gap of order $2\pi/12$ in lattice units, so this is the regime of a gapped theory at a comparison time of several correlation lengths.
- **The certificate as a function of the overlap alone**, for uncorrelated copies: $b^*(c)=0.821$, $0.893$, $0.938$, $0.965$, $0.982$, $0.992$ for $c=1$, $0.9$, $0.8$, $0.7$, $0.6$, $0.5$. The entries of the table follow this function.

### E4. The verdict and what it means

Registered case: $O_2=f_a^2-f_b^2$ for the flux with the larger overlap ($\phi_E$), $t=10$, $\varrho=2$, measured copies: $b^*=0.9595$. Class: **room only near one** ($0.95<b^*<1$). The idealized value $0.9582$ is in the same class.

- The route certifies a contraction of at most $4\%$ per comparison time on its best trace-like word, where the true contraction is by a factor $10^5$ to $10^6$. In the language of YM-R552 it can pay the reached tail only for $q>0.96$.
- The limiting quantity is the overlap of a second-order word with a coarse time-zero record, which is the square of the first-order overlap. Even a perfect overlap gives $0.821$ with uncorrelated copies (YM-R552rr).
- The exact Gram does what YM-R552r said it would: it removes the allowance (13), which at these cube sizes left no room. It does not change the class.
- Two ways to more room are visible in the formulas and were not computed: a record finer than the coarse collar, which raises $c$ toward one and the bound toward $0.82$; and probes whose copies are negatively correlated, which lower $A_n$ below $n^{-1/2}$. The second needs correlations of order one between copies, and the copies here are uncorrelated to $10^{-3}$, so at these comparison times it is not available without changing the word.

### E5. Reproduction

From `Rust/exact-transfer`: `cargo run --release --offline --example ym_fffo_dense_check` and `cargo run --release --offline --example ym_fffo_probe_overlap`. Both were rerun by me with outputs identical to the stored ones apart from timing lines.

## Not done / not checked

- One spatial position, one starting time ($s_0=1$), two base fluxes; no sum over a stress-trace word, no other collars (for example a finer record on the slice), no nonzero mass.
- The second-order algebra has no second reader, and the probe program no second implementation; its checks are internal.
- The independent check covers $n'=2$ only.
- Nothing is computed for SU(2). The free field at this spatial size is a gapped model with uncorrelated copies; a theory near criticality on the scale of $t$ would have correlated copies and a larger $A_n$, which is worse for the test, not better.

## Questions for the PI

1. With this verdict, is the probe route kept as a line of work, or recorded as having room only for $q>0.96$ and set aside in favor of the first route of YM-R552r (paying the far-slice loss)?
2. If it is kept: the next computable step is a finer record (the fine slice restricted to a box), to see how fast $c$ approaches one.

## Resume here

Done: independent check at $n'=2$; the registered probe computation and its verdict. Next concrete step, queued by the PI: the proof of the averaged form for the two-dimensional control with its product constraint (YM-AX1, E3).
