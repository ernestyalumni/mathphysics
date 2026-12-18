# YM-M2S. Validation design for the constrained SU(2) Wilson sampler

Registered December 18, 2026, by Claude Sonnet 5.5 (`claude-sonnet55-m2s`), before any check was run. The sampler is `Rust/lattice-gauge/examples/ym_m2s_sampler.rs`; at the time of this registration it is not yet written, so every number below comes from the theory and from the existing code of the crate, not from the sampler. It serves the design [design-M2.md](../YM-HEX7b/design-M2.md). **Nothing here measures the registered observable of M2.** Every check below has an exact answer or a statistical comparison with a stated tolerance. The only M2 geometry run is the zero-coupling null test (check A4), whose answer is exact.

## Conventions and the decision rule

- SU(2), weight $\prod_p\exp(\beta a_0(U_p))$ with $a_0=\tfrac12\operatorname{tr}$, which is the action $\beta\sum_p(1-\tfrac12\operatorname{tr}U_p)$ of M2. $D$ is the dimension, $N$ the fine side, $L=N/2$ the coarse side.
- Rooted chart: the forest parent of a site removes the lowest set parity bit, the forest links are the identity, the second half of each straight coarse product is the prescribed coarse link $W$ (R511, R550r). Free links of a chart conditioning are the non-forest links, minus the second halves of the coarse links held fixed, minus any extra links held fixed.
- Statistical comparison of an estimate $x$ with a reference $r$: standard error $s$ by $B=40$ contiguous batch means over sweeps, or by the spread across independent outer configurations when samples are independent configurations. **Pass** when $|x-r|\le z_{\lim}\,s$. Two-sample comparisons use $s=\sqrt{s_1^2+s_2^2}$. $z_{\lim}=4.0$ for a family of at most 12 comparisons and $4.5$ for a larger family, so that a correct implementation fails a family with probability below $1\%$.
- **Negative controls** (a deliberately wrong sampler) must **fail**: a control passes (the test has power) when at least one comparison has $|z|\ge10$.
- A check that fails is reported as failed. Any change to this registration after the first run is an amendment with its reason, listed at the end of the output file and in the note; the original verdict stays.
- Commands are `ym_m2s_sampler validate <name> [options]`; defaults below are the registered parameters. One core, `nice -n 19`.

## G. Geometry (exact)

**G1. Counts.** Free, forest and prescribed link counts of the chart, from the program, against the formulas: forest $N^D-L^D$, prescribed $DL^D$, free $DN^D-(N^D-L^D)-DL^D$. Expected values:

| $D$ | $N$ | forest | prescribed | free |
|---|---|---|---|---|
| 4 | 4 | 240 | 64 | 720 |
| 4 | 8 | 3840 | 1024 | 11520 |
| 4 | 12 | 19440 | 5184 | 58320 |
| 2 | 4 | 12 | 8 | 12 |
| 2 | 6 | 27 | 18 | 27 |

(The $4^4$ row is the R511 count.) Also: every fine link lies on at most one straight coarse path; the first half of each path is a forest link and the second half is a prescribed link; each non-root site has its parent in the same $2^D$ cell.

**G2. Cube classes.** For $n'=2$ on $N=8$ and $n'=4$ on $N=12$ and the representative $x'=(1,\dots,1,0,\dots,0)$ with $k$ odd coordinates, the program must reproduce the table of design-M2 (`|T|`, `|R|` and the numbers of coarse plaquettes of $R$ with $u=0,1,2,3$ untouched fine plaquettes in the tiling), for all ten rows. The three registered secondary plaquettes must have $u=2,0,3$ (class 0 at base $(-2,0,0,0)$ and $(0,0,0,0)$, class 4 at base $(2,2,2,2)$, planes $(0,1)$). Also $|V'|=4n'^4$ links.

**G3. Chart identities.** For 30 Haar configurations at each of $(D,N)=(4,4),(4,8),(2,6)$: the chart has exactly the identity on forest links (bitwise); each prescribed link agrees with the direct straight product of the original links to $10^{-12}$; every fine plaquette trace and every coarse plaquette trace of the chart agrees with that of the original configuration to $10^{-12}$; all links have norm $1\pm10^{-12}$. Expected maximum deviations: below $10^{-12}$.

## A. Zero coupling (exact)

At $\beta=0$ the weight is Haar. With the coarse links fixed (rooted chart), every free link is an independent Haar element, independent of the fixed ones.

**A1. Plaquettes with a free link** (`validate a-plaquettes`; $D=4$, $N=4$, chart with all coarse links fixed, 4000 independent Haar outer configurations, one heat-bath sweep of the free links from the chart configuration). For every plaquette with at least one free link: $\mathbb E\,a_0=0$ and $\mathbb E\,a_0^2=\tfrac14$ (the R550 fixture). Pass: all $|z|\le4.5$ over the two statistics of every such plaquette. Also report the number of plaquettes without a free link (expected: those whose four links are all forest or prescribed; the program's count is compared with an independent count in the same check), whose value must equal the start value bitwise after the sweep.

**A2. Single-link marks** (`validate a-links`; same setting; two independent inner copies from the same chart configuration). For every free link $e$ with mark $\tau(U_e)=a_0(U_e)$: $\mathbb E[\tau(U^{(1)}_e)\tau(U^{(2)}_e)]=0$ and $\mathbb E\,\tau(U^{(1)}_e)^2=\tfrac14$ (R550r). Pass: all $|z|\le4.5$. **Negative control:** the same run with one free link wrongly held fixed at its start value (the mutation R550r found invisible to plaquette marks) must give $\mathbb E[\tau^{(1)}\tau^{(2)}]=\tfrac14$ on that link, $|z|\ge10$.

**A3. Coarse links built from free fine links** (`validate a-coarse`; $D=4$, $N=8$, $n'=2$, class $k=2$ ($x'=(1,1,0,0)$), 1500 configurations, one sweep). For each of the three conditionings of M2 (fine exterior of $V'$ held fixed; coarse links outside $T$ held fixed in the chart; the two path links of every coarse link outside $T$ frozen) and every coarse link in $T$: $\mathbb E\,a_0(W)=0$, $\mathbb E\,a_0(W)^2=\tfrac14$ ($W$ Haar because at least one path link is free). Pass: all $|z|\le4.5$. Coarse links outside $T$ must be bit-unchanged (their product in the chart; the frozen path links).

**A4. Pipeline null test** (`validate a-null`, which calls the same code as `run`; $D=4$, $N=8$, $n'=2$, all five classes, $\beta=0$, 600 outer configurations, 2 inner copies per conditioning, checkpoints $s=1,2$). With independent copies, the quick-look estimator $\widehat V=\tfrac12\overline{(g_P-g_P')^2}$ equals $\tfrac14$ for every $P\in R$ in each of the three conditionings, at both checkpoints, so every ratio $1-V_{\mathcal F}/V_{\mathcal G}$ is $0$. Pass: for each class and checkpoint, the pooled $\widehat V$ of each conditioning is within $z_{\lim}=4.5$ standard errors of $\tfrac14$ (standard error across configurations of the per-configuration mean over $P$ and over the three pairs), and the paired difference $\widehat V_{\mathcal F}-\widehat V_{\mathcal G}$ is within $4.5$ standard errors of $0$. Also the mean of $g_P$ over copies is $0$ within $4.5$ standard errors. This is the null test of design-M2 as a fixture of the pipeline, not a measurement.

## B. Constraint integrity (exact, bitwise)

`validate b-integrity`. Constraints: chart with all coarse links fixed ($D=4$, $N=4$, $\beta\in\{0,2.4\}$); chart with coarse links outside $T$ fixed, fine exterior of $V'$ fixed, and path links outside $T$ frozen ($D=4$, $N=8$, $n'=2$, $k=2$, $\beta=2.4$). Five outer configurations each; one composite update is one heat-bath sweep followed by two over-relaxation sweeps, three composites. After **every sweep**: (i) every non-free link is bit-identical to its start value; (ii) in the chart, forest links are bitwise the identity, prescribed links bitwise unchanged, and each coarse product recomputed from its two path links equals the start value ($f64$ equality); (iii) all norms $1\pm10^{-12}$. After the **first heat-bath sweep**: the set of links whose bits changed equals the free set exactly. Expected number of violations: 0.

## C. Stationarity and exact conditional laws

**C1. Exact two-dimensional torus** (`validate c-exact2d`; $D=2$, $N=4$ so $V=16$ plaquettes; $\beta\in\{0.5,1.5,3\}$). Exact moments with $b_n=2I_n(\beta)/\beta$, $Z=\sum_{n\ge1}b_n^V$ and $b'_n=b_nr_n$, $r_n=I_{n+1}/I_n+(n-1)/\beta$, $b''_n=b_n(r_n^2+r_n')$, $r_n'=1-\rho_n^2-\frac{2n+1}\beta\rho_n-\frac{n-1}{\beta^2}$, $\rho_n=I_{n+1}/I_n$:
$$\langle a_0\rangle=\frac{\sum b_n^{V-1}b_n'}Z,\quad\langle a_0(P)a_0(P')\rangle=\frac{\sum b_n^{V-2}b_n'^2}Z\ (P\ne P'),\quad\langle a_0^2\rangle=\frac{\sum b_n^{V-1}b_n''}Z.$$
(The first agrees with `character::torus_plaquette_2d`; the program checks $b'',r'$ against central finite differences to $10^{-6}$ relative before use.) Observables per sweep: $S_1=\overline{a_0}$ (over plaquettes), $\overline{a_0^2}$, and $S_1^2$, with $\langle S_1^2\rangle=\frac1V\langle a_0^2\rangle+\frac{V-1}V\langle a_0a_0'\rangle$. Samplers: (i) the existing `Lattice::update` (heat bath plus one over-relaxation); (ii) the constrained sampler with nothing fixed, original gauge; (iii) the constrained sampler in the chart with no coarse link fixed (only the forest gauge fixed). Each: 2000 burn-in and 200000 measured composites (heat bath plus one over-relaxation). Pass: three statistics, three samplers, three couplings, all $|z|\le4.5$ against the exact values. **Negative control:** sampler (ii) with the Kennedy–Pendleton accept step removed (`su2::heat_bath_broken`) at $\beta=1.5$.

**C2. Four-dimensional tiny tori** (`validate c-tiny4d`; $D=4$; $N=2$ and $N=4$; $\beta\in\{1.0,2.4\}$). The same three samplers, 40000 measured composites at $N=4$ and 200000 at $N=2$, 2000 burn-in. Quantities: $\langle\overline{a_0}\rangle$, $\langle\overline{a_0^2}\rangle$ and the variance of $\overline{a_0}$. Pass: for samplers (ii) and (iii) against (i), two-sample $|z|\le4.5$ for all quantities.

**C3. Exact conditional law of the chart at $\beta>0$** (`validate c-conditional2d`). In $D=2$ a cell of $2\times2$ fine plaquettes has, in the chart with its coarse boundary links $W$ fixed, three free links, and the conditional weights of different cells factorize. With $V$ the holonomy of the boundary of a block of $A$ plaquettes ($A=4$ for one cell, $A=8$ for two adjacent cells when the coarse link between them is free) and $\chi_n(V)=\sin(n\theta)/\sin\theta$, $\cos\theta=a_0(V)$:
$$Z(V)=\sum_{n\ge1}n\,b_n^{A}\chi_n(V),\quad\mathbb E[a_0(P)\mid W]=\frac{\sum n\,b_n^{A-1}b_n'\chi_n}{Z},\quad\mathbb E[a_0(P)a_0(P')\mid W]=\frac{\sum n\,b_n^{A-2}b_n'^2\chi_n}{Z},\quad\mathbb E[a_0(P)^2\mid W]=\frac{\sum n\,b_n^{A-1}b_n''\chi_n}{Z}$$
for plaquettes $P\ne P'$ of the block. (Derivation: gluing of plaquettes along links by $\int\chi_n(AU)\chi_m(U^{-1}B)\,dU=\delta_{nm}\chi_n(AB)/n$; the plaquette expectation is the derivative of $\ln Z$ with respect to that plaquette's own coupling.) Cases, all with cold starts, 500 burn-in and 400000 measured composites (heat bath plus one over-relaxation), the $W$ drawn Haar from a fixed seed:
- Case 1: $N=4$, $\beta=1$ and $\beta=3$, all coarse links fixed (four cells).
- Case 2: $N=6$, $\beta=2$, all coarse links fixed except one (a strip of two cells with $A=8$, and seven cells with $A=4$).
Statistics: for every fine plaquette the mean of $a_0$ and of $a_0^2$, and for every pair within a block the mean of the product. Pass: all $|z|\le4.5$. **Negative control:** case 1 at $\beta=3$ with one free link wrongly held fixed at the identity.

**C4. Power of the stationarity checks** is shown by the controls of C1 and C3; no other control is claimed.

## D. Small coupling

`validate d-strong`. (1) The series $I_2(\beta)/I_1(\beta)=\beta/4-\beta^3/96+\beta^5/1536+O(\beta^7)$ (the coefficients derived by hand from the power series of the Bessel functions, $I_1=\frac\beta2(1+\frac{\beta^2}8+\frac{\beta^4}{192}+\dots)$, $I_2=\frac{\beta^2}8(1+\frac{\beta^2}{12}+\frac{\beta^4}{384}+\dots)$) is compared with `character::bessel_i` at $\beta=0.05$ and $0.1$: expected agreement $|\,I_2/I_1-(\beta/4-\beta^3/96+\beta^5/1536)\,|\le10^{-10}$. (2) For the four-dimensional torus $N=4$ the plaquette average is $\langle a_0\rangle=I_2/I_1+O(\beta^5)$: a single plaquette gives $\beta\langle a_0^2\rangle_0=\beta/4$ at first order, there is no second-order term (it would need a closed surface of three plaquettes) and the first closed surfaces are cubes of six plaquettes, so the correction is of order $\beta^5$ and below $10^{-9}$ at $\beta=0.05$. (3) The Monte Carlo averages at $\beta=0.05$ of the existing sampler (i) and of the chart sampler (iii) with no coarse link fixed, 300000 measured composites each, 2000 burn-in, must agree with $\beta/4-\beta^3/96=0.01249870$ within $|z|\le4.0$. The MC cannot separate $\beta/4$ from the $\beta^3$ term (relative size $10^{-4}$ against a relative error of about $3\times10^{-3}$); (1) is what verifies the coefficient. Also the conditional version: from outer configurations at $\beta=0.05$, the chart sampler with all coarse links fixed, started from the outer chart configuration, after 3 composites, gives the same average within $|z|\le4.0$ (tower property).

## E. Reproducibility and output format

`validate e-repro` and the shell: `run` with the same options and seed twice gives byte-identical text output and byte-identical binary output (SHA-256 compared); a different seed gives different output; decoding the binary file gives numerically the same records as the text file (maximum difference $0$; the text format prints the shortest round-trip decimal of each $f64$).

## F. Equivalence of the two coarse conditionings and ordering

`validate f-equivalence`. $D=4$, $N=4$, $n'=2$, classes $k=0$ and $k=2$, $\beta\in\{1.0,2.4\}$, 600 outer configurations, 2 copies, checkpoints $s=30,60$. By gauge invariance (gauge transformation at the midpoints of the paths) the conditional law of gauge-invariant functions given the coarse links outside $T$ is the same whether the chart holds the products fixed or the path links are frozen. Pass: the paired difference of the pooled $\widehat V_{\mathcal G}$ (chart minus frozen paths) is within $4.5$ standard errors of $0$, per class, coupling and checkpoint; and $s=30$ and $s=60$ agree within $4.5$ standard errors. Ordering ($\sigma$-algebra of coarse links outside $T$ is contained in that of the fine exterior of $V'$): $\widehat V_{\mathcal F}\le\widehat V_{\mathcal G}+4.5$ standard errors, per class and coupling. These two statements are theorems, so a failure is a defect of the sampler or of the quick-look estimator.

## Timing for the cost estimate

`bench`: wall time per composite update for the free sets of $N=8$, $n'=2$ and $N=12$, $n'=4$ (conditionings F, G in the chart, G with frozen paths, and the full outer sweep), one core, `nice -n 19`, three composites each after one warm-up. No observable is recorded. These timings, not any statistic, enter the cost estimate of the note.

## Not covered

- Mixing times of the inner chains at the registered $\beta$ (the choice of $s$ is the registered one of design-M2).
- A second implementation of the sampler (a reader of another family is needed before the program relies on any of its output).
- The registered reduction of M2 (the program has only a quick-look `summary`, used by checks A4 and F; the registered reducer is to be written by another model family).
- GPU code.
