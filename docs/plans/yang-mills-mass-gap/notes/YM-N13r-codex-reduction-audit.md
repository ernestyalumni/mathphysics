# YM-N13r — Independent audit of the one-plane reduction at H6

**Verdict — reproduced.** On the $12^3\times6$ lattice at $\beta=2.2841$, the independent link-integrated estimate is $\log r_1=+0.00305340\pm0.00358008$. The registered interval for $1-r_1$ is $[-0.01009648,+0.00398036]$. Its upper endpoint clears 0.02222 by 0.01824. **H6-a0 satisfies the one-ratio condition.** All 96 runs match their jobs. Every reported numerical column agrees at its printed precision. The stage-2 program can issue a decision on invalid inputs, so the independent file-validation step matters when the three labels are combined.

## Labels

- **Reproduced.** The stage-1 file digest, reduction, interval, predictions 1 and 3–4 as applicable to this label, and split diagnostics. The registered production code also reproduced the input-acceptance defect on synthetic series. The scope of the physical reading is one necessary flux condition at one lattice spacing.
- **Inconclusive.** The data leave the quadrature bias of an unresolved central feature undetermined. The ancillary parity, replica and time-series tests below quantify the sensitivity of the H6 estimate. Their probabilities are conditional on their stated statistical models.
- **Source-claims.** The scale assignment $x=2.30$, simulation history and production executable provenance come from YM-N13. Stage 2 supplies the decisive measurement of the combined flux condition.

## Evidence and comparison

The pre-data specification is at `acf3fd2`. The standalone Rust reduction at `d898c84` reproduced the headline before either production reduction file was opened. It finds the three positive roots of the explicit sixth Legendre polynomial by bisection, reflects them, and maps the rule to the prescribed panels. The inputs, design and report are those at `fee722d` and `6946245`. Exact commands and the full numerical receipts accompany the audit. [Evidence and replay](../ledger/evidence/YM-N13r/README.md) · [Registration](../ledger/evidence/YM-N13/design.md) · [Stage-1 report](../ledger/evidence/YM-N13/report-stage1.txt)

| Estimator | Archived $\log r_1$ | Independent $\log r_1$ | Independent $r_1$ | Independent $1-r_1$ |
|---|---:|---:|---:|---:|
| Plain | $+0.00596\pm0.00413$ | $+0.00596134\pm0.00413181$ | $1.00597915\pm0.00415652$ | $-0.00597915\pm0.00415652$ |
| Link-integrated | $+0.00305\pm0.00358$ | $+0.00305340\pm0.00358008$ | $1.00305806\pm0.00359103$ | $-0.00305806\pm0.00359103$ |

The following maxima are fractions $|a-b|/|b|$ for the independent decimal $a$ and the printed reference $b$. Each entry corresponds in order to a named column. The largest fraction, 0.02365, comes from the hot-start log ratio $+0.0002149662$ printed as $+0.00021$, an absolute difference of $4.97\times10^{-6}$. Each difference is at most half a unit in the last printed place. A separate build of the production reducer reproduced the entire archived report body byte for byte. [Column-by-column comparison](../ledger/evidence/YM-N13r/comparison.txt)

| Rows | Columns in order | Largest relative differences |
|---|---|---|
| 24 nodes | index, $z$, weight, runs, blocks | 0, 0.0001553, 0.0002072, 0, 0 |
| 24 nodes, plain | mean, SE, $\tau$ | $2.978\times10^{-7}$, 0.0001888, 0.009510 |
| 24 nodes, integrated | mean, SE, $\tau$ | $2.986\times10^{-7}$, 0.0002211, 0.008574 |
| 12 mirrored pairs | $z$, sum, SE | 0.0001553, 0.0007575, 0.0001037 |
| Two estimator summaries | $\log r$, $s$, $r$, $1-r$, $rs$ | 0.001114, 0.0004388, $1.931\times10^{-6}$, 0.0006330, 0.0008373 |
| Three splits | first $\log r$, SE, second $\log r$, SE, standardized difference | 0.02365, 0.0007481, 0.0009620, 0.0006801, 0.01265 |
| Primary decision | $1-r$, SE, lower, upper | 0.0006330, 0.0002872, 0.0003482, 0.00008985 |
| Limits printed in report | algebraic one-ratio limit, $e^{-1/45}$ | 0.0001837, $2.937\times10^{-6}$ |
| Scalar model at $x=2.30$ | three deficits in plane order, $U$ | 0.0007808, 0.002941, 0.001485, $1.685\times10^{-6}$ |

**File integrity.** The two 48-job prefixes exhaust the permitted folder. Every header gives sides $[12,12,12,6]$, $\beta=2.2841$, axes 0, its job's $z$, seed and replica, burn-in 3,000, 875,000 measured updates, one over-relaxation sweep, block length 100 and stack size 144. The maximum distance between job $z$ and the independent abscissa is $4.00\times10^{-13}$. All 96 slots and seeds are distinct. Each seed equals $150010000+100j+r$. The 840,000 rows have the registered column header, consecutive indices 0–8749 within each run, three fields with finite values, and a terminal completion marker per run. The parity initialization in `Rust/lattice-gauge/examples/twist_node.rs:124` assigns even replicas to hot starts. The published checksum reproduces with the manifest collation documented in the evidence.

## Quadrature and parity

Write $g(z)=\langle X\rangle_z+\langle X\rangle_{-z}$, so $L=\log r_1=-\beta\int_0^1g(z)\,dz$. The registration states that the symmetric weights cancel the odd component exactly. A separate test of $g=0$ at the twelve positive nodes gives $\chi^2=13.89$ on 12 degrees of freedom ($p=0.308$) for the integrated estimator and 14.89 ($p=0.248$) for the plain one. The largest integrated residual is $-2.05$ standard errors at $z=0.15483$. Exact oddness would give $r_1=1$. These data are compatible with a small nonzero even component as well.

A trapezoid rule through the twelve values of $g$, continued at the nearest value from the first and last nodes to their endpoints, gives integrated $L=+0.00294883\pm0.00350953$. Its shift from the registered rule is $-0.00010457\pm0.00025543$. The uncertainty of the shift uses $\beta^2\sum_{j>0}(w^{\rm trap}_j-w_j)^2\operatorname{Var}(g_j)$ because both rules use the same observations. The plain shift is $-0.00023195\pm0.00028933$. The integrated central shift is 0.029 of the registered statistical error.

For a shape-dependent estimate, fit $g=C+A/[1+(z/h)^2]$ to the twelve integrated sums, with free $A,C$, fixed $h$ and inverse-variance weights. Integrating that fitted curve analytically gives $L_{\rm GL}-L_{\rm exact}$ of $(+4.25\pm12.28)\times10^{-6}$ at $h=0.020$ and $(-0.48\pm1.04)\times10^{-6}$ at $h=0.050$. At $h=0.002$ the same calculation gives $-0.00024\pm0.00064$. These are conditional estimates within the fitted family.

The nearest measurements lie at $z=\pm0.00844131$. The rule misses 93.0% of the area of the test function $g=\exp[-(z/0.004)^2]$ and 99.99998% at width 0.002. At width 0.002 a unit-height component would shift exact $L$ downward by 0.00405 relative to its quadrature estimate. This calculation measures the resolving power of the rule. The box data give no independent measurement of that amplitude or shape. A bound at sub-node scales would require physical control of the integrand or additional inner-node observations. [Shape and parity calculations](../ledger/evidence/YM-N13r/stage1.txt)

## Autocorrelation and uncertainty

Each estimator pools 35,000 block means per node with equal weight. For the registered error, the audit uses the sample variance over all blocks, the maximum of the four individual-chain integrated times, a floor of 0.5 blocks and the first lag $W\ge6\tau(W)$. Across nodes it uses $s^2=\beta^2\sum_j w_j^2 s_j^2$. The largest node time is 0.5564 blocks for plain and 0.5726 for integrated. At this exposure the following checks support the primary statistical error.

| Error estimate for $\log r_1$ | Plain | Link-integrated |
|---|---:|---:|
| Registered | 0.004132 | 0.003580 |
| Delete one of four replicas within each node | 0.003838 | 0.003598 |
| Delete one 100-update block within each run | 0.004033 | 0.003493 |
| Delete one batch of 50 blocks within each run | 0.004063 | 0.003523 |
| Delete one batch of 625 blocks within each run | 0.004037 | 0.003503 |
| Delete one half-run within each run | 0.004277 | 0.003548 |

For an equal-size group mean the delete-one jackknife variance is the sample variance of group means divided by the group count. We sum independent node contributions for replica deletion. For batch deletion we keep each run's node weight at $1/4$, sum its independent variance contribution and use batches dividing 8,750 exactly. The primary between-replica error is 0.49% above the registered value. The batch errors from 10 through 4,375 blocks span 0.003416–0.003548. Batch size changes the estimate less than the precision needed for this decision.

At each node we tested equality of the four replica means against their inverse-variance weighted common mean using the run-specific autocorrelation errors. The sum of the 24 approximate $\chi^2_3$ statistics is 70.71 on 72 degrees of freedom ($p=0.521$) for integrated and 63.76 ($p=0.745$) for plain. The smallest primary node $p$ is 0.0189 at node 4 ($\chi^2=9.97$). Node 8 gives 0.0489. Neither reaches $0.05/24$. The per-node statistics and both error columns are in the receipt. The split differences in combined errors are $-0.798$ for even minus odd, $-0.619$ for replicas 0–1 minus 2–3 and $-0.263$ for early minus late. Preserving the early/late pairing within chains gives $-0.001901\pm0.006780$, or $-0.280$ errors. Agreement across these scales supports blocks of 100 with the registered correction for H6-a0. Modes absent from the observed chains remain outside these checks.

## Decision and the physical boundary

The exact sector decomposition gives $0<r_1\le1$. The unconstrained log estimate lies 0.853 standard errors above zero. Maximizing the normal likelihood with $L\le0$ puts the constrained estimate at $L=0$, $r_1=1$, $1-r_1=0$. The registered interval uses the unconstrained estimate and the first-order error $r_1s_1$.

A probability for the true parameter given the estimate requires a parameter model. With Gaussian uncertainty in $L$, the measured $s_1$ treated as fixed and a flat prior in $L$, the probability of $1-r_1>0.02222$ is $\Phi[(\log(1-0.02222)-\hat L)/s_1]=5.04\times10^{-13}$ (7.129 errors). Restricting that prior to $L\le0$ gives $2.56\times10^{-12}$. The normal approximation on the linear deficit scale used for the registered interval gives $9.67\times10^{-13}$ (7.039 errors). All three tails are conditional on the statistical and quadrature model.

For prediction 3 the plain–integrated difference is $+0.002908$ against the registered allowance 0.012395. Its paired 625-block jackknife error is 0.001747, giving 1.66 paired errors. For prediction 4 the distance from the registered first-label log-cost target 0.00084 is 0.003893 against the allowance 0.009160. The first-label parts of both predictions hold.

## Findings and repairs

**Fatal.** None for this stage-1 reading.

**Substantive — enforcement of registered input validity.** The reader searches for a line beginning with `# done` anywhere, skips the header and block indices, and accepts data without checking row count, exact field count or finiteness. A short row can also terminate the report through unchecked indexing. The label check counts four readable files among replica indices 0–63. It does not establish membership in the set $\{0,1,2,3\}$. A synthetic three-label example with one replica missing correctly withheld $U$. Adding an unregistered replica 9 in the missing slot's node produced a numerical $U$ and a decision. Every synthetic file had only eight rows, repeated index zero, a premature marker and no run header. Stage 1 passed every omitted check independently. The report should require a validated manifest as input to the report, or validate the exact jobs, slots, header, rows and terminal markers inside it. Reject the entire affected label on a validation failure. Cite the accepted manifest with the stage-2 decision. See `Rust/lattice-gauge/src/twist.rs:64`, `Rust/lattice-gauge/examples/twist_three.rs:68`, and the synthetic receipt. [Probe result](../ledger/evidence/YM-N13r/probe.txt)

**Minor — one-ratio threshold precision.** The executable compares against $1-\sqrt{2e^{-1/45}-1}=0.0222240824$, while the registration specifies 0.02222. These limits can give different decisions within $4.08\times10^{-6}$ of the written cutoff. The H6-a0 interval clears both. Use the literal registered cutoff for this reading and show both decisions if a stage-2 endpoint falls between the two. See `twist_three.rs:174` and `design.md:37`.

**Minor — manifest collation.** The archived checksum description specifies filename order without specifying collation. The same 96 file hashes reproduce the published digest under `en_US.utf8` and give a different digest under `C`. Record the locale and serialization command alongside each digest. The evidence README gives both reproducible values.

**Stage-2 arithmetic.** The affine weights and reflection in `twist.rs:42`, pooling in `twist.rs:84`, integration in `twist_three.rs:58` and log-ratio derivatives in `twist_three.rs:199` implement the design for valid independent inputs. In particular $\partial U/\partial L_k=(6r_1^2,6r_2^2,2r_3^2)_k/8$. For the synthetic series the independent value $U=0.97326504$ and finite-difference error 0.00035247 reproduce the executable's interval and decision. The program withholds $U$ when a label is absent or flagged partial. It still issues individual verdicts for complete labels in a partial folder. On an early stop, mark the overall stage-2 reading partial and withhold a new decision as required by `design.md:42`.

**Checks at the decisive reading.** Verify the frozen one-plane digest, all 288 distinct registered jobs and seeds, exactly four prescribed replicas at each of the 72 label–node pairs, headers including the plane sets and $z$, 8,750 finite consecutive rows per run, final markers and any retry history. Independently reduce each complete label with the same mirrored weights, inspect its even sums, quadrature sensitivity, autocorrelation, between-replica and batch errors, and all three splits. Evaluate predictions 3 and 4 using the registered larger-error convention and the three registered **log-cost** targets (0.00084, 0.00163, 0.00237). The scalar-model row of the report prints **deficits**. Combine the three unconstrained primary ratios, confirm independent streams, recompute $U$, its first-order error and both unrounded endpoints, and compare them with $e^{-1/45}$ under the registered inequalities. A missing or invalid label precludes the three-ratio decision.

## Not done

The two other measurement labels stayed sealed. The synthetic test used generated series only. This audit did not rerun trajectories, inspect producer logs or establish the identity of the generating binaries, retry history or equilibration beyond the observed chains. The measurements give no determination of the zero-flux purity, continuum seed or mass gap.
