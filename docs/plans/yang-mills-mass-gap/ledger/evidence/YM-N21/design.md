# YM-N21 | Preregistered joint swap replication

## Target and predictions

Use a periodic isotropic $SU(2)$ Wilson lattice of time extent $n=6$ and spatial side $2n=12$. The bare coupling $\beta=2.3898$ multiplies the fundamental half-trace of each plaquette. The target is the full transfer purity $e^{-\kappa}=Z_{12}/Z_6^2$ on the fixed spatial torus. The joint reciprocal swap instrument of N20 supplies an upper bound on this purity. The single primary threshold is $\kappa\le 1/45$. The same interval gives a descriptive comparison with $1/80$. Only new observations enter the replication. No N20 chain contributes a measurement, pilot time series or control.

N20 was inconclusive at the precision gate. Its 16 independent pair means gave a joint interval half-width of about 0.01349. With 128 independent pair means of at least the same length, inverse-square-root scaling forecasts a half-width near 0.00477. We predict that the fresh Haar and product nulls and the hot/cold checks pass, that the primary half-width is at most 0.006, and that the upper endpoint for $\mathbb E W$ falls below $\exp(-1/45)$. The precision forecast depends on future variance. We leave open whether the neutral component improves the weight on held-out data. No signal can certify a continuum statement in this experiment.

## Frozen measurement and score

Use the existing sampler in `Rust/lattice-gauge/examples/joint_boundary_swap.rs`, SHA-256 `3ca659459a002f67d87a592a80504eaa26112863946eb669a65765466b5a9edf`, and the `N20v1` layout in `../YM-N20/format.md`, SHA-256 `264608bf76e16392dfa32e19f64ec7611f19e0d84dcd91cee307991e55a02843`. One interacting unit is one heat bath and one overrelaxation sweep. Haar uses one independent heat-bath sweep. Reunitarize every 256 units. Record the two opposite spatial boundaries at times 0 and 3. In each boundary the vector $v$ contains $6^3$ side-two blocked plaquette averages after one spatial APE step, and $s_j$ are the three spatial sums of winding half-traces after 18 spatial steps, all at APE parameter 1/2. Promote the binary32 blocks to binary64 for all estimates. Retain the three N20 diagnostics in binary64.

The previously trained N20 parameters below are frozen. Use the printed binary64 decimals exactly. There is no fitting, centering, median selection or threshold adjustment on N21 observations.

| Coupling flag $c$ | $\beta$ | $m$ | $u$ | $v_s$ |
|---|---:|---:|---:|---:|
| 0 | 0 | 5.29357776289425930e-1 | -3.60954057097145056e-6 | 9.24938255707963819e0 |
| 1 | 2.3898 | 8.95884617689902130e-1 | -6.61476627962111564e-6 | 1.88246527048978614e1 |

For each boundary define $z_j=\operatorname{clip}(s_j/v_s,-2,2)/2$. For a boundary pair, $H(x,y)=1$ when $\sum_i(v_i(x)-m)(v_i(y)-m)/216>u$, and zero otherwise. The joint score is
$$
F(x,y)=\frac{3/2}{3}\sum_{j=1}^3 z_j(x)z_j(y)+\frac18H(x,y).
$$
The winding-only comparator omits the $H$ term. For aligned draws of two independent chains with boundaries $(x_1,y_1),(x_2,y_2)$ use $D=(F_{11}+F_{22}-F_{12}-F_{21})/2$, $W=\exp(-D)$ and $S=\sinh D$ separately for both scores. Use the paired difference $W_{\rm joint}-W_{\rm winding}$ for the descriptive gain. The swap of the two $y$ boundaries inverts $W$. The arithmetic-geometric mean inequality applied to the original and swapped pair laws gives $e^{-\kappa}\le\mathbb E W$ as in YM-N19. An upper endpoint below the line excludes the seed under the statistical model. A large upper bound gives no converse.

## Acquisition and pilot gate

Commit this design before sampling. Freeze the producer reducer and rerun the sampler's flat, gauge, three center, slice locality and nonconstant swap controls, together with the reducer fixtures, before the first stochastic draw. Use a fresh 64-bit seed
$$
7\,214\,000\,000 + 100\,000c + 1\,000s + j
$$
at stage $s$ and zero-based chain $j$, replica zero. Each chain starts independently. In adjacent chain pairs $(0,1),(2,3),\ldots$, even-indexed pairs start hot on both chains, odd-indexed pairs cold on both. Stream names are `sS-n6-cC-jJJ.zst`, with the chain index padded to at least two digits. Use three distinct stages.

| Stage $s$ | $c$ | Chains | Warm-up units | Draws per chain | Stride |
|---|---:|---:|---:|---:|---:|
| 3, native pilot | 1 | 8 | 4096 | 1024 | 8 |
| 4, fresh Haar null | 0 | 16 | 2 | 256 | 1 |
| 5, primary replication | 1 | 256 | $\max(4096,32B)$ | $\max(1024,16B)$ | 8 |

Apply the N20 paired-lag estimator to the pilot. Estimate $\tau=1/2+\sum\rho_k$ with $\rho_k=\sum_{i=0}^{M-1-k}(X_i-\bar X)(X_{i+k}-\bar X)/\sum_{i=0}^{M-1}(X_i-\bar X)^2$. Add positive sums of successive pairs $(1,2),(3,4),\ldots$ stopping before the first nonpositive pair. Any nonconstant series reaching lag 128 is censored, including first termination at 128. Flag exact constants with $\tau=1/2$. The 32 series are the two weights per pilot pair and three diagnostics of each individual chain. Hold if all joint-weight series are constant, any nonconstant series is censored or the least power of two $B\ge\max(4,8\max\tau)$ exceeds 128. Freeze the controls, pilot decision, $B$ and production counts in a commit before production. A failed Haar gate stops the experiment. Neither pilot nor Haar observations enter the held-out estimate.

## Uncertainty, nulls and decision

Use the arithmetic mean of equal-length independent pair means. The uncertainty of each reported statistic is the maximum of three standard errors. The first uses the independent pair means. The others use pooled contiguous, nonoverlapping batch means at $B$ and $2B$ within each pair, with $B=8$ for Haar. In each case the standard error is the ordinary sample standard deviation divided by the square root of the number of means. Apply the same construction to the descriptive comparator and the paired difference. Estimate the product null using disjoint successive quadruples $(A,B,C,D)$, pairing $(X_A,Y_B)$ with $(X_C,Y_D)$, one time series per quadruple. In the Haar null use ordinary paired draws. For each null and each score require $|\bar S|\le\max(0.008,3.8\operatorname{SE}(S))$ and $\bar W+3.8\operatorname{SE}(W)\ge1$. Require the average of $(H_{12}+H_{21})/2$ to be within $[0.30,0.70]$ for each null.

For hot versus cold production use **only the independent pair means within each start group** to estimate $\operatorname{SE}_{\rm hot},\operatorname{SE}_{\rm cold}$. Each paired diagnostic is the arithmetic average of its two chain values, with the mean absolute spatial winding divided by native $v_s$. Require the absolute group difference to be at most $\max(f,3.8\sqrt{\operatorname{SE}_{\rm hot}^2+\operatorname{SE}_{\rm cold}^2})$. The floors $f$ are 0.008 for each weight, 0.002 for mean block, 0.015 for absolute temporal line and 0.05 for normalized mean absolute spatial winding.

Require every header, seed, update counter, stream hash, record count and finite field to validate. Production is eligible only when all gates pass and $0<3.8\operatorname{SE}(W_{\rm joint})\le0.006$. Use the interval $[L,U]=\bar W_{\rm joint}\pm3.8\operatorname{SE}(W_{\rm joint})$. At $d=1/45$ classify EXCLUDES if $U<e^{-d}$, WITNESS_ABOVE if $L>e^{-d}$, INCONCLUSIVE_INTERVAL otherwise. A failed gate means INCONCLUSIVE_GATES regardless of the center. Repeat at $d=1/80$ descriptively. Report $\max(0,-\log U)$ as the lower estimate for $\kappa$ when eligible. These approximate statistical comparisons depend on equilibrium and the chain error model.

## Completion and independent review

Acquire each chain once on one non-display GPU. Preserve any partial stream separately. A technical interruption allows a restart with the original seed and starting condition, retaining only one complete stream. Allow 3 GiB for compressed streams. Acquisition stops by December 12, 2026 at 08:10 UTC. Report an incomplete run without a decision if a gate fails before production or if insufficient time, space or complete valid inputs remain. No optional extension, early decision, reweighting or pooling with N20. Seal and commit a verdict-free manifest of every compressed stream before reading the held-out result. Ask an independent model family to implement the reduction from this design and frozen record format, with its classification fixed before outcome comparison. Preserve the full checks and the arithmetic of all decisions.
