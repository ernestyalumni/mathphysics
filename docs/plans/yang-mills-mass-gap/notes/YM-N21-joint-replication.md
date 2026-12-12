# YM-N21 | Joint swap replication on the six-slice Wilson torus

**The registered primary test excludes $\kappa\le1/45$ on this finite regulator under the equilibrium and error assumptions.** On the periodic $6\times12^3$ pure $SU(2)$ Wilson box at $\beta=2.3898$, the joint upper endpoint was $0.958695643267$. It lay $0.019327229217$ below the required line $e^{-1/45}=0.978022872485$. The statistical lower estimate for $\kappa$ was $0.042181623327$.

## What the test measures

At this fixed spatial volume the full transfer purity is $e^{-\kappa}=Z_{12}/Z_6^2$. The two-replica swap argument in `YM-N19-neutral-swap.md` bounds it from above by $\mathbb E W$. The swap reverses the sign of the contrast in `ledger/evidence/YM-N21/design.md`, so the positive weight $W$ becomes its reciprocal. The bound uses the full transfer trace even when some features are center neutral.

A proposed $\kappa\le d$ would require $\mathbb E W\ge e^{-d}$. After all gates pass, an upper interval endpoint $U<e^{-d}$ gives the registered `EXCLUDES` classification. At $d=1/80$ the same interval also falls below $0.987577800494$. This second comparison is descriptive and nested. It supplies no independent discovery. A large upper bound would give no converse.

## Fresh replication

The preceding N20 experiment stopped at its precision gate. The new design reused its frozen marginal constants and scores, with $a=1.5$ for both and $b=0.125$ for the joint score or $b=0$ for winding alone. Every pilot, Haar and production observation was new. No N20 draw entered a mean or uncertainty estimate. The new registration specifies independent pair errors within each start group and caps the pilot block at 128.

The eight native pilot chains gave maximum estimated integrated autocorrelation time $2.8507438624$ in retained draws, setting $B=32$. The 16 fresh Haar streams passed their null gates. In production, 256 chains formed 128 disjoint pairs, 64 per start group. Each chain had 4,096 warm-up units, then 1,024 retained draws at stride eight. The 131,072 aligned paired observations stayed grouped by pair for the independent-unit error. The two pooled estimates used batches of 32 and 64 within each pair.

| Held-out statistic | Mean | Mean ± 3.8 times the largest standard error |
|---|---:|---:|
| Joint winding and neutral weight | 0.955042598911 | [0.951389554555, 0.958695643267] |
| Winding alone | 0.956899111935 | [0.953272377551, 0.960525846318] |
| Paired joint minus winding | −0.001856513023 | [−0.002522281173, −0.001190744873] |

The joint standard errors from pair means and the two batch sizes were $0.000927966610$, $0.000961212907$ and $0.000961327462$. The last was largest. Its interval half-width of $0.003653044356$ passed the preregistered limit of $0.006$ and was smaller than the forecast of about $0.00477$. The product null on 64 disjoint quadruples and all five hot/cold comparisons passed. These outcomes agree with the registered predictions. The descriptive paired interval suggests that the neutral feature tightens the bound for this score. It does not isolate a flux sector.

## Verification and scope

The producer sealed the compressed observations at `639f8780` and froze the estimate and classification at `8dee0fe2` before reading the independent output. An independent Opus implementation frozen at `c349b443` recorded the same primary mean, endpoints and both classifications at `e3257109`. It reduced the same sealed data from the registered specification and format. This checks the reduction while sharing the original sampler and its assumptions.

For the registration, clocks, command templates and checksums see `ledger/evidence/YM-N21/design.md`, `freeze-n6.md`, `acquisition.md` and `raw-n6.sha256` in the same evidence directory. The controls are in `pilot-n6.txt` and `haar-n6.txt`. The primary output is `held-n6.txt`. The file `starts-n6.txt` adds the independent group errors and full-precision primary entries by the print-only patch. All other output lines matched byte for byte. The file `arithmetic-n6.txt` recomputes each decision margin using the displayed numbers, with the full-precision primary entries for the endpoints. Small final-digit differences reflect rounding.

The interval uses a registered statistical error model. These controls do not establish equilibrium, exact coverage or an exact finite-volume inequality for the estimated mean. This result addresses one lattice spacing and one bare coupling. It leaves the seed on sufficiently fine regulators, the physical scale, the continuum theory and its mass gap open.
