# YM-N20 preregistration

## Question and predictions

On isotropic pure SU(2) Wilson lattices with time extent \(n\) and spatial side \(2n\), take \((n,\beta)=(6,2.3898),(8,2.4734)\). These two native regulators have the same nominal short physical length \(n a\sqrt{\sigma}\simeq1.65\) under the historical N08 interpolation. N08's three smeared winding signs alone approached the \(1/45\) threshold there. N18's neutral observable motivates a joint score, and N19's mathematical swap bound permits it without a sector-independence assumption. No N19 held-out result was used in choosing N20. All analyzed random streams are new.

We predict that the fitted joint instrument will give a mean weight below one on both boxes and will do at least as well as the fitted winding-only instrument in the pooled training sample. The latter is an algorithmic inclusion control. The held-out gain and the side of the \(1/45\) line are open on both boxes. Infinite-volume or continuum interpretations require independent theory.

## Observations and reciprocal weights

Retain the two opposite time slices 0 and \(n/2\) in each configuration. No time-link observable enters a paired score. On each retained slice record the three sums \(s_j\) of fundamental half-traces of straight winding loops over all transverse base points, after \(n^2/2\) spatial APE steps at \(\alpha=1/2\), exactly as in N08. Separately retain the N18 plaquette block averages \(v\) after **one** spatial APE step, on its same aligned side-two partition. Record as diagnostics each chain's absolute spatially averaged temporal winding, plus both mean block and mean absolute spatial winding. Whole time-slice smearing and explicit slice-only smearing of the relevant pair must agree on deterministic fixtures to relative or absolute tolerance \(10^{-9}\) in binary64. Use finite binary32 for the block fields and binary64 for the line sums and diagnostics. The physical boundary objects are functions of spatial links of one slice.

For each coupling and size freeze the pooled mean block value \(m\) and positive median \(v_s\) of the absolute winding sums over stage 1 chains 0–3, both slices, all spatial axes. Compute \(u\) as the midpoint median of aligned block covariances with centering \(m\), between boundary 0 in one chain and boundary \(n/2\) in its partner at the same draw, **in both orders**, using pairs (4,5) and (6,7). Let \(H(x,y)\) indicate that the mean over blocks of \((v_i(x)-m)(v_i(y)-m)\) is strictly greater than \(u\). Define two possible three-component winding observables, \(z_j=\operatorname{sign}(s_j)\) (exact zero yields zero), or \(z_j=\operatorname{clip}(s_j/v_s,-2,2)/2\). For nonnegative coefficients define
\[
 F(x,y)=a\,\sum_{j=1}^3 z_j(x)z_j(y)/3+b\,H(x,y).
\]
For independent equilibrium pairs of boundaries \((x_1,y_1),(x_2,y_2)\), set
\[
 D=\tfrac12(F_{11}+F_{22}-F_{12}-F_{21}),\qquad W=\exp(-D),\quad S=\sinh D.
\]
By the N19 affinity identity, \(e^{-\kappa}\le\mathbb E W\) for **every** frozen pair score. This is a joint test of all transfer sectors. Adding separately estimated costs is unjustified. The same construction with \(b=0\) gives the separate winding comparator on the identical held-out streams.

On all stage 2 pairs, minimize mean \(W\) over observable order sign, then clipped, over ascending \(a\in\{0,1/4,1/2,3/4,1,3/2,2,3\}\), then ascending \(b\in\{0,1/8,1/4,1/2,3/4,1\}\). Break ties within \(10^{-12}\) of the global minimum by the given order. Fit a winding-only comparator independently on the same grid with \(b=0\). Both instruments at a given size use the same interacting fitted coefficients in the Haar null, but the appropriate independent marginal \(m,u,v_s\) for that coupling. If the fitted \(a=b=0\), that instrument is the exact trivial bound with no statistical exclusion; report it separately.

## Fresh streams, separation and precision

Seed value (64-bit integer) \(=6202600000+10^6 n+10^5 c+1000s+j\), where \(c=0\) for Haar and 1 for the native interaction, \(s\) is the stage and \(j\) the zero-based chain number. Use the established Wilson heat bath, one overrelaxation sweep after an interacting heat bath, and the registered 256-unit reunitarization. Use adjacent independent chains as pairs. Even-numbered pairs start hot on both chains, odd-numbered pairs cold on both. Each stage uses new chains. A hardware retry reproduces the same seed from its initial condition and retains one complete stream. Fix binary layout and source hash before stochastic acquisition.

| Stage | Coupling | Chains at each size | Warm-up units | Retained draws per chain | Stride |
| --- | --- | ---: | ---: | ---: | ---: |
| 1, centers, scale and event threshold | both separately | 8 each | Haar 2, interacting 4096 | 256 | Haar 1, interacting 8 |
| 2, score training | interacting | 8 | 4096 | 512 | 8 |
| 3, autocorrelation pilot | interacting | 8 | 4096 | 1024 | 8 |
| 4, fresh Haar test | Haar | 16 | 2 | 256 | 1 |
| 5, held-out production | interacting | 32 | \(\max(4096,32B)\) | \(\max(1024,16B)\) | 8 |

Commit the marginal parameters before stage 2. Commit both fitted scorings before seeing stage 3, 4 or 5 for that size. Use the paired-lag autocorrelation rule of N19 (cap 128 lags here) on the joint and comparator weights per independent pair and each chain's three diagnostics. Flag a constant series; either exactly trivial instrument is handled above. The pilot is eligible if the nontrivial primary has a nonconstant series, no nonconstant pilot series reaches the cap, and the least power of two \(B\ge\max(4,8\max\tau)\) is at most 256. Freeze \(B\), warm-up and draw count before production. Prioritize completing n=6 including its controls. Attempt n=8 with the same method when its scheduled work fits. Stop sampling at 23:55 UTC December 11, with 12 GiB total raw storage and one compute GPU at a time. Complete held-out cells may be analyzed if another is ineligible or incomplete. No arbitrary shorter production or reruns for a preferred decision.

## Gates, decision and blinding

Use the arithmetic mean of equally long independent pair means. For each weight, difference or null statistic separately use the largest of the standard error of the pair means and the pooled contiguous batch-mean errors at \(B,2B\) (Haar \(B=8\)). The paired comparison is mean \(W_{\rm joint}-W_{\rm winding}\), with its own error. Report descriptive intervals for it and for the winding instrument. Only the joint instrument, on the two named cells, is primary. Use mean \(\pm3.8\,\mathrm{SE}\) throughout. These are conservative approximate intervals conditional on equilibrium and the chain error model, not distribution-free certainty.

Require all record counts, update counters, input headers and seeds to agree and all features finite. Preserve the raw files, manifests and pre/post-production timing. Run cold, nontrivial gauge transform and three independent center-cut checks of winding signs, neutral blocks and same-slice locality before the first sampled stream; also verify a finite nonconstant swap example by directly summing its two-replica law. In the fresh Haar and four-distinct-chain product nulls of each nontrivial instrument require \(|\bar S|\le\max(0.008,3.8\,\mathrm{SE}(S))\) and \(\bar W+3.8\,\mathrm{SE}(W)\ge1\). Make product pairs from each successive nonoverlapping quadruple \(A,B,C,D\) as \((X_A,Y_B),(X_C,Y_D)\). Require mismatched \(H\) prevalence between 0.30 and 0.70 in both nulls. For hot versus cold interacting production require each absolute difference no larger than the greater of 3.8 combined independent-group standard errors and floors 0.008 for each nontrivial weight, 0.002 for mean neutral block, 0.015 for absolute temporal line; for mean absolute spatial line, normalize by the frozen native \(v_s\) and use floor 0.05. Require defined nonzero standard error on the nontrivial primary and half-width at most 0.006.

With every gate passed, an upper interval endpoint below \(e^{-1/45}\) excludes that seed threshold on this finite box under the statistical model. A lower endpoint above the line leaves the witness above threshold; an interval overlapping gives inconclusive. Gate failure gives inconclusive, even when a central estimate crosses the line. Use \(1/80\) only as a descriptive nested threshold. Values below the line for any individual winding-only or other secondary instrument do not constitute a separately declared primary result. Ask another model family for a sealed independent Rust reduction and compare only after their classification is fixed. Preserve failures. The physical-length assignment is interpolated, and finitely many lattices do not resolve the frequent continuum seed.
