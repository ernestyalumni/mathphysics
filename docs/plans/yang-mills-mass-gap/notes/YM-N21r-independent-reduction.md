# YM-N21r | Independent reduction of the six-slice joint swap test

## Result

Both frozen reductions classify the primary \(1/45\) threshold as EXCLUDES under the registered rule. The descriptive \(1/80\) comparison agrees. At \(\beta=2.3898\) on \(6\times12^3\) the statistical lower estimate for \(\kappa\) is \(0.04218162333\). This lies below \(\log(53/50)\), so the comparison leaves the six-percent seed unresolved even on this lattice.

## Labels

**verified** for the file, gate and arithmetic comparisons of the two reductions. **reproduced** for the approximate statistical decision on these samples. No rigorous confidence coverage, continuum statement or physical scale assignment is implied.

## Evidence

The independent Opus 5.5 implementation, source SHA-256 e1141684feb7ca9c07e539475f9d5cce9bd4b6d5623cce777c392fabb4d83bd2, was frozen in d01c6bd7 from the public design and record format. The executable used for reduction had SHA-256 ea89f5e791f6c05c5bb665d95c90ad9149257ba3efce852df5a0653c65db9897. The same unique list of 280 streams was checked against the committed manifest and verified both before and after reduction. Eight interacting pilot chains and sixteen Haar chains were kept out of the 256 interacting production chains. Each of the 128 independent held-out pairs used 1,024 aligned draws. The independent result was sealed in d59f9625 before reading the producer's results.

The maximum of the 32 pilot autocorrelation estimates was 2.8507438624, giving block size 32. The two implementations print opposite ends of the same two-lag stopping pair. For every actual series the independent output gives the odd first member and the producer gives its even successor. No constant or capped series occurred. The producer checks through lag 128 and flags a stop there, while the independent code flags censoring before adding that last pair. An input reaching that boundary would fail the pilot in either implementation. For the group comparisons the independent output prints signed differences and the producer prints their magnitudes.

The joint mean was \(0.95504259891127\). The largest of the pair, 32-batch and 64-batch standard errors was \(0.00096132746214\), from batches of 64. The half-width \(0.00365304435614\) passed the \(0.006\) cap. The upper endpoint \(U=0.95869564326741\) is below both \(e^{-1/45}\) and \(e^{-1/80}\). Under the swap bound the lower estimate is \(\max(0,-\log U)\). The exploratory paired difference of joint minus winding weights has mean \(-0.0018565130233\). It favors a tighter upper bound on the purity in this comparison. It is not a sector decomposition.

For the independent build and reduction, follow ledger/evidence/YM-N21r/provenance.md. With both sets of reports available, from ledger/evidence run

```sh
python3 -I -B YM-N21r/compare.py YM-N21 YM-N21r
```

The script pins six input files, checks all common fields in 11 statistic rows, five split-start comparisons, all pilot series and both decisions. Across 151 numerical comparisons the largest absolute difference was \(4.9715121\,10^{-11}\) on chain 04's mean-block autocorrelation. That is within the registered \(10^{-10}\) tolerance and compatible with the ten-place pilot table. All counts and decisions agreed.

## Not done / not checked

The independent reducer shares the sampler, stream format, scoring design and observations. This check cannot certify the sampler, equilibrium, adequate mixing or coverage of the 3.8-standard-error convention. Comparing the tables does not substitute for rerunning both reducers on the raw files. This sample was not combined with YM-N20. No upper bound on \(\kappa\) follows from a lower estimate. In particular the result does not establish or exclude a frequent physical-family seed.

## Resume here

Before any further sample, quantify how much tightening is needed to test the six-percent seed and specify any new statistic and gates in a fresh design. Never tune the registered decision on these held-out results.
