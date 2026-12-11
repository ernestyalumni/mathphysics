# YM-N17b. Two-layer Wilson heat-bath calibration

## Result

**PASS by the registered rule.** At $\beta=1.87331$, the finite-volume Binder cumulant of the Polyakov loop was $0.456882$ on $10^3\times2$ and $0.455702$ on $16^3\times2$. Both decision intervals were contained in the prespecified $[0.4358,0.4758]$. All hot/cold comparisons and 48 autocorrelation windows passed. This decision concerns the production update, the two finite volumes, and this particular observable.

## Labels

**Reproduced** at the registered tolerance in the primary reduction. A separate model family will reduce the sealed series independently. The benchmark $0.4558(3)$ for the 10/16 finite-volume crossing is a **source-claim**. A. Velytsky, *Finite temperature SU(2) gauge theory: critical coupling and universality class*, Int. J. Mod. Phys. C **19** (2008), 1079–1093, Eq. (1), Table 3. [Paper, Table 3](https://arxiv.org/pdf/0711.0748#page=9).

## Evidence

The prediction, fresh seeds, driver hash, error rules, analytic controls and analysis implementation were committed at `2b608864` before acquisition. A separate earlier packet, YM-N17, stopped when its pilot exceeded its block allowance. Only the twelve new independent trajectories enter this result.

| Spatial side | $g_4$ | Chain jackknife SE | Block jackknife SE | Registered interval |
|---:|---:|---:|---:|---:|
| 10 | 0.456881505028 | 0.001145774444 | 0.001022742644 | [0.452252576274, 0.461510433782] |
| 16 | 0.455702282280 | 0.001178210438 | 0.001477321456 | [0.449733903597, 0.461670660963] |

Each size contributed six independent chains at 65,536 readings per chain. A chain comprised 32 contiguous blocks of 2,048 readings. The interval half-width is 4.04 times the larger jackknife SE. This replicated-chain procedure has approximate coverage. The largest autocorrelation time among the 48 windows was 37.919371 readings, in signed $P$ for $L=16$, hot seed 17831605. The registered maximum was 128 readings. The four hot/cold mean differences in $P^2,P^4$ were each below four combined SE computed from the independent chain means. All individual windows and both start-specific SEs appear in `ledger/evidence/YM-N17b/reduction.txt`.

The sealed acquisition contains 786,432 readings. The twelve headers, start labels, seeds, reading counts, monotone time indices, checksums and successful exit codes matched the design. The acquisition interval was 16:12:30–17:11:30 UTC on December 11. The exact seeds and content digests are in `ledger/evidence/YM-N17b/chains.tsv`. The separate private acquisition manifest had SHA-256 `1f667b04c9fb564ad1fa232c3453981f9c637f0c2aa9ae2565a4dcd9b2a1f344`. The original driver source and binary retained the hashes registered in the design.

With `RAW` denoting the directory of the twelve series and `OUT` a build directory, the registered analysis is reproducible from the repository root:

~~~sh
rustc --edition=2021 -O docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N17/reduce.rs -o "$OUT/reduce"
"$OUT/reduce" controls
"$OUT/reduce" replication "$RAW"
~~~

The controls passed before acquisition. They test the moment ratio, deletion jackknife, independent-group SE, a constant autocorrelation series, and an alternating series. The old pilot reduction also reproduced its original transcript byte for byte using the extended reducer. The new full reduction has SHA-256 `d2265b3339ef8c14849f10c6ab1d0a28523660095662fe5b94d4b02c3ee1ef62`.

## Not done / not checked

The experiment makes no determination of a thermodynamic critical coupling or a continuum observable. These finite-temperature cumulants do not test four-direction transfer-matrix purity at the physical crossover or establish the seed. The longer simulation and its acceptance rule were prospective, and no change to them was made after acquisition started.
