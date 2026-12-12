# YM-N21 | Native pilot and production freeze

The N21 design at `e32855da` fixes all gates, coefficients, seeds and the acquisition deadline. The estimator patch at `51c43a85` uses the N20 source with N21's replication sizes, seed schedule and independent-pair group errors. The controls in `fixtures.txt` passed before the first pilot stream. The sampler, estimators and sampling layout were pinned before sampling. Only the sampler binary is reused directly. N21 builds a separate reduction binary.

All 24 fresh control streams passed the record and checksum checks. In `pilot-n6.txt` the largest of 32 autocorrelation estimates is 2.8507438624 for pair 3, series time-A, with stopping lag 26. No nonconstant series reached lag 128. The joint weights varied. Rounding eight times the maximum up to a power of two gives **B = 32**. The fresh Haar gates in `haar-n6.txt` passed at their prescribed block size 8.

Production is now fixed at 256 independent interacting chains, 128 adjacent pairs split into 64 hot and 64 cold pairs. Use 4096 warm-up units followed by 1024 retained draws per chain separated by eight units. Use 32 and 64 for pooled batch errors, and the separate independent pair means for each start group. The product null has 64 disjoint quadruples. No control observations enter the primary estimate.

## Replay

Run the following from this evidence directory with absolute environment variables `RAW` for the sealed streams and `SCRATCH` for an empty writable directory. The frozen reducer source uses Rust 1.97.1. Check the two source digests, patch output and the controls against the archived files. The last command applies only after all production streams have been sealed, checked with `raw-n6.sha256` and committed.

```sh
sha256sum ../YM-N20/reduce.rs
patch --batch -o "$SCRATCH/reduce.rs" ../YM-N20/reduce.rs < reduce.patch
sha256sum "$SCRATCH/reduce.rs"
rustc --edition=2021 -C opt-level=3 -C overflow-checks=yes -F unsafe_code "$SCRATCH/reduce.rs" -o "$SCRATCH/reduce"
"$SCRATCH/reduce" audit
HERE=$PWD
(cd "$RAW" && sha256sum --check --strict "$HERE/controls-n6.sha256")
"$SCRATCH/reduce" pilot "$RAW" 6 1 ../YM-N20/marginal-n6-c1.txt ../YM-N20/fit-n6.txt
"$SCRATCH/reduce" haar "$RAW" 6 0 ../YM-N20/marginal-n6-c0.txt ../YM-N20/fit-n6.txt
(cd "$RAW" && sha256sum --check --strict "$HERE/raw-n6.sha256")
"$SCRATCH/reduce" held "$RAW" 6 1 ../YM-N20/marginal-n6-c1.txt ../YM-N20/fit-n6.txt 32 haar-n6.txt
```

For arithmetic audit only, `diagnostics.patch` adds two print statements to the patched source. The producer runs this after sealing, writes `GROUP` and `DETAIL` lines to `starts-n6.txt` and requires every other line to match the frozen reducer output byte for byte. Its output never selects the block, thresholds or classification.

The parent reducer source digest is `e1ad5a98b482041c2b2244855855b71c6330cbd658a484d82f73cc63a46f7544`. After patching it must be `2fbee5bc6095aefdd3030619e0f248fa62949d4eda5965a79111336ddacd6759`. The production decision follows `design.md`, including the one-sided interpretation and the conditional calculation of the lower estimate for $\kappa$.
