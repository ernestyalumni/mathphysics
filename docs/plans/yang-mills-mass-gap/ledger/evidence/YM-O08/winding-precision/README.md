# Winding-sign precision replay

**Reproduced finite arithmetic check.** All 40 R61 chains produced the archived XOR counts, byte for byte. Every 64th recorded sweep contributed all three axes on each time slice. All 33,792 winding signs had a strict enclosure on the same side of zero as the Rust observer. Reconstruction of the labels from these signs reproduced all 2,560 audited XOR histograms. The smallest certified absolute sum was 0.00023172331675225252 at cell 2, replica 5, sweep 3136, time 0, axis 2.

The December 1, 2026 design fixed the sweep interval, seeds, arithmetic method, synthetic controls and treatment of unresolved cases before collecting margins. The SHA-256 digest of that registration is `3cdeea9203ff28f37ae8f35b4e260cefcca2d7bbc8f5c1f02e343eb46ac89b1d`.

The reference files comprise the original 36 completed streams and the four subsequently recovered streams in the last cell. The arithmetic inputs are the binary64 link components of the replay. The original archive recorded histogram streams. It contains no fingerprints of the original microscopic link arrays. The results cover the sampled winding evaluations. Accuracy of the simulated dynamics, equilibration, the other 63 sweeps in each block and the physical seed remain untested here.

## Reproduce

Use Python 3.9 or later, Git and a Rust compiler supporting `f64::next_up` and `next_down`. The recorded compiler was rustc 1.97.1 on x86-64 Linux. Set `YM_SOURCE` to the mathphysics checkout containing the recorded Git object or the five frozen source files. Set `YM_SCRATCH` to an external build and output directory. Each invocation creates a fresh run directory and a compact receipt. The scratch run retains the generated observer, its complete stdout and the per-coordinate enclosures.

```sh
python3 -B verify.py --source-checkout "$YM_SOURCE" --scratch "$YM_SCRATCH" \
  --receipt-dir "$YM_SCRATCH/receipts" --chain 0 0
```

The command checks 490 exact-rational controls before running the chain. The expected first-chain result is 768 strictly certified signs and 64 matching audited histograms. Supply `--all` in place of `--chain 0 0` for a serial replay of all 40 streams, or `--controls-only` for the fixed synthetic suite. Cell indices 0 through 4 mean `(n, β) = (4, 2.4), (2, 2.4), (4, 0), (6, 2.27), (6, 2.285)`. Replicas run from 0 through 7, with seeds `106301 + 10 × cell + replica`. The frozen source sets the burn-in to 2,048 sweeps, then records 4,096 sweeps.

## Arithmetic and evidence

The original observer multiplies quaternions around each winding line. The independent evaluator partitions the same links into lines by coordinates and multiplies the corresponding complex matrices. For a link with components $(a_0,a_1,a_2,a_3)$, the first matrix row is $(u,v)=(a_0+i a_3,a_2+i a_1)$, and the second is $(-\bar v,\bar u)$. Each primitive sum, difference and product rounds its interval bounds outward by one adjacent binary64 number. Complex products retain separate intervals for both components. The real part of the first diagonal entry is the half trace. The verifier sums the half traces before determining the sign. An interval containing zero is unresolved. The instrument saves the exact link bits for every unresolved or disagreeing case in scratch.

The Python control uses exact fractions and the four-component quaternion formula. Its 363 primitive and 127 path cases include subnormal rounding, both multiplication orders of three noncommuting factors, exact zero and near cancellation. The two near-cancellation controls correctly enclosed zero even though their exact rational signs were known.

The compact receipt records the frozen source hashes, control transcript digests, all 40 pairs of stdout and margin digests, and the full-run minimum. A source checkout with rebased history can supply the same five files. The verifier checks their bytes before installing the measurement hook. [Recorded receipt](receipt.json) · [Replay entry point](verify.py) · [Exact controls](controls.py) · [Interval implementation](interval.rs)
