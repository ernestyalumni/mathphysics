# YM-R500a. Exact folded-mode and rational-filter controls

## Result

The direct sampled lattice sum and rationalized mode formula agree on
2,976 rows with 14,880 data fields in two prime fields. The comparisons
include each orientation separately, the paired sum, the additive
constant, and the total. The positive rational evaluation and partial
fractions agree on 161 fields. All ten registered numerical predictions
hold.

At degree \(n=128\) the gapped synthetic upper bound is \(8.12499\,10^{-136}\).
A separate high-energy atom at \(z=2^{-40}\) of mass \(2^{-40}\) adds
\(1.72716\,10^{-145}\). In a separate fixture, a shell atom of mass
\(2^{-20}\) adds \(3.17051\,10^5\) to the upper bound. Common absolute
interval radius \(2^{-512}\) on the separate transform readings adds
\(1.93816\,10^{440}\). Meeting an additive error budget \(10^{-3}\)
for this filter integral requires a radius of \(2^{-1985}\) or smaller
among integer dyadic exponents.

## Labels

The finite modular and rational comparisons are **reproduced** by
two different algorithms with common Codex-family authorship.
Cross-family review is pending.

## Evidence

The [registered design](../ledger/evidence/YM-R500a/design.md)
specifies the two exact comparisons. The R500 time-sum identity has
its own algebraic proof. The lattice fixture uses \(a=1\), complete
Fourier representatives through \(N=128\), decays from \(2^{-20}\)
through \(65535/65536\), and the additive constant \(17/19\).
The two orientations differ by \(1-q^N\) in every Fourier mode.
The nonzero modes kill the added constant, and the zero mode records
its full contribution.

Run the standard-library readers from the repository root.

```sh
evidence=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R500a
for reader in direct transformed; do
    for fixture in modes filter; do
        python3 -I -B "$evidence/${reader}_reader.py" "$fixture" \
            > "$RUN/$reader-$fixture.jsonl"
    done
done
python3 -I -B "$evidence/compare.py" "$RUN/direct-modes.jsonl" \
    "$RUN/transformed-modes.jsonl" "$RUN/direct-filter.jsonl" \
    "$RUN/transformed-filter.jsonl"
```

Each pair of raw mode files is byte-identical, as is each pair of
filter files. The mode, filter, and comparison receipts have respective
SHA-256 values

```text
79fb181562dee0a4e066daf7ea6992c4b050bc8d88ed69a08eb3af70816b5ad0
6b0b100818250fbe26f80568a79509cf94d3ec3c875c0c167062038ff47a8d5f
75f7ecb1a2197b5f1bbb30b1d030c2a74521c7d62dfc2d99c6e45a6b303ad3aa
```

All decimal entries here are rounded for display. The registered
shell-atom mass \(2^{-20}\) is \(9.53674\,10^{-7}\).

| \(n\) | Gapped bound | Shell atom contribution | High-energy atom contribution | Minimum bits for \(10^{-3}\) |
|---:|---:|---:|---:|---:|
| 2 | \(1.91264\,10^{-2}\) | \(1.44089\,10^{-6}\) | \(2.97313\,10^{-14}\) | 36 |
| 4 | \(1.16816\,10^{-4}\) | \(2.18538\,10^{-6}\) | \(2.48014\,10^{-16}\) | 67 |
| 8 | \(7.33113\,10^{-9}\) | \(5.00705\,10^{-6}\) | \(1.69099\,10^{-20}\) | 128 |
| 16 | \(1.73169\,10^{-17}\) | \(2.62835\,10^{-5}\) | \(7.85994\,10^{-29}\) | 252 |
| 32 | \(1.24345\,10^{-34}\) | \(7.24250\,10^{-4}\) | \(1.69816\,10^{-45}\) | 499 |
| 64 | \(2.02697\,10^{-68}\) | \(5.49923\,10^{-1}\) | \(7.92678\,10^{-79}\) | 994 |
| 128 | \(8.12499\,10^{-136}\) | \(3.17051\,10^5\) | \(1.72716\,10^{-145}\) | 1985 |

For the same absolute error budget, 128, 256, and 512 bits suffice
through \(n=8,16,32\) on this grid, respectively. The three endpoint
additions there are \(7.54021\,10^{-4}\), \(3.13036\,10^{-5}\) and
\(7.83316\,10^{-8}\). All checks use exact rational values.

## Scope

The rational transform nodes are synthetic. The tested error is the
exact contribution for independent interval radii on the transformed
readings of this one certificate. Applying the certificate to actual
Wilson data requires the matched readings, certified errors, and the
lower anchor weight \(w_*\) on the physical shell. Compact spectral
coordinates control atoms at large absolute energy difference. A
transition between two high states can still have difference inside
the shell and contribute there.
