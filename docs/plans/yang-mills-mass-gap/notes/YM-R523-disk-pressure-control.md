# YM-R523. Directed SU(2) disk pressure controls

## Result

The Poisson-convolution and backward-Bessel-ratio readers overlap
on all 84 interval fields in 28 cells. At the resealed cutoffs both
satisfy the \(2^{-160}\) width criterion for the extracted
coefficients. All 40 registered sign, proximity, and cancellation
predictions pass.

At \(n=5,\beta=1024\), the first scaled correction
\(\beta\log(Z_n/L_n)\) is about \(-0.0000880224408857\),
while the second scaled correction is about \(-0.0901349794669\).
This resolves the test of the vanishing first coefficient and
the proposed second coefficient \(-9/100\) on that grid.

The first materialization stopped at the registered width gate.
The wider geometric cutoffs were sealed before corrected execution.
The fixture parameters, decision thresholds, and predictions were
kept as registered.

## Labels

The finite directed calculations are **reproduced** with different
input and normalization methods authored by the same model family.
Cross-family review is pending. The \(n=4\) geometry is the flat
open tile in [R483](YM-R483-full-coarse-wilson-hessian.md), §4.
The bridge pressure interpretation is the one-step conditional
expansion in R521.

## Evidence

Write \(A_n=\beta\log(Z_n/L_n)\) and
\(B_n=\beta(A_n-b_n)\), where \(L_n\), \(b_n\), and \(c_n\)
are as specified in the [registered design](../ledger/evidence/YM-R523/design.md).
The largest tested coupling gives the following values, rounded
for display.

| \(n\) | \(A_n\) at 1024 | \(b_n\) | \(B_n\) at 1024 | \(c_n\) |
|---:|---:|---:|---:|---:|
| 2 | \(-0.187545795938\) | \(-3/16\) | \(-0.0468950397444\) | \(-3/64\) |
| 4 | \(-0.0938531111780\) | \(-3/32\) | \(-0.105585846202\) | \(-27/256\) |
| 5 | \(-0.0000880224408857\) | \(0\) | \(-0.0901349794669\) | \(-9/100\) |
| 8 | \(0.328144933697\) | \(21/64\) | \(0.0204121059115\) | \(21/1024\) |

Both readers use geometric remainder estimates for their positive
character tails. The second obtains the scale at \(\beta\) from the
closed \(n=2\) integral at \(2\beta\). This avoids sharing the
Poisson normalization. The logarithm and comparison use shared
directed scalar interval arithmetic.

```sh
evidence=docs/plans/yang-mills-mass-gap/ledger/evidence/YM-R523
python3 -E -B "$evidence/run_disk.py" poisson > "$RUN/poisson.jsonl"
python3 -E -B "$evidence/run_disk.py" ratios > "$RUN/ratios.jsonl"
python3 -E -B "$evidence/compare.py" "$RUN/poisson.jsonl" "$RUN/ratios.jsonl"
```

The final receipts have SHA-256 values in command order

```text
8d36442f3e3c686a057971c88da4275c8dd54251a8856006838d56d486bab906
f30c9edd70aa54309ea8ce840f78df90abc8b5b8b2cbc03ad18ce08c88860659
ab244ac9ed3332ca9a61b258d9487c3c8b8c8da104b1cd49f0872ef70d70a15d
```

The [width-gate recovery](../ledger/evidence/YM-R523/width-recovery.md)
records the original width failure, its diagnosis, and the two
enlarged cutoffs. The original raw rows were retained independently.

## Scope

The enclosure checks concern a finite grid of actual convolution
integrals at fixed disk geometry. Estimates on a growing spatial
region, induced action, or physical spectrum require additional input.
