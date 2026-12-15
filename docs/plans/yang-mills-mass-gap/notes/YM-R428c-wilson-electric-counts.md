# YM-R428c L6h. Electric-cut counter dimensions

## Result

On the \(q=6,\ L=12,\ \beta=2.3898\) comparison the
registered electric cut with a partial twist achieves
**60.84 effective states per link**. The target below
96 passed. The direct electric cut achieves 102.54,
and the earlier [L6g](YM-R428c-wilson-budget-counts.md)
spatial cut achieves 170.25. This separates the gain
from changing representation and the further gain
from the improved inequality in the same representation.

The common target is at most \(2^{-10}\) relative
loss under repeated electric projection for the full
heat trace at integer times two through \(p=2q\).
The same tolerance applies to the loss
\(1-(\mu_i/\lambda_i)^t\) of each ordered level with
\(\lambda_i\ge e^{-1}\lambda_0\), using the full
vacuum threshold also in a sector. These are proposed
upper bounds conditional on the
[split-twist proof](YM-R428c-wilson-split-twist.md),
L6d and the mask argument. The count does not require
the analytic estimates to be true.

| q | Beta | Spatial cut | Electric direct | Electric split |
|---:|---:|---:|---:|---:|
| 4 | 2.04 | 135.85 | 80.06 | 51.72 |
| 6 | 2.27 | 153.16 | 94.18 | 46.62 |
| 8 | 2.37 | 160.74 | 106.75 | 54.52 |
| 16 | 2.60 | 205.42 | 135.88 | 85.10 |
| 32 | 3 | 301.37 | 160.76 | 94.37 |
| 64 | 4 | 469.05 | 226.86 | **161.29** |
| 6 | 2.3898 | 170.25 | 102.54 | 60.84 |
| 16 | 16 | 3,005.53 | 1,757.10 | 1,092.25 |

All six R22 planning rows improved. Five fell below
96 on the geometric mean. The row at \(q=64,\beta=4\)
missed it. The large-beta control at \(q=16,\beta=16\)
remained above the target as predicted. All 18 rows
are in the [output](../ledger/evidence/YM-R428c/electric-budget/report.txt).

At \(q=6,\beta=2.3898\) the best split counts for
D=32, 64 and 96 were 100.96, 67.34 and 60.84.
The winner uses 72 links per block, \(z=25/16\),
\(w=9/8\) and charge 102 bits. The cap is twice-spin
15. The unreduced single-link space still permits
1,496 states. A block count N is reported as \(N^{1/72}\)
in this example. This is neither an individual link
dimension nor an upper bound on a contraction bond.
Exact Wilson contractions, the magnetic approximation
and estimates of a physical gap remain distinct tasks.

## Checks

The [registration](../ledger/evidence/YM-R428c/electric-budget/design.md)
is at `ce1d2813`, the paper proof at `47651a50`,
implementations at `24e59fd9` and input hashes at
`c67ea58f`. The CUDA binaries and the Mac Qwen
polynomial routine are unchanged from L6g.
The machines independently evaluated the charges by
rational expressions using different forms of the
double-angle identity. They checked both possible
omissions on the unrounded costs before ceiling.
Both 2,712-entry shift schedules agreed, including
1,996 nonzero optimal shifts in the second profile.
All 6,840 shifted masks were included in the
corresponding direct masks.

For the two profiles the GPU calculations used
123,846 and 121,398 prime channels respectively.
The RTX results were identical between the two
devices for each profile and agreed with the ARM64
integers on both parity components of all 13,684
trials including controls. Each modulus product
strictly exceeded the applicable rectangular
dimension to the block power. No floating comparison
decided a threshold.

For replay use `ledger/evidence/YM-R428c/electric-budget/`.
In each scratch directory `direct/` and `shifted/`
invoke `primary.py METHOD` and `secondary.py METHOD >other.txt`
with METHOD the directory name. Run the `../budget/mask.cu`
binary on both devices per L6g using each directory's
`input.bin` and distinct output names `desktop.bin` and
`laptop.bin`. From the parent of the two scratch
directories run `compare.py >report.txt`. The full
integers and raw channels are referenced by hash.
All measurements here are solely dimensions and
admissibility checks.
