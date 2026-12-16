# YM-R428c L5h. The first integer period for a prescribed trace accuracy

## Discrete time comparison

Each entry is a propagation time in lattice steps. The first
five tests use the **optimal total spectral rank** on the open
Gaussian spatial cube and require 99% of the full singlet
trace. The last column uses the independent criterion
\(H_p=2\log Z_p-\log Z_{2p}\le1/45\) from
[R83](YM-R83-growing-gaussian-spatial-gluing.md).
Z uses vacuum normalization. No local bond dimension is
identified with a column.

| Side | Rank 1 | Rank 32 | Rank 64 | Rank 96 | Rank 4,096 | First H pass |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 8 | 8 | 7 | 7 | 7 | 8 |
| 12 | 11 | 11 | 10 | 10 | 9 | 11 |
| 16 | 15 | 14 | 13 | 13 | 11 | 15 |
| 32 | 28 | 26 | 25 | 24 | 21 | 28 |
| 64 | 55 | 50 | 48 | 47 | 41 | 54 |
| 128 | 108 | 98 | 95 | 93 | 81 | 107 |

All 36 tests separated consecutive periods. The two rank
readers agreed on 120 endpoint decisions. On all six sides
the 96-state threshold lies strictly after L/2 and no later
than L, and H passes later, exceeding the registered prediction
of at least four such cases. For example, at side 128 the
96-state prefix first suffices at p=93. The two-trace test
first passes at 107, while 99% in the vacuum alone needs
108. A good 96-state approximation by itself cannot certify
this thermal criterion.

A first time refers to integer periods. The thermal quantity
is evaluated on this one cube without any additional spatial
gluing claim. It is a different test from prefix retention.
Neither this comparison nor increasing p at fixed L establishes
a physical mass scale.

## Tail and threshold argument

Use the two energy grids already counted in
[L5e](YM-R428c-opencube-finite-ranks.md). At \(p\ge L/2\),
compute the first r weights and their complement separately
in each ordered list. The upward-rounded energies bound
each ordered weight from below, and the downward-rounded
energies bound it from above. The resulting prefix bounds
are \(A_-,A_+\), with omitted sums \(B_-,B_+\).
On the upper side only, charge the full L5e upper tail in
absolute units times
\[
                    e^{-64\pi(p/L-1/2)} .
\]
Every uncomputed state in that grid costs at least 64 in
the chosen radius units. Convert the published relative
bound with the L5e upper endpoint for the original Z at
half time. The lower side drops all uncomputed terms.
The rank tests are
\[
       A_+\ge 99 B_- \quad\text{necessary},\qquad
       A_-\ge 99 B_+ \quad\text{sufficient}.
\]
Use the same sums to bound \(Z_p^2/Z_{2p}\) with opposite
denominator endpoints, and compare with the interval for
\(\exp(1/45)\). The grid prices use outward multiplication
at 240 decimal places. The additional tail and the last
exponential use the R83 interval routines.

The exact prefix share is nondecreasing in p because
every retained energy is at most every omitted energy.
Equivalently, cross-multiply the two shares at different
periods and pair each retained weight with each omitted
weight. Likewise H is nonincreasing since its derivative
is \(2[(\log Z)'(p)-(\log Z)'(2p)]\le0\) by convexity.
Thus finding a sufficient pass and ruling out even the
necessary test one step earlier certifies a first period.
The search uses bisection only to locate those adjacent
witnesses. It need not infer monotonicity of the rounded
arithmetic endpoints.

## Reproduction

Design 8809aa09 and reducer 89e08a44. Use the L5e private
data directory with both polynomial sets and run the
adjacent periods/period.py in isolated Python. The complete
arrays are compared bytewise again. Chinese remaindering
and the rank decisions at both neighbors are checked with
the separate offline Qwen routines, including a reverse sum
using the opposite grid's prefix allowance. The H calculation
uses the joint rank code's total bounds. It has no independent
cross-family projection proof in this step.
See [all endpoint decisions](../ledger/evidence/YM-R428c/periods/periods.txt)
and the [output checksum](../ledger/evidence/YM-R428c/periods/results.sha256).
