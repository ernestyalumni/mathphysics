# YM-N31B — CPU, authentication and parser results

The registration b31b6e3a2 and source freeze 32df97b95 precede
all executions. Both original N30A manifests and all referenced
array and metadata hashes passed the authenticated input checks.
The separate high-precision reader confirmed that the GPU packet
represents the same signed raw rows, physical twice-spin labels,
and ordering as the original CSR. The reference N31Ar oracle
matched its preregistered digest.

All 4,239 ordered primary entries pass the independent Decimal
outer-product versus directed-oracle matrix comparisons. The
one-cube full shift is positive at all nine temporal points, the
two-cube full shift positive through 2.5 and negative at 3, 4, 8
and 64. Both truncated responses pass the positivity and
all-mode lower checks.

| CPU check | Maximum absolute error |
|---|---:|
| Bessel ratios versus directed intervals | 0 |
| Complete signed matrices versus directed intervals | 5.375e-15 |
| Full matrix lowest eigenvalue versus directed intervals | 2.077e-14 |
| Magnetic minus electric identity | 1.749e-16 |
| Electric minus full return identity | 3.455e-15 |
| Signed synthetic outer products | 6e-69 |
| Matrix symmetry | 0 |

Decimal arithmetic used 70 significant digits, exact conversion of
the stored binary64 amplitudes, and the independent continued
fraction. The small Jacobi eigensolver supplies the lowest-eigenvalue
control only. The synthetic sign mutation changed the outside direct
and return channels as predicted, leaving the magnetic mode and the
diagonals unchanged.

The host C++ packet parser and independent CPU packet decoder both
rejected all twelve malformed cases. The primary raw file verifier
rejected both a corrupted array and a missing array on disposable
copies. The host checks preceded primary Gram reduction.

The independent CPU reader exited zero in 0.43 s wall time, maximum
RSS 21,804 KiB with a niced one-core claim. Complete raw CPU outputs,
interchange data and authenticated packet digests remain in the
original run data. No GPU was used for this phase. All CPU resources
were released. GPU calibration will occur only after the competing
registered allocations release.

The CPU check corroborates the three finite-time quadratic responses
in the two open geometries, including the exact magnetic/electric
difference. A different-model-family review remains necessary.
This is a finite weak-spatial-coupling coefficient check, without a
new nonzero spatial-coupling or continuum estimate.
