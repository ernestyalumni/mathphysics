# YM-N34C — deterministic full-span postprocessing result

The exact scalar reduction and registration precede execution at
904f9d575, and the postprocessor was frozen at 44f149771.
The input is the already acquired and public N34B scalar CSVs at
b2d60d5d3; both exact preregistered file digests matched. This is a
deterministic transformation of known data, not a blind measurement.
One small niced CPU process ran and released. No new integral,
model, GPU, or device calibration was performed.

All nine independent Opus CPU rows and all 81 GPU cutoff/order rows
pass the registered algebraic, positivity, scalar-recomposition and
cross-reader gates. The explicit generalized quadratic roots agree
with the independent symmetric-whitening root formula to the stated
Decimal precision on every row. The largest absolute difference of
any reconstructed eigenvalue between the CPU reader and any GPU grid
row is 1.408e-11; for the high cutoff/order grid it is 6.589e-15.
Numerical values of q and r at Haar contain tiny signed rounding
errors, retained in the machine-readable record without clamping.

| beta | Optimized six-face Ritz minimum | Uniform face sum | Lower/upper constant weight |
|---|---:|---:|---:|
| 0 | 3 | 3 | degenerate |
| .01 | 2.999975000326 | 2.999987499635 | .00001406 |
| .05 | 2.999375203327 | 2.999687272375 | .00035147 |
| .1 | 2.997503247309 | 2.998746369498 | .00140478 |
| .5 | 2.939421221681 | 2.966702530642 | .03420271 |
| 1 | 2.776907035531 | 2.851681750301 | .12421795 |
| 2.3898 | 2.201265062799 | 2.298833697728 | .36797983 |
| 3 | 2.070785283587 | 2.161521308467 | .41056272 |
| 4 | 2.012451757712 | 2.097245231349 | .43465009 |

At the three small positive beta fixtures the reconstructed coefficient
(3 - minimum)/beta^2 is 0.249996745, 0.249918669, and 0.249675269,
consistent with the analytic leading coefficient 1/4 for this
three-dimensional geometry. At beta=4 the optimized span value is
below the separate analytic large-beta limit (99 - sqrt(201))/40.
The finite-coupling optimizer is in the two-group constant sector by
the algebraic proof of N34u, rather than by fitting these numbers.

The complete deterministic comparison record is generated from the
public scalar input files and contains no acquisition metadata or
local paths. A different-model-family review of the scalar-only
reduction is still required; the original scalar integrations have
the separate N34B cross-family comparison. These derived estimates
inherit its floating quadrature and rounding status. Neither the
minimization over a six-observable trial span nor this numerical
agreement is a lower bound on the full auxiliary heat-bath gap or
a continuum mass-gap estimate.
