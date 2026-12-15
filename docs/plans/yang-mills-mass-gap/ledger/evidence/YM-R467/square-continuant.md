# Exact R467a square-spectrum control

Run the registered calibration with Python 3.10 or later.

```sh
python3 -I -B square_continuant.py > square.rows
```

The command takes no inputs and emits the 126 registered
`LEV B CAP LEVEL LO HI` rows. The integer endpoints bound
\(10^{10}\) times the energy normalized by \(b^2\).
It reports the three registered prediction checks to stderr,
including any prediction the certified interval cannot decide.

## Grid convention and inertia

At an integer grid index, multiply \(H-E\) by a common positive
denominator to form an integer tridiagonal matrix. The recurrence for its
leading principal determinants uses the integer diagonal entries and the
square of the integer off-diagonal entry. The inertia count is the number
of sign changes in this determinant sequence beginning with one. Skip
zeros in the sequence. Each interior zero has opposite-sign neighbors
because the off-diagonal entry is nonzero. A terminal zero is a simple
grid eigenvalue. In that case the sign changes before it count strictly
lower eigenvalues by the strict interlacing with the preceding principal
submatrix.

Bisection uses this strict count and the terminal-zero bit. Equality for
the requested ordered level returns a collapsed closed interval
\([g,g]\). Otherwise the endpoints are adjacent grid integers, with
strictly opposite tests for that ordered level. Principal-submatrix
interlacing gives the exact Ritz monotonicity. The code checks both
endpoint inertias and the ordering of their directed grid bounds.

## Full-square interval

The remote cap is \(M=24b\), and the omitted half-line at or below
\(E_{\max}=16b^2\) is bounded below by the registered constant-coefficient
tail. The reducer computes \(\lfloor\sqrt{d^2-u^2}\rfloor\) with exact
integer arithmetic. The stored doubled terminal correction is
\(d-\lfloor\sqrt{d^2-u^2}\rfloor\), so a possible half-integer correction
has no rounding step. The code checks the positive-tail domain and
requires every remote Ritz upper endpoint to be strictly below
\(E_{\max}\).

For the full lower endpoint use the lower grid bound on the corresponding
level of the corrected remote matrix. The true Schur complement lies
above that matrix minus the trial energy there, so its count of strict
negatives is at most the corrected count. For the full upper endpoint
use the uncorrected remote Ritz upper endpoint. The reducer checks both
inertia conditions. Equality collapse applies to the individual finite
comparisons, while the final full interval can span more than one grid
step because it combines the two comparisons.

This calculation calibrates the spin cap of the one-plaquette operator
in the registration.
