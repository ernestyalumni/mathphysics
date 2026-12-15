# Exact excitation reducer for R451

Use Python 3.10 or later. The input files contain the registered
`trace2 Q INTEGER` and `vector Q DEGREE INTEGER` rows, with no headings
or timings. The reducer compares the two exact readers before using
any trace or vector moment.

```sh
python3 -I -B reduce.py first.txt independent.txt \
    --r435-integers old-integer-table.txt
```

The authenticated prior table is the 32-sector integer table in the
R435 Stage I manifest. The reducer checks its pinned SHA-256, extracts
the eight `cube interacting` sector second traces, and compares their
sum in the same \(2^{72}\) operator scale to the q=2 R451 trace.
Alternatively pass the previously verified raw sum directly with
`--r435-q2-trace INTEGER`. The output records whether an authenticated
table or a separately supplied value was used. The reducer does not
substitute the new q=2 trace for the old one.

Full mode expects \(q=2,4,15\) and all twelve vector moments in each
case. For an explicitly selected two-case pilot, pass the cases in
increasing order, for example `--pilot 2 15`. A pilot that omits q=2
cannot assess the old trace agreement. Keep the old trace check for the
full reduction.

## Arithmetic and controls

For each \(k=0,1,2,4\), divide the vector moments at degrees
\(2k+1,2k+2,2k+3\) by degree \(2k\) to obtain \(b,c,d\).
The reducer uses exact fractions for
\(\eta=c/b,\ \rho=d/c\) and checks \(b\le\eta\le\rho\).
Let \(Z_2\) denote the all-sector second trace. It computes
\[
 U_b=\frac{Z_2-b^2}{b^2},\qquad
 U_\rho=\frac{Z_2-\rho^2}{\rho^2},\qquad
 U_E=\frac{Z_2-2d/b+(c/b)^2}{\rho^2}.
\]
It verifies \(0\le U_\rho\le U_E\le U_b\) exactly and verifies that the
difference between the two numerators at rho is \((\rho-\eta)^2\).
All registered threshold decisions use the exact \(1/90\) test.
The ordinary use of this finite calibration requires the same transfer
normalization across each row. The common q-dependent scale cancels
from the bounds.

Only the printed upper endpoints are rounded upward. The line labeled
`lambda_subtraction` also shows a separate conservative comparison
after flooring the normalized Rayleigh lower bound rho to thirty
decimals before the subtraction and division. It gives both the
rounded deficit and the extra bound looseness from this artificial
rounding. The main decisions use exact subtraction and do not use that
rounded denominator.

The two-state control checks the rank-one Schur direction by matrix
multiplication. The trial \((1,0)\) is used only for the operator
formulas, where the Schur bound passes and the b bound fails. The
strictly positive trial \((3/5,4/5)\) also verifies the conditional
kernel formula with probability-normalized joint and marginal
masses. For the uniform reference measure the matrix represents
the kernel with entries \(2K_{ij}\), and the trial function has
entries \(\sqrt{2}\,v_i\). These factors cancel in the joint and
marginal mass formulas in the reducer. A one-state operator must give
zero excitation residual.

Use `--exact` to print the full rational bounds and normalized
moments. Predictions are reported for each of the three bounds,
including first passing filter count. A missed prediction leaves
the raw data unchanged. This tests a finite binary gauge fixture and
does not supply an SU(2) continuum estimate.
