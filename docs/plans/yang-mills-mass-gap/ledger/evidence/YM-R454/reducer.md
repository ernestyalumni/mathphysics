# R454 directed earlier-period reducer

Supply both exact reader streams in the registered order. The command
validates and compares all 160 rows before calculating any endpoint.

```sh
python3 -I -B reduce.py electric.txt independent.txt
```

The exact constant control requires the rank-one eigenvalue \(2^{12}\)
in the neutral sector and zeros elsewhere. The separate synthetic
control has equal positive eigenvalues within each occupied block
and different eigenvalues across blocks. Its resolved interpolation
must saturate the exact purity, while the scalar interpolation must
be strictly smaller.

For \(t=4\), the reducer calculates the scalar and fully resolved
versions at \(s=1,2,3\). It also compares all seven nonzero electric
mask characters as candidate single cuts. A cut groups sector e by
the parity of its pairing with the mask. The printed best cut is the
one with the largest guaranteed directed lower endpoint. Tied cut
masks are printed together. Period ranks sort the guaranteed lower
endpoints, and an equals sign joins tied periods. The threshold
comparison is a separate check against a rational alternating bracket
for \(\exp(-1/45)\).

## Rounding and error conventions

For a positive trace A and a specified error \(\epsilon\), use
\([A/(1+\epsilon),(1+\epsilon)A]\). Exactly zero blocks stay zero.
The earlier-period formula uses the lower period-four block trace,
the upper period-s block trace and the upper total period-four trace.
Put the full dimensionless denominator inside the radicand before
rounding. Exact integer square or cube comparisons bracket the root
outward on a \(10^{-15}\) grid, and the reducer sums the lower
endpoints. For \(s=3\) it uses the same grid for the rational term.
The code checks the exact common error factor raised to the root
degree before taking any roots.

With unperturbed data the reducer checks period monotonicity by
cross-powers of the radicands, separately in every block. For
refinement it checks the weighted-ratio totals in the Jensen
comparison and the exact equality or strictness criterion. Directed
root rounding can make bounds look tied near equality, so the
strict latest-period prediction uses the pre-rounding comparison.
The exact period-eight traces are checks and a comparator. They
are never inputs to the earlier-period or R449 lower endpoint.

The R449 endpoint takes the maximum of the collision and interpolation
lower numerators in each block. Under the error model the collision
expression uses the upper period-two and lower period-four trace.
The positive interpolation term uses the same outward choices.
All terms share the upper ordinary period-four denominator. The
combined line takes the maximum of the independent certificates.

The outputs describe this finite binary-gauge check only. A threshold
result on an individual fixture is diagnostic.
