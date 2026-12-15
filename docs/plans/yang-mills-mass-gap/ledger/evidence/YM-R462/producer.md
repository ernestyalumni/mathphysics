# Running the R462 primitive-twist reader

Use the matched R454 table from the seal in design.md. Run only after both interval readers are frozen and the low-priority CPU allocation is recorded. The R459 helper must be byte-identical to quadrature.py at d7af38e5. The primary hashes those helper bytes before loading the source, and the helper verifies the input seal before parsing any partition row.

```sh
python3 -I -B walsh_intervals.py "$R454_ROWS" --quadrature "$R459_QUADRATURE" \
    > "$OUTPUT/r462-primary.rows" 2> "$OUTPUT/r462-primary-audit.txt"
```

After gathering both packets into the same checkout, the sibling YM-R459 evidence path is the default, so the explicit helper option can be omitted. The programs use Python 3.10 or later and the standard library. The reader emits 180 rows. It uses period eight only for the held-out audit, after deriving each case's intervals.

The same Gaussian and Lobatto witnesses are used for all three variants. The independent group boxes clip lower endpoints at zero. A group fourth-trace upper endpoint is capped by the ordinary upper trace when obtaining its witness support. For zero central groups the lower witness vanishes and the upper is \(M^4 y^3\), including the case \(M=0\). Every fourth-period group coefficient receives the shared secant or tangent adjustment before choosing box endpoints or applying the Walsh adjoint. The one-cut extreme values use the feasible rectangle corners, its intersections with the two lines \(Z_z=\pm Z_0\), and the origin if feasible.

Bounds use 100 rational bisection steps and round outward to integer units at \(10^{-12}\). The code checks that the linearized denominator stays positive in the independent group boxes as well as in the primitive boxes. At zero error the exact R459 bounds are checked against the bisection brackets and emitted at their exact outward rounding. Stderr identifies brackets crossing a displayed decimal boundary and reports held-out containment and the largest improvements.
