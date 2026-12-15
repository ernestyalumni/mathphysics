# Running the primary R449 lift

Use the full R447 rows and the SHA-256 from the independent comparison seal. The digest must match the exact input bytes before the reader parses any row. Run after both implementations are frozen and the low-priority CPU allocation is recorded.

```sh
python3 -I -B lift.py "$R447_ROWS" --sha256 "$R447_SHA256" \
    > "$OUTPUT/r449-primary.rows" 2> "$OUTPUT/r449-primary-audit.txt"
```

The reader uses Python 3.10 or later and the standard library. It emits 105 rows in case-major order. Each case has 32 base rows followed by three final rows. The decimal output is rounded downward to 15 places, with an independent \(10^{-50}\) downward internal grid.

For a base shape \(x\) with \(x_i=1\), the exactly measured ordinary ratio \(P_i(x)\) initializes the length-one input. The grouped base computation instead bounds \(P_i(D_i x)\), the second doubling in direction \(i\). Later cross-axis bounds use the denominator upper bound one. The apparent same-level input in a transverse comparison uses an already supplied basic endpoint when available. Otherwise its longitudinal lower bound comes from a box one level earlier. The reader combines valid longitudinal and transverse routes by taking their maximum and compares all 24 cube paths.

The audit includes a collision-only comparator, the best coordinate seam comparator, exact policy refinement on the full propagated grid, the \((44,3,3)\) control, threshold decisions, and any failed predictions. The threshold audit uses rational exponential bounds from the positive Taylor series and its geometric tail. An uncertified threshold records failure to supply that certificate.
