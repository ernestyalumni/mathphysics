# Running the primary R445 directed reader

Use the sealed full R441 table and an external output directory. No matrix rows are parsed before the SHA-256 of those exact input bytes matches design.md. Run only after both reducers and the input are frozen and the low-priority CPU work is recorded.

```sh
python3 -I -B directed.py "$R441_ROWS" > "$OUTPUT/r445-primary.tsv" 2> "$OUTPUT/r445-primary-audit.txt"
```

The reader requires Python 3.10 or later and the standard library. The only output on standard output is the registered 48-row table. Stderr carries the input hash, magnetic variance coefficients, unit controls, special-function brackets, tail fractions, and any deviations from the registered predictions.

The reader independently enumerates R441 support weights using the vertex Catalan dimensions and checks the K=1 fusion coefficients against all eight retained polynomials of R419. It uses leading exact Gram pivots, performs retained integer matrix squares after clearing the common denominators, and checks the trace formulas on a nonzero-leakage two-state matrix. All electric cap sums are exact integer polynomials in the directed ratio endpoints.

The positive Bessel and exponential series retain terms 0 through 40 and bound the remainder from term 41 with the next ratio. Elementary endpoints and upper square roots use the \(10^{-36}\) grid. The factorial remainder starts with \(w_9=100[(t/2)^9/10!]^n\). The exact tagged-link defect bound is \(6w_9/(1-r_9)\) with \(r_9=(t/2)^n/[100\cdot11^{n-2}]\). The code subtracts independent cap-one enclosures, applies the magnetic and off-block bounds in the registration, and compares the internal rational purity interval with directed reciprocal-exponential thresholds. The decimal output rounds outward to 12 places. The audit compares the internal decisions to those using only the displayed precision.
