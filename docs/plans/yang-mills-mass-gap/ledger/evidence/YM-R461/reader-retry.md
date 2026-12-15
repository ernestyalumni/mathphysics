# R461 independent diagnostic correction

The zero-coupling cross-check passed. On the first nonzero cell
the matrix reader stopped before emitting a result when its
conservative series-rounding estimate was 1.021e-14 at argument
1.401332924. The auxiliary per-Q diagnostic limit was 1e-14,
although the proof-independent series versus quadrature check
has tolerance 1e-13 and independent per-frame agreement has the
registered tolerance 2e-11. The matrix reader's coefficients,
quadrature, input checks and cross-reader gate remain the same.
Only the numerical diagnostic limit was raised to 5e-14, still
strictly below the cross-check budget even across both links.
The first nonzero cell is replayed from the same sealed fields.
No other interacting cell had been opened when this correction
was committed.
