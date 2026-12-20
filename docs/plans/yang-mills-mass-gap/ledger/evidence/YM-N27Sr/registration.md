# N27Sr follow-up registration — G0 centered energy discrepancies

**Design, December 20, 2026.** Deterministic postprocessing after the published estimates and the discrepancy review at fcccb12a5. This is an explanatory check with known outcomes. No new sampler, no redefinition of agreement and no claim of blinded replication.

## Inputs and order

Use only the 15 new N27 supplement data files named in the supplement stream digest. Exclude the original production inputs even if stored alongside the supplement. Verify each digest, header, and number of complete bins against the S1 receipts. Check complete block widths and group as N26 §6 with eight groups in seed order per stream, dropping trailing bins. Use S1 d and e and S3 machine subsets. S2 also depends on original inputs and is out of scope. Use only the zero momentum glueball G0 and its means. Keep individual fields and raw data out of the repository. Validate selected rows against published S1 and S3 first and second tables.

## Computation and prediction

1. Independently recompute the largest root of the 4 by 4 symmetric definite pencil at delays 1 and 0 using at least 50 decimal digits, with a positivity test by elimination, followed by a null vector or inverse iteration. Check residuals. Project the correlators and take the effective log ratios out to time 5. Use the full and every delete-group sample, including the registered failure and 0.1 usability rules. Compute the central energies and jackknife errors. Use archived decimal inputs as written, without recovering their pre-serialization digits.
2. Control the arithmetic by using the **same** high-precision pencil solver on the two alternatives for the centered matrices. Both sum groups and totals left-to-right in binary64 and subtract the omitted group. One normalizes by direct division, the other multiplies by the rounded reciprocal. Both subtract the product of normalized means in binary64. Hold group ordering fixed. If either path misses, report that before investigating other causes. Where useful also vary only the time 0 and 1 pencil versus the projected time matrices to locate the dominant sensitivity.
3. Prediction — subtracting the product of means amplifies the normalization difference and each path matches its corresponding published selected full energy within absolute 1e-9, with the same selected delays. Report maximum error for each path and matches or failures. Hold the solver fixed to distinguish this explanation from a fit stopping effect. The high-precision reference may differ from both because it also changes the sums.
4. Keep the **original relative 1e-8 energy criterion** on both the paper pair and comparisons with the decimal reference. Count displayed selected energies separately from missing ones. The diagnostic 1e-9 absolute reproduction check cannot waive the original criterion. No claim about unseen higher-precision observations, unexamined classes, or cost bounds.

## Resources and status

Freeze the independent source before reading streams. Use one nice-19 desktop CPU, bounded address space, fresh monitor and coordination claim, no GPU. A file, schema or solve failure is reported before repair. This diagnostic remains subject to independent model-family review before reliance.
