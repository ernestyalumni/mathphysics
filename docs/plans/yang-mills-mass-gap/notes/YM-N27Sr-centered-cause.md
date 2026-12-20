# YM-N27Sr — Cause of the G0 disagreement

## Result

**REVIEW changes stands.** I reproduced the S1 and S3 disagreement in the zero-momentum scalar channel by changing only the way the averages are rounded before vacuum subtraction. Dividing by the count tracks the producer, and multiplying by a rounded reciprocal tracks the second reader. The same high-precision generalized eigenvalue solver was used in both cases. The disagreement is already present in the inputs to the fit.

All 15 new supplement digests matched and the three paths chose the same delays. Against a direct decimal reference on the stored values, the producer missed the original relative energy tolerance of 1e−8 on 20 of 22 displayed selected entries and the second reader on 22 of 24. These counts include repeated fallback times. A common binary64 implementation could remove the disagreement between readers while preserving a common error.

## Labels

- **Reproduced.** Independent postprocessing of the published S1 and S3 scalar estimates from the new supplement streams, with the two binary64 controls and one decimal reference. This is a known-outcome diagnostic by Codex. The new numerical diagnostic still requires another model family to check it before reliance.
- **Inconclusive.** The exact error with respect to unrounded observations, any effect on the full model costs after correction, and the cause in the pooled S2 files. The original paired outputs, their decisions and the registered gate remain on record.

## Evidence

The paper audit is at `fcccb12a5`. Design `36332e9ff` and reader `3ff412d25` were committed before computation. The frozen files are in `ledger/evidence/YM-N27Sr/`. The public reference is `365c97ce9`, with these source checks.

- `Rust/lattice-gauge/examples/dispersion_scan.rs:184–186,221–232,310–337` writes class sums to ten places after the leading digit in scientific notation, with GB as the final record of each block.
- `Rust/lattice-gauge/examples/dispersion_fit.rs:171–187,341–365,371–418,546–556,781–800` sums into groups, divides totals, centers the scalar matrix and selects the latest usable time. The printed energy columns stop at time 4. Its source blob is `1c91c12b8724e5dc658b804eef614ffbcb8bc2ba`.
- `ledger/evidence/YM-N27/second/reduce_independent.rs:949–969,986–1052,1054–1130` computes a reciprocal first and then multiplies each total by that reciprocal. The reader blob is `1896e06984aec30d018dd64038cb55d9f423fbb0`.

### Reproduction

Use the directory containing the 15 supplement streams as `SUPPLEMENT`. From the plan directory in a checkout containing the evidence, the successful command is equivalent to

```sh
(ulimit -v 131072 && timeout 120 nice -n 19 python3 -B -u \
  ledger/evidence/YM-N27Sr/centered.py "$SUPPLEMENT" ledger/evidence/YM-N27/supplement)
```

The run finished with status 0 at 16:17:03 UTC on December 20. The summary SHA-256 was `37b07138b99b8340fe8af84d9704ec3ed13af0c43de15275763d88c54a5e12b7`. A prior coordination log formatting error stopped before the computation began. The corrected entry, CPU claim and release were recorded. There was no failed reader run.

The reader checks seed, coupling, geometry, sampling parameters, smearing levels, digest, G0 and E0 headers, record order, widths, and counts against the two S1 bin receipts. It uses complete blocks divided into eight equal groups per stream with remainders omitted. It reads only the 15 new-seed names from the registration. The test includes all groups for S1 and each machine subset for S3, with one S1 e run covering the repeated earlier delays.

For the full sample and each group deletion, let \(N\) be the measurement count, \(A_{ij}(t)\) the accumulated uncentered sum, and \(B_i\) the accumulated mean numerator. The centered matrix is

\[
 C_{ij}(t)=\frac{A_{ij}(t)}{N}-\frac{B_i}{N}\frac{B_j}{N}.
\]

The two binary64 controls use identical sums and differences and either divide each numerator by \(N\), or multiply each by \(\mathrm{fl}(1/N)\), before forming the product and subtracting in binary64. The third path uses 70-digit arithmetic from the archived decimal strings. All paths then use the **same** 70-digit solver. It bisects the upper positive-definite ray of \(x C(0)-C(1)\) for 145 steps and extracts the top vector from a cofactor column. It uses neither reducer's rotation stopping rule. The maximum infinity norm of the residual divided by the largest absolute entry of \(C(0)\), with vector infinity norm one, was \(1.04\times10^{-45}\). No one-level fallback occurred. The solver projects \(C(t)\) onto the top vector, takes the log ratio, recomputes the jackknife error and applies the original time rule.

### Results

The largest absolute discrepancy of the division control from the printed producer energy was 4.39e−11, within printing precision. The largest for the reciprocal control against the second energy was below 3.89e−16. For the jackknife standard errors the corresponding maxima were below 4.79e−11 and 3.34e−16. All 24 time choices matched in all paths. The two missing producer energies were S1 e and S3 e Mac at time 5.

| Case | Time | Decimal energy | Decimal jackknife error | Absolute spread of controls | Change from vector alone |
|---|---:|---:|---:|---:|---:|
| S1 d | 2 | 0.9138844595875282 | 0.0117568779 | 2.376e−9 | 5.369e−10 |
| S1 d | 3 | 0.9227230440183811 | 0.0277140897 | 2.160e−8 | 1.631e−9 |
| S1 e | 2 | 0.7876655934562857 | 0.0084716338 | 9.493e−8 | 9.285e−10 |
| S1 e | 3 | 0.7449062754598377 | 0.0216374972 | 1.434e−7 | 9.807e−10 |
| S1 e | 4 | 0.7168836696952720 | 0.0433950067 | 2.844e−7 | 7.628e−10 |
| S1 e | 5 | 0.7389870384830206 | 0.0877715109 | 9.316e−7 | 3.056e−9 |
| S3 e Mac | 4 | 0.6784677479122617 | 0.0515069431 | 4.396e−7 | 9.889e−10 |

The final column holds the projected-time matrices at the reciprocal path and switches only the vector. Thus at S1 e time 4 the discrepancy primarily enters the projected correlations themselves. The shifts are small compared with the reported sampling errors. The registered agreement requirement is much tighter. For example, S1 e time 4 has relative errors 1.23e−8 and 4.09e−7 against the decimal reference. Both exceed 1e−8. The unprinted producer time 5 is a control prediction only.

### Correction proposal

Keep the original files. In a separately registered corrected replay, represent each printed input as a scaled integer over common decimal denominator \(D\), with total integers \(a_{ij},b_i\). Form the exact centered numerator
\[
 N D a_{ij}(t)-b_i b_j
\]
before conversion to floating point. Its denominator is \(N^2 D^2\), common to all matrices within that sample. This removes the early loss of digits. Independently use high-precision decimal accumulation in the other reader. Compare every usable energy, including unprinted times, all selected times and the complete model outputs at the original tolerances. Use a separate receipt for any change in the registered conclusions.

## Not done / not checked

No original-production streams were opened. S2 mixes them with new streams, so the pooled case remains outside this replay. No sampler, new lattice measurement, released blind data or full correction of the estimator. The decimal path is a numerical reference for the serialized fields, with no certified interval for their pre-serialization values. The two original reducers were tested against their archived outputs, without rebuilding the original executables.

## Resume here

Obtain the independent-family check of the scalar diagnostic, then run the corrected full reductions against the frozen gates. Keep the earlier covariance and finite-regulator scope qualifications.
