# YM-N09e. The F6 inner free energy against the endpoint rectangle

## Result

On the nine signed twist nodes of the existing F6 matched replay at beta = 2.3467, the quadrature-free inner log ratio exceeds the rectangle formed from the two link-integrated endpoint means by 0.008785. The standard error is 0.004418 from the four replica groups and 0.006226 from contiguous batches. The corresponding plain-stack contrast is 0.006904 with errors 0.004263 and 0.006379. Each two-error interval includes zero. The endpoint contrasts have larger sampling errors than the dense-trapezoid contrasts. The link-integrated endpoint discrepancy is compatible with a change comparable to the 0.0047 statistical error of the full F6 log ratio. The rectangle covers the inner interval only.

## Labels

**Measured.** Both contrasts use the completed 36 F6 inner-interval chains and their original identities. **Reproduced.** Independent calculations of the point estimates and both errors agree to ten decimal places. The small error of the earlier matched dense-trapezoid contrast is specific to that quadrature rule.

## Evidence

Let a=0.125233408511, let L=log[Z(−a)/Z(a)] and set R=−beta a times the sum of the two endpoint means at −a and +a. The old matched estimator for L uses the plain per-update stack at the nine nodes and midpoint joining points. The two choices of endpoint observable give R_plain=−0.0138712030 and R_int=−0.0157514802. The archived value is L=−0.0069667155.

The first calculation passed the original complete gate again: 36 expected chain identities, 150,000 ordered single-update rows each, the matching original 100-update records, maximum reaggregation discrepancy 5.770e−12 and matching final plaquettes. The old output mode is preserved in the reducer of YM-N09d. Its new endpoint mode recomputes L and R after dropping the same observations from both. Replica errors drop index r simultaneously at every node (four groups). The batch calculation drops 6,000 consecutive draws within a single chain, preserves equal replica weights at its node and sums the 36 within-chain jackknife variances. It assumes dependence beyond one batch is small. The independent NumPy calculation reads the prevalidated fine files, computes every batch separately and independently reconstructs both jackknives.

Reproduce from the repository root, with MANIFEST replaced by the archived five-column YM-N09d manifest (signed-node index, replica index, seed, fine file, original file). Raw draws are private. See the complete numerical record in `docs/plans/yang-mills-mass-gap/ledger/evidence/YM-N09e/paired.tsv`.

```sh
plan=docs/plans/yang-mills-mass-gap
rustc --edition 2021 -O -Dwarnings "$plan/ledger/evidence/YM-N09d/inner_reweight.rs" -o /tmp/ym_n09e
/tmp/ym_n09e --check
/tmp/ym_n09e --endpoint MANIFEST
OPENBLAS_NUM_THREADS=1 python3 "$plan/ledger/evidence/YM-N09e/paired_check.py" MANIFEST
```

## Not done / not checked

The contrast was selected after publication of the N09c and N09d estimates. Only four independent replica indices are available; the batch-based standard errors are materially larger for the endpoint comparison. Neither contrast determines the error of the complete twelve-node Gauss–Legendre rule, or the contribution from the interval outside the inner nodes. The original F6 reading stands.
