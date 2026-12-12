# YM-R134r | Independent checks of one-unit growth

## Result

Kimi K3.1 Pro and Opus 5.5 accepted the finite Wilson implication (1) of YM-R134. Kimi limited its verdict to the supplied statements. The first Opus review requested changes to the native-family section. A fresh Opus session then accepted the conditional consequence (2) after checking the added source definitions and requesting four editorial clarifications, now included.

## Labels

Independent paper review, edited and checked by the coordinator. Both (1) and the implication to (2) are accepted in their stated scope. No claim of a new Lean theorem or of a physical starting bound.

## Evidence

The first two reviews checked the author version at b984c594. The final one checked the amended version at 55b3cbe4. The reports were produced independently from the paper and supplied public source excerpts. Response SHA-256 digests in order are
`fdada30615006bcaf479dc3b3dbd6690492238d28e4ab56acc5b41a43f6ea71c`,
`2d854597fe3529c9e3bdf8f2dde433021f893a38beea6ed8c60578c604029fae`, and
`03a5aad913c92c03601c923f00ee8ffc0b2c0f142de86cdd8b5f22b3887434ed`.

### Finite derivations

- Both reviewers expanded the mixed identity. The positive error is at the **doubled** short side. Permuting the short direction with the still unexpanded transverse direction identifies precisely the undoubled calibration cost. This is why estimating just the mixed pressure at \(X_k\) would be insufficient.
- Kimi differentiated the two-level calibration and the short-axis sums, checked the nonnegative coefficients and the order of the comparison at fixed cost, and tested a spectrum with two remaining powers equal to \(1/100\). A degenerate top cannot occur inside the calibration cap. Opus also tried one residual level at \(1/34\). In that case the inverse calibration and the replacement of the sum of logarithm-weighted terms by its minimum logarithm are equalities. The losses in (5) and (9) still have to be paid.
- An exact check of the two tight margins is
\[
 (1033)^3\,1191<18\cdot68\cdot1024^3,\qquad
 \frac{138}{1000}+\frac{27\cdot257}{8\cdot256}
 =\frac{4513515}{1280000}<\frac{35263}{10000}<\log 34.
\]
The logarithm follows from the positive series and remainder in the author note. In particular the conclusion depends on the sign in the differential inequality for \(Y(v)/v\). An upper bound on \(-vP'(v)\) would not suffice.
- The trace limits occur at fixed transverse geometry and positive integer endpoints. Strict slack in the cap makes the finite checks applicable eventually. No real-length interpolation between different matrices and no convergence of individual eigenvectors is assumed.

### Native attachment

Opus checked the following changes against the actual source statements. R56 defines exactly the needed cost on positive sides. The sampled positive matrix at the **full** native side has the squared half-trace divided by the full trace tending to the desired ratio. Normalization by the positive top eigenvalue cancels. The tail in R43 sums the full powers outside one designated top index, exactly as needed in R46. The margin at time \(LM\) and the tail at time \(N\) are obtained from one sampled matrix. R48's row limit accepts the adjusted parameter \(q=17d\), and R30 uses its square in the centered inequality. The assembly requires a new version of the specialized row construction. Its geometry uses only eventual half-period integrality and period room once (12) is substituted. Frequency is on the returned order, with no exchange of the order of the two regulators.

The final edits spell out the axis-to-strip identification, distinguish the physical period from the spectral cost, display the strict sampled ratio, and separate period room from the seed. To inspect the excerpts from the plan directory use

```sh
sed -n '10,16p;32,44p' ledger/evidence/YM-R56/WilsonRecursion.lean
sed -n '151,156p' ledger/evidence/YM-R56/BoxRules.lean
sed -n '63,74p' ledger/evidence/YM-R37/Rectangular.lean
sed -n '11,15p' ledger/evidence/YM-R43/FiniteMargin.lean
sed -n '16,61p' ledger/evidence/YM-R43/WilsonMargin.lean
sed -n '25,32p;42,51p' ledger/evidence/YM-R46/NativeError.lean
sed -n '37,106p' ledger/evidence/YM-R48/SelectedRows.lean
sed -n '12,32p' ledger/evidence/YM-R48/Rows.lean
sed -n '15,26p' ledger/evidence/YM-R30/SmearedBand.lean
```

## Not done / not checked

The reviewers did not execute Lean. This review does not establish the cost along the original trajectory, the construction or nontriviality hypotheses, or a solution of the existence and mass-gap problem. The inequality remains useful even if the sufficient cost fails at some particular choices of coupling and size.
