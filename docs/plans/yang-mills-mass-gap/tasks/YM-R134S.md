# YM-R134S. The native full tail and the centered source inequality

## Objective

Attach YM-R134L equation (12) to the actual finite matrix expressions for a finite list of sources. Derive both reflected error estimates with the same normalized eigenbasis and full nonleading weight at the native period. Build the existing YM-R48 `SourceRow` record for an arbitrary scalar gate \(q\), and specialize the limit to \(q=17d\) using the YM-R134L integer-growth result.

## Inputs

- Use a common positive transfer sampling for each fixed regulator, independent of the lengths used on that transverse box.
- The source data are ordinary chronological ratios of traces of sampled slab matrices, their adjoints and powers of that very transfer. Require joint convergence of means and the two pair shifts, and a finite upper bound on the real reflected fourth ratios for each ordered pair and shift, fixed before choosing the error. Keep the source width, native period, side room and reflection-distance requirements explicit.
- The sufficient seed is frequent along the same filter as the limiting data, with \(0<d\le1/18\). The native side is \(2n\). The scale \(m\) and \(n/m\) tend to infinity. The matrix dimension, spectral basis and quadrature choice may vary.
- Use the finite variance from YM-R42, the finite matrix identities and limits from YM-R43, R45, R46 and R48, and the YM-R134L normalized spectral margin. State the actual quantifiers in the final declarations.

## Predictions and decision rule

1. Expect the mean and compound errors squared to be bounded by \(\sum_{i\ne o} w_i^{2n}\) times the corresponding reflected ratio. A bound using only the largest nonleading eigenvalue fails the specified check.
2. Expect to choose one regulator and one sufficiently fine quadrature per error level by intersecting frequent seeds with eventual joint controls and the native tail bound. A selection depending on the source index, shift or coefficient vector fails the check.
3. For all coherent coefficient vectors \(c\), write \(A=\sum c_i\mu_i\) and \(H_s=\sum\overline{c_i}c_jG_{ijs}\). Expect
   \[
      \operatorname{Re}H_1-|A|^2\le (17d)^2(\operatorname{Re}H_0-|A|^2).
   \]
4. Require a fresh source replay in the pinned offline Lean 4.35 image with the standard three foundational axioms only. Record input checksums, exact statement boundaries and any remaining hypotheses. Seek independent review.

## Boundary

No lattice measurements are planned. Keep a generic source convergence and reflected moment hypothesis explicit. The full pinned `C.Makes` realization, field reconstruction, energy-band conversion, existence of a frequent seed and physical mass gap are outside this packet.

## Extension before attaching the Wilson transfer

The finite variance, row, limit and separation modules elaborated in the initial development run. Preserve the original calibration and also test the wider YM-R134L constants \(0<d\le1/17\), \(m\ge512\), \(q=(1699/100)d\). The prediction is the same centered inequality with \(q^2\), strictly less than one even at the endpoint.

For the canonical graph quadrature, seek to replace sample convergence by ordinary convergence of the exact closed Haar integrals with continuous slab pulses. Use widths \(aM\), reflection distance \(2(k-a)M\), shifts \(sM\) for \(s=0,2L\), and period \(PM=2n\). Check the remaining gap \((P-2(k+s+a))M\), the orientation of the reflected source, and that the common denominator is nonzero. A claim requiring separate quadratures for different sources or an assumed centered inequality fails this check. The identification with any specific continuum test family remains to be shown.

## Rational specialization before testing the constants

Write \(Z_m=Z(m,2m,2m,2m)\) and \(Z_{2m}=Z(2m,2m,2m,2m)\) at the same coupling. Check whether the frequent raw Wilson inequality \(50 Z_m^2\le53 Z_{2m}\) suffices for \(q=99/100\). The prediction is that \(\exp(99/1699)>53/50\) already follows from the cubic lower Taylor polynomial, and \(99/1699<1/17\). Require exact real arithmetic and a kernel proof of the implication through the centered inequality. Existence of the frequent raw bound remains a separate open hypothesis.
