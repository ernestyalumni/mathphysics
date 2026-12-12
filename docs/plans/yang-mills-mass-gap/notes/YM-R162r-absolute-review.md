# YM-R162r | Scope of the absolute cold comparison

## Result

Two independent paper readings support the calculation as amended, for periodic fundamental \(SU(2)\), all four lengths in \([b,2b]\), \(b\ge2\), \(t\ge b^{48}\) and \(t\) sufficiently large. This is a large positive cost with a positive leading slope. The physical trajectory lies outside the stated regime.

## Labels

**conjectured**. Mathematical review of YM-R162 (1)–(2). No two-sided numerical reduction, computer algebra, formalization or machine replay is asserted. The two readers received the first draft, not the revisions. The dispositions below are the investigator's own follow-up. No reliance on an unanswered third request.

## Evidence

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R162 | Kimi K3.1 Pro | 96e7ff29131f0e6bdfd78c625e2a43d7805b39d3fa29e57f28d47c0b287d187c | 995c40086fc673e69f5f73da88048cafbc2fef78bbaab431efeaa85540f43204 |
| R162 | Opus 5.5 | 96e7ff29131f0e6bdfd78c625e2a43d7805b39d3fa29e57f28d47c0b287d187c | 02abfd30d9a7aca6bc80a11cdce22bfb21734532a297fba32fd716f09c9dfc4b |

Opus requested six changes. Kimi found no fatal objection and asked for the quadratic cutoff comparison and the logarithmic absorption to be explicit. We checked the changes in the following order.

1. For the global angular estimate, the singular values of a unit matrix in the Frobenius norm have squared sum one. The squared distance to the **unit** rank-one manifold is \(2(1-\sigma_1)\), by the top singular vector formula. The intermediate estimate \(\sigma_1^2(1-\sigma_1^2)\ge\operatorname{dist}^2/3\) proposed in the Opus review fails for three equal singular values. Use \(1/6\), since \(1-\sigma_1^2\ge1-\sigma_1\) and \(\sigma_1^2\ge1/3\). The sum of the squares of all two-row minors dominates the left side. This suffices outside the tubular neighborhood.
2. For the powers of the box size, YM-R162 now gives the error ledger following (12). The last displayed cost there is bounded by a constant times \(t^{-1/48}(\log t)^{13/4}\), hence \(O(t^{-1/128})\). The estimate is relative to the indicated prefactor. The choice of 48 includes slack.
3. The sine comparison uses concavity only after reducing to nearest-end distances in \([0,\pi/2]\). The estimate is uniform on the specified cap. The zero mode is removed before estimating nonzero Fourier blocks.
4. The inverse and derivative estimates use the scaled product metric. The perturbation parameter is an unscaled maximum over links plus the constant-link change. The product with the inverse bound tends to zero. The comparison with the quadratic form follows using the lower eigenvalue bound on that form. This supplies both cutoff inclusions.
5. The open paths have coordinate-ordered steps and common prefixes. Moving the final step across an ordinary path costs order \(b\) swaps. Returning a wrapping loop to the origin may cost order \(b^2\). The estimate uses the latter bound where needed.
6. The independent one-link factors cancel exactly against matching site counts on the cover. The shape constant in the bracket is independent of the bare parameter. The coefficient at order \(1/\log t\) in the cost after removing the named leading terms is \(2\gamma_B-\gamma_C\). Its negative in the next term of the scaled slope follows by expanding the **inserted** integral. Differentiating an unknown remainder would not justify this step.

A further direct check on signs uses \(tK'_b=t\mathbb E_C S-2t\mathbb E_B S\). The terms proportional to the volume cancel. The constant from the doubled box is \(-3/2\), and subtracting twice the strip constant leaves \(+3/2\). The reciprocal terms give \(+1/\log t+O((\log t)^{-2})\).

## Not done / not checked

GAP: the relevant small-cost regime remains uncontrolled. These are adversarial readings of a paper argument. They supply no native bound along logarithmic tuning, no monotonicity beyond the stated cold window and no mass-gap conclusion.

## Resume here

Use this very cold estimate at a smaller **test** width with the target coupling unchanged. A transfer inequality would still have to state precisely how much is lost on increasing the width.
