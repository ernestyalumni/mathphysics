# YM-R235r | Same-period transfer ratios and reverse screening

## Result

The transfer inequalities survive the infinite-spectrum and gauge checks. The reverse contraction in the control example applies to equilibrium information even when the forward channel nearly retains a rare external tilt.

## Labels

**conjectured**. Paper audit. The first three readings concern YM-R235 at cac15f95. The other two concern YM-R236 at f565d612. The clarifications at f743e8b2 and 25d620e7 were checked against the reports. No measurement or formal replay.

## Evidence

Positive spectral truncations of the normalized half-period kernel converge in Hilbert–Schmidt norm. Their pointwise squares therefore converge in the first norm. This is enough for bounded centered Gram tests. The two ordered mixed terms give the factor \(1/2\), and the diagonal variance terms are essential when the two normalized coordinates have little overlap. Using \(p_*=\sum q_i^2\le q_0\), and then \(p_*\le q_0^2+(1-q_0)^2\) when \(p_*\ge1/2\), yields the displayed smaller coefficient. The two-state example shows sharpness of the leading coefficient only.

Averaging the endpoint tests over independent site gauges preserves their pairing and reduces variance. The full-period invariant Poincaré estimate and the cost bound must hold on the indicated mesh. No exceptional-prefix input alone supplies the estimate for the empty prefix. Related remarks importing the charge estimates of YM-R196 still require those separate assumptions. Neither converse is obtained. In particular an improvement forcing every scaled excitation to diverge would itself need reconciliation with a nontrivial finite-energy limit.

For YM-R236 the prefix density at an arbitrary endpoint is bounded above by dropping only the last nonnegative interaction, retaining the preceding field cost. The good-increment contribution is within a factor \(\exp(O(n(1+J)n^{-4}))\) of the unsmoothed upper bound after averaging over increments. The bad contribution remains negligible after multiplication by \(3^n\). The all-low set supplies a lower density and hence a common part in each reverse kernel. Contraction of relative entropy follows by adjoining the common-part flag. Its quadratic limit bounds maximal correlation, which is symmetric even though entropy contraction is directional. The two independent shifted paths give the factor two and require the screen at negative age as well. The comparison uses exactly the displayed smoothing and locking law.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R235 | Grok 4.7 | a201fe51bda0865ee6b470b762527e6393dda591eee2024ee74eca2f4b83d2fd | b486a0f1f70a6349b62c3983e635c48ec8091aa787bd7bb6c34cf79095296c50 |
| R235 | Kimi K3.1 Pro | a201fe51bda0865ee6b470b762527e6393dda591eee2024ee74eca2f4b83d2fd | d2a438a1b7c074d0fba45f26c7a6557ca8f426b8387866b3685c80d02b6995f2 |
| R235 | Opus 5.5 | a201fe51bda0865ee6b470b762527e6393dda591eee2024ee74eca2f4b83d2fd | 32ff4490e77b70a64d373dec5823c037844acc68239e9d34b1233a4993d65e8d |
| R236 | Kimi K3.1 Pro | a04de22af6d12ded6c54c8f92d9ea045247b73ec9a97662d89fb78aed2f8b380 | 5844ebf1714c64a5039af4ff1555f21c5cd7e73eb35b050da6827e023f1538c4 |
| R236 | Opus 5.5 | a04de22af6d12ded6c54c8f92d9ea045247b73ec9a97662d89fb78aed2f8b380 | 2383dfd791620593887f8d81ac94b96e8d5315b0d9a0619c573e167d9b9569dd |

## Not done / not checked

GAP: No Wilson Poincaré input, nontrivial continuum excitation or small physical trace bound has been obtained. The directed examples are controls.

## Resume here

Keep the mesh, period and invariant class fixed when combining the two conditional bounds. Separate external tilts from stationary mutual information.
