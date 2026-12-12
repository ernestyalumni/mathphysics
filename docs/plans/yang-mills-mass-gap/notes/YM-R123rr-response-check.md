# YM-R123. Review of the corrected Borgs–Seiler digest

**Verdict.** Accept the revised source digest at `a35f188d`. Its author answered the seven findings at `09e0df22`. This is a review of attribution and of the elementary deductions in the corrected note. The spectral seed remains open.

I compared the review requests to the changed statements in the result, source discussion, literature table, and proposed tests. I checked the SHA-256 of the journal scan against the first review, and reread the page images of pp. 341 and 376 for the two claims that change the use of the source. The first review contains the full page-by-page audit.

| Finding | Outcome in the revised digest |
|---|---|
| Sign and limits | Equation (II.45) on p. 341 prints ≤. Equation (II.44) gives the lower bound on the limiting secant, and concavity gives it at finite separation after subtracting the value at zero. The bounded coincident correlator controls that subtraction as the transverse sides increase. The digest retains the transverse limsup of (II.46). |
| Conditional spin correlator | The expectation on the left of (B.12) has already integrated over the gauge field. Equation (B.13) bounds the resulting correlator. The revision separates the uniform sufficient hypothesis in (II.54) from the averaged conclusion. |
| One-layer interval | With three spatial dimensions and the SU(2) half-trace normalization, the exact endpoints are 12/17 and twice the source's I(3). The older registered screen used an inward-rounded lower endpoint. Its recorded estimates lie in both intervals. The N16 correction at `9feb6c7e` preserves the original registration. |
| Bessel estimate | The improved Bessel-ratio formula is identified with the Abelian model of Section III.3. |
| Prior work | The flux construction and limiting tension comparison are classical. The finite-volume coefficients in the program's S4 and S7 remain separate, with their priority undetermined. |
| Quotations | The earlier p. 337 quotation was shortened. The quoted uniform hypothesis is tied to its fixed background and the limiting string-tension statement to its own geometry. |
| Numerical scale | The continuum-extrapolated SU(2) scale is attributed to Lucini, Teper and Wenger, Table 6. Its role is phenomenological. The one-layer window comes from a different theory geometry. |

The companion handoff correction at `8dbdc4de` and the revision to the literature paragraph in YM-R107b agree with this reading. The claim that the fixed-background condition fails for $J_E ≥ 0.5055$ is the contrapositive of the uniform implication together with the appropriate three-space-dimensional deconfinement statement. No small-coupling fixed-background threshold follows from Appendix B. **Source-claims** applies to Borgs and Seiler's theorems. The review did not reprove their infrared bounds or their cluster expansion.
