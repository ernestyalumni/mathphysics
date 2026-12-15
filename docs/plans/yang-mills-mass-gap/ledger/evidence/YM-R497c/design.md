# YM-R497c. Linkwise control replay on sealed Wilson fields

Use the same five R491 cells, all four chains and the same
Gaussian covariance, polynomial coefficients and normalized
response as in R497a. This is a secondary, prospectively
registered comparison after the product-cutoff result
\(\texttt{594f71a3}\). No new fields or fitted parameters.

Replace the product \(\chi\) by the per-link quintic
\(\chi_e\) with the same thresholds 1.5 and 2.5.
If \(F=G\nabla f\), use \(V_e=\chi_e F_e\). In the scaled
logarithm variables the divergence is
\(\sum_e [\chi_e\operatorname{div}_e F_e+
\nabla_{x_e}\chi_e\cdot F_e]\). Differentiate the full
Wilson action and Haar density along \(V\). This follows
the exact integration by parts of R497b. The fixed-support
variance theorem has separate hypotheses, and the response
here uses the registered alternating source over the box.

Use all 20,480 ordered records, the Gaussian constants and
the same sign controls at \(d=2,4\). Commit both audit sources
and the exact hashes before replay. Compare all baseline
values to the sealed baseline. On the same 160 frames use
the independent Pauli matrix reader, reconstructing weights
and weighted directions from the raw logs and the uncut
directions. Compare the Wilson term, Haar term, cutoff
derivative and the sum of weighted local divergence
contributions to absolute \(2\cdot10^{-8}\), including
reconstruction of the total Stein term. The supplied local
divergences are primary data in the independent check.
Record the mean, variance, block lengths 16, 32, 64 and 128,
and half-mean comparison for the baseline, product and
linkwise estimators. Retain every failed prediction.

At \(d=4,\beta=8\), predict that the linkwise per-draw
variance is at most 1.7343 times baseline. This tests
improvement against the previous product-cutoff result.
A separate stretch target is a ratio below 1. At
\(d=4,\beta=128\), predict ratio at most 0.10 and half-mean
difference at most 0.20. This protects the high-beta
success of the product rule without imposing equality
on samples in the cutoff region. The predictions concern
the replay and are not stationarity diagnostics with
confidence coverage.

Use no GPU during the replay. Claim one niced desktop
core and one niced Mac CPU for a local independent check.
