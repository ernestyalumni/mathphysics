# YM-R523. Width-gate recovery before central comparisons

The first materialization at c6ebdab6 wrote both sets of raw directed
rows. Its comparator stopped at the registered \(2^{-160}\) width
gate, before comparing any cells or grading any predictions.

A diagnostics pass read interval lengths only. The Poisson reader
missed the second-coefficient width at \((\beta,n)=(128,2)\).
The ratio reader missed first- or second-coefficient widths on
some cells at \(\beta=32,64,128,256\). The controlling denominators
in both readers still had positive lower endpoints.

The original geometrical tails are valid but insufficient for this
requested precision. Increase the character cutoff from
\(\beta/2+64\) to \(\beta/2+128\) in both readers and the ratio
reader's \(x=2\beta\) Fourier normalization cutoff from
\(x/2+96\) to \(x/2+192\). The enlarged character range remains
inside the registered Poisson cutoff. Keep the same dyadic grids,
directed formulas, parameter cells, leading factors, prediction
thresholds, and comparison. Log the exact key in any future width
diagnostic. Retain the initial raw rows and width failure.

This recovery is fixed before either corrected reader is run.
