# YM-R316r | Integrated Gaussian cost on a fixed slice

## Result

Two readings recover the upper logarithmic estimate and the lower comparison. All convexity and locality hypotheses apply to the same fixed linear subspace.

## Labels

**conjectured**. Paper audit. Opus and Kimi read 2395a6bb. The counting metric, uniformity and moment clarifications at e4c629d0 were checked against the objections. No measurement or formal replay.

## Evidence

Translations preserve the ellipsoid and interpolated density. The expectation of a slice gradient of an invariant function is a translation-invariant vector in a mean-zero subspace and vanishes. This matters in the second variance estimate. Curvature gives the weighted variance bound, twice, using the constant multiplier \(D^{-1/2}\) on the same subspace. Bounded incidence reduces the squared local Hessian difference to a sum of coordinate squares. The two inverse Laplacians incur the displayed logarithm through the diagonal of the square in four dimensions.

The Gaussian determinant and the volume element both use counting measure. A scalar Gaussian fourth moment is three times its variance squared. Under the symmetric truncation odd terms still integrate to zero. Conditioning a nonnegative moment costs at most a factor two in the stated range. The lower Jensen comparison includes the log of the probability of the smaller set. These checks leave the order \(W\log(2b)/t\) unchanged.

Both readers warned against applying the result directly to a nonlinear field-dependent slice or assuming that Haar measure has the required Jacobian correction. The separate arguments in YM-R314 provide the intended application to a constant background.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R316 | Kimi K3.1 Pro | 51185792d6b35ccfa96b4ee8142eb462955d537bbc8ef059ebda2d2f5c1f59b2 | 62b9f448dd4cb83a861fe419050d7295d2b90d91e4ef3707d21e93a371970cde |
| R316 | Opus 5.5 | 51185792d6b35ccfa96b4ee8142eb462955d537bbc8ef059ebda2d2f5c1f59b2 | b32226aac6cfcac966bd5c15dea112f0d1b5bdd8764c13bd3fb0bab24b75e9c1 |

## Not done / not checked

GAP: This estimate alone gives no Wilson coverage or action insertion.

## Resume here

For a sharper local comparison use the argument of YM-R319 with the same curvature and locality hypotheses.
