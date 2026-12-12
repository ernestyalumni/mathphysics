# YM-R267r | Audit of the local curvature limit and prediction bound

## Result

Three independent readings support the local Gaussian limit and the obstruction for arbitrary fixed-neighborhood predictors, conditional on the first-action estimate and the one-face exponential moment comparison. The proof uses the joint law with all color components in a common frame. It would fail if the test in the last integration by parts depended on temporal links. The specified time-zero routing avoids that problem.

## Labels

**conjectured**. Paper checks of YM-R267 at 6a3fa30c, with the clarifications at bdacb990 checked against the reports. No measurements or formal replay. The reviews took the two quoted input estimates as given. They did not independently reprove the earlier action theorem.

## Evidence

### 1. Temperature interval and the field law

The objection that the moment estimate requires a lower temperature parameter than the cited interval is resolved by using YM-R161b (1) with \(T=t/2\). The period and \(T\) may grow independently, so the available uniform error on that interval tends to zero. With normalized probability Haar and \(W\) sites this gives \(\log Z(t/2)-\log Z(t)\le5W\log 2\). The one chosen face has at most four incident cells. The exponent in YM-R174 (1) is at most \(4/W\), giving \(2^{20}\). This also controls the tails in the change from imaginary part to the shortest logarithm.

At a reversed occurrence, the derivative of \(U^{-1}\) inserts the negative generator on the right. The change of transport in a face commutator is of first order in the face deviation. The coefficient divergence when the generating field depends on the varied link is bounded for each fixed path and is divided by \(\sqrt t\). These give the linear Ward identity after passage to a subsequence. It determines the Gaussian variables along finite curls, leaving open a possible orthogonal part. For each scalar coordinate its residual second moment is nonnegative by the projection identity. The orthogonal curl projection has trace three per color almost everywhere in frequency. The three-color sum of residual moments per site is \(2(9/2)-3\cdot3=0\), forcing each residual to vanish. This step uses the mean action at the original coupling. An averaged heat statement alone would not suffice.

### 2. Spatial measurement and conditional stability

The time-zero sector has inverse denominator \(\sqrt{\kappa(\kappa+4)}\) after temporal integration, with adjoint spatial curls on the two arguments. For an edge in direction \(i\), restrict the putative finite polynomial for the missing functional to a frequency line in direction \(j\ne i\). Its \(i\)-th component would have to agree with \(2|k_j|+O(|k_j|^3)\) near zero, incompatible with differentiability. Restriction to this null set is legitimate because the two functions agree continuously away from the origin. Linear factorization through the finite covariance image now gives the rescaled test, with strictly positive variance by its nonzero adjoint curl at the edge.

The two conditioning fields differ. Tree transports can be randomized independently by the site rotations fixing the root without changing any chord or the test. Thus only their conditional means of the test agree. Weak convergence of these means would not by itself control all predictors. Pulling back one scaled chord derivative costs \(O(t^{-1/2})\) as a vector field. With cutoffs on a fixed log chart this gives a bounded distributional derivative of each signed measure on each fixed ball, using the single-link action derivative in second norm. Test against translates, convolve, then send the radius of the ball to infinity after the smoothing scale goes to zero. This gives convergence of the conditional mean in first norm and hence by interpolation in second norm. The predictors themselves enter only after this estimate.

Spatial integration by parts uses a test measurable on the entire time-zero slice. The score has half the log derivative, so the limiting inner product is \(-1/2\). Removing the conditional mean of the test preserves this limit. The squared error constant is \(1/(4\sigma_R^2)\). The vector consequence follows by translating one edge and color with neighborhoods in translates of one fixed box, allowing half that constant for eventual bounds.

The table records the exact mathematical packets and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R267 | Grok 4.7 | 2e6d1ff2f90527b12758a95cf21de3c8d970485056f2097a06564611315eafca | 719c7fa8421220eb19af37da7052602f487067d1ae605d7aa2745a577411be18 |
| R267 | Kimi K3.1 Pro | 2e6d1ff2f90527b12758a95cf21de3c8d970485056f2097a06564611315eafca | cc65c647458bafc089cf7b51a9aa124c703ab7161c9094a939ed89dd78650d4d |
| R267 | Opus 5.5 | 2e6d1ff2f90527b12758a95cf21de3c8d970485056f2097a06564611315eafca | 7e6da3e588125de20de83c89309f6c071388a0f92a53420e49122915ddbedeb3 |

## Not done / not checked

GAP: no control uniform in a growing radius follows from the compactness argument. The local field limit involves fixed lattice distances. It gives no identification of the continuum theory, physical-scale correlations or a mass gap.

## Resume here

Compute the leading two-arm force by the spatial frequency integral. For growing radii try exact integration by parts on links outside the observed neighborhood, with a finite current approximating the spatial Fourier test.
