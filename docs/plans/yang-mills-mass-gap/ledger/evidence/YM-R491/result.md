# R491 sampled Wilson fiber response

The desktop and laptop RTX acquisitions completed seven
registered cells. The quaternion reader on the desktop
and the independently derived Grok complex-matrix reader
on the Mac agree on 28,672 frames. Their largest
disagreement was 6.60e-12. Both zero-coupling cells pass
the Haar predictions, with exactly zero response.
The separately exact character references in dimension
two pass their registered margins.

| Dimension | Beta | Full trajectory mean | Reference | Absolute half difference |
|---:|---:|---:|---:|---:|
| 2 | 8 | -1.75073 | -1.62911 finite disk | .02988 |
| 2 | 32 | -1.66971 | -1.62619 finite disk | .03554 |
| 4 | 8 | -1.60440 | | .80663 |
| 4 | 32 | -1.81680 | | 1.51708 |
| 4 | 128 | -1.84608 | -1.82654 one loop | 1.53013 |

The four-dimensional beta-128 whole-trajectory prediction
passes. Its half difference of 1.53 fails the .30 gate.
The tangent mean 18.80987 and the score-square mean
20.65595 are large compared with their difference.
Consequently the close full average at beta 128 provides
no calibrated uncertainty or finite-beta Hessian bound.
The raw per-chain and block diagnostics are in the seven
companion aggregate reports. The native CUDA updater was
unchanged and only the lists of allowed free links were
filtered. This is the conditioned flat Wilson fiber at
fine side four.

R497 registers a separate study of an exactly centered
Wilson Stein control for these existing fields. Its
purpose is to measure the response with smaller
single-draw variance while preserving its Gibbs mean.
