# YM-R443. Exact electric input to the noncollapsed SU(2) thermal patch fit

## Result

The periodic \(2^3\) spatial \(SU(2)\) cube with one elementary xy patch removed has the following all-spin electric trace fractions and thermal gain coefficients at temporal \(t=2.3898\). These are directed decimal enclosures at cap K=8 from the full and exterior contractions and the positive relative trace tail.

| Period \(n\) | \(Z_{\rm ext}/Z_0\) | Coefficient of \(s^2\) in the one-time gain |
|---:|---|---|
| 2 | [0.55197846426037, 0.55197846887422] | [0.00909948960627, 0.00909948968234] |
| 4 | [0.98563874022354, 0.98563874022355] | [0.01630434270356, 0.01630434270357] |
| 6 | [0.99919158791409, 0.99919158791410] | [0.01652872734474, 0.01652872734475] |

The exact electric contraction used all center sectors. The gain is for the plaquette-vacuum tilt derived in the R443 source note. Its higher-order magnetic remainder is separate.

## Labels

**Reproduced** for the exact modular contractions and independent K=1 even-flow ranks. **Conjectured** under the program convention for the analytic response and its perturbative interval at nonzero s.

## Evidence

The GPU fused the horizontal square tensors of two distinct layers. The independent Opus CPU source used physical link lists and exact quaternion class quadrature. They agree on all 1,284 complete rows, or 10,272 twisted values, at K=4,6,8 and \(n=2,4,6\). Both read 642 prime cases. Independent even-flow enumeration also reproduced all sixteen period-zero rank counts at K=1 for the two geometries. Their untwisted sums are \(13,251,039\) on the original cube and \(156,102\) with the selected patch deleted. In the rank approximation every exterior sector is present, including every nontrivial winding sector.

Design 59874c5a, CUDA b912eadf, controls and input rule 8d3329f5, and independent CPU 3681ab31 were frozen before the pilot. The matched pilot comprises 192 modular twist values. Removing both members of each lower pair changes the pilot. The originally planned control omitting every lower seam sign did not discriminate because of upper doubled-link exchange symmetry and the cut parity. Both initial readers' ordinary tables were preserved. The design clarification b81dc39e records this equivalence and freezes a one-link seam omission before any such data. The one-link control preserves untwisted values and changes twisted ones. The desktop RTX 3060 full calculation took 0.75 seconds and the independent laptop CPU calculation 13.91 seconds. Both resources were released.

The algebra and tail transfer use the C2 reference at 4ac059ee. Its geometry symmetry shortcut was removed here. The retained trace was bounded separately on the two graphs and divided only after converting each geometry's electric scale, which is \(S^{20}\) for the exterior and \(S^{24}\) for the full cube. The positivity argument controls the untwisted all-spin trace, not each signed twist separately.


## Portability replay

The full frozen dataset was replayed without changing the physical graph, cap, periods or reader input. The independent ARM64 CPU reader finished in 7.52 seconds. The second CUDA device finished in 0.72 seconds. Both outputs are byte-identical to the original two complete streams. Each contains 1,284 rows and 111,454 bytes, with SHA-256
`1d52ff13371987609333c69c92145a18e9fb0112b2734afec03b03defeb296bd`.
The separate replay registrations are 9a3149b6 and 9a6bbe1b. These timings do not isolate an architecture effect because the machine configurations and the CUDA and CPU implementations differ.

## Not done / not checked

GAP: The finite trace ranges specify the first non-Abelian local fitting slope and gain. They do not certify the repeated trace of a spatially interacting compressed transfer, the physical seed, or a continuum mass gap.
