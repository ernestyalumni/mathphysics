# YM-R279r | Rates and tails for the projected Wilson force

## Result

Both derivations recover the two coupling powers and the tail bounds at each fixed order. The directional estimate has an absolute subgaussian scale and a separate small variance. Its conditional form allows directions chosen from unvaried links only.

## Labels

**conjectured**. Paper audit. Independent readings at da1321bb. Changes at a4c5a097 checked against their recommendations. Inputs include the first action bound, the marked-cell comparison, the rotated force identities of YM-R267 and YM-R269, and the deterministic estimates of YM-R272. No measurement or formal replay.

## Evidence

### 1. Quadratic completion

In a rotated force component the generator on the original link is \(g_x^{-1}ag_x\). It is evaluated before the derivative. Terms from differentiating this field in the integration by parts and from changes of path must be retained. The resulting cross moment and score square identities are (5). Completing against \(BD^*W\) uses \(dD=\Pi\) and \(D^*d^*dD=\Pi\). This is precisely the place where the residual remains a positive square. After forming the difference of symmetric and antisymmetric traces, discarding only the latter residual square gives an upper bound. The error in each operator comparison is \(O(\ell^4/t)\), multiplied by the output dimension before division by the central count.

For the shorter comparison \(R_0=\ell^{p/(p+1)}\) balances the two filter terms. With \(\beta=4p/(p+1)\), the coupling exponent is \(\beta/(4+\beta)=p/(2p+1)\). For the improved comparison enlarge the box to side \(4\ell\). Comparing actual and projected six-face diagonals at sites of the original box controls the **sum** of residual variances by \(C(t^{-1/12}+\ell^{-1})\). Positivity then bounds each component. This is a statement about the specified central region, not arbitrary faces of the enlarged patch. The deterministic signed face sum of a link loop costs \(O(\ell+b_\ell\ell^2)\) in second moment and the accumulated squared swap error costs \(O(\ell^6/t)\). The normalization \(t^{-1/12}\) comes from the original first-action estimate.

For the fourth moment the needed marked-set bound uses all faces in the deterministic set. A one-face bound would not justify it. Integrating the uniform first-action estimate from \(t/2\) to \(t\) supplies \(Z(t/2)/Z(t)\le 2^{5mV}\). At most four charged cubes per face and the cell comparison give (15). In (17), on the good lines the endpoint value of the relevant transverse component of \(v\) is zero. The line sums and discrete differences cost \(C\ell^2\|w\|^2\), uniformly before optimizing over \(w\). On the complement Cauchy and the original higher moments give a factor \(C e^{-c\ell/2}\), which is \(O(b_\ell)\). Thus no logarithmic union allowance is needed in the final rate.

In (19) put \(\alpha=13/[12(4+\beta)]\). Then \(\alpha(4+\beta)=13/12\), \(\alpha(3+\beta)\le91/96\) and \(\alpha\le13/72<1/5\). Hence both coupling terms are at most a constant times \(\ell^{-\beta}\), including if \(m/16\) limits the side. The final coupling power is \(13p/[12(2p+1)]\). The argument keeps \(p\) fixed.

### 2. Tail scales

The second derivative cost is \(4\cdot4+2=18\) before division by two in Taylor's inequality. Haar translation gives (20). The reflection identity at fixed \(X,Z\) allows the passage to the two conditional means. A direction chosen from the unvaried spatial links is fixed in both conditional laws. An arbitrary function of the pair of slices need not be. Orbit averaging gives independent site rotations, yet the three outgoing color vectors at a site rotate together. This yields the factor \(q/3\) and leaves correlations of different orientations at the same site. Conditioning on the orbit leaves the squared scale \(T_u\) random.

For the bulk bound \(d_I=9V\) and \(L_0\le C_p+4\log m\). The ratio \(L_0/d_I\) stays bounded. The truncation in (24) therefore costs one small factor, not its \(j\)-th power. No concentration of invariant norms or small-scale subgaussian estimate follows.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R279 | Kimi K3.1 Pro | 754f00ac85091d081402f9ca7f685c1d48854f9e641b12a92c80304fc6cb8bed | 5b602a206ce289af2231f23b52f83c2000cd47aa45daeb1b2cf36b6a4ba6af54 |
| R279 | Opus 5.5 | 754f00ac85091d081402f9ca7f685c1d48854f9e641b12a92c80304fc6cb8bed | 2c9a6b03a3dadb9b9e9c96883575e0f95cbf42b83dd07ae4c478a1b9541a17f0 |

## Not done / not checked

GAP: The bound on physical meshes still decays only as an inverse power of a logarithm of the mesh parameter. It does not give the cost required by YM-R266, a pressure bound, or a physical mass gap.

## Resume here

Seek an estimate specific to the actual projected gradient at physical wavelengths. Keep the predictor error separate from the irreducible variation with the second slice.
