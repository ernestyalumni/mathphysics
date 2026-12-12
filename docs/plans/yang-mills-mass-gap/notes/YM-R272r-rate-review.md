# YM-R272r | Review of the projected-force estimate on an open box

## Result

Both readers recover the powers in (1) of YM-R272 for every **fixed** positive integer \(p\). Both flag the same dependency in the shorter argument. The quantitative action input for (18) is supplied by YM-R161b (1). The principal argument for (1) uses the one-face moments and the two-arm identities without that extra quantitative step.

## Labels

**conjectured**. Paper review of bc0ed316 with clarifications at 47bd20b7. Uses the conventions of YM-R267, YM-R269 and the source of the quantitative fallback at 02d2c5ba. No measurement or formal replay.

## Evidence

### 1. Boundary, variation and trace norm

Extending a relative link field by zero has no curl on an exterior face. A face crossing the boundary can touch a tangential boundary link, whose value is zero. The relative curl is therefore a subspace of the restricted infinite curl projection where the compression acts as the identity. The relative right inverse has norm \(O(\ell)\) by the nonzero box frequency bound. Link components in the gradient kernel are excluded in constructing it. Relative boundary conditions belong to the variation, while the random field is drawn on the original periodic box.

The ordered tree rooted at a corner has the prefix property. A link rotation acting on the conjugating path contributes a commutator with its fixed color in the transported frame. Simultaneous conjugation makes the expectation of the transported face scalar in quaternion notation, killing this commutator in expectation. The direct insertions are sparse. For the remaining dense error, \(\|uv^*\|_1=\|u\|_2\|v\|_2\) before averaging is essential. Entrywise summation there would give a spurious volume factor. The \(O(\ell^4\ell/\sqrt t)\) bound in (5) times the inverse norm gives the claimed \(O(\ell^4\ell^2/\sqrt t)\).

### 2. Two different signs in the covariance comparison

Use nested interior regions, with \(p\) fixed and all difference stencils separated from the boundary. A closed, relatively coclosed field is componentwise harmonic there. The interior mean-value estimate and repeated energy bounds have constants depending on the derivative order. Applying the row evaluation estimate on the harmonic range to \(H^{1/2}\) gives \(H_{xx}\le C\ell^{-4}\) on central scalar coordinates. The high-pass spatial multiplier has a zero of order \(2p\) in its low-frequency factor. The cutoff estimate only requires weak derivatives through order \(2p\) for that product, with \(4p>3\).

In (16) the symmetric square has a plus sign, the antisymmetric square a minus sign. The **subtracted** term \(H\) can thus be bounded above in the difference by its antisymmetric square alone, at cost \(C\ell^4\ell^{-4}\). For the **added** term \(Q C_F Q\), drop the negative square and use \(d^*Q=0\). Only the spatial predictor acts on this component. Its harmonic and remainder contributions cost \(C_p\ell^4((R/\ell)^{4p}+\ell^4/t)\). A positive ordering of covariances alone cannot justify a cross trace. The unexpanded error in comparing forces is absorbed since \(\ell^2/\sqrt t\le1\). This gives (17).

With \(R=\ell^{p/(p+1)}\), both spatial errors are \(\ell^{-4p/(p+1)}\). Equate this with \(\ell^2/\sqrt t\) to obtain \(\ell=t^{(p+1)/(12p+4)}\). A smaller box of order \(m\) only increases the spatial error and reduces the nonlinear one. The powers in (1) follow with integer rounding for sufficiently large inputs.

### 3. The separate fallback

Set \(a=\min(m,\lfloor t^{1/12}\rfloor)\). A limit of \(9/2\) for mean action density after multiplication by \(t\) would only give \(O(1/a)+o(1)\) in this proof. The needed estimate \(t\mathbb ES/(mV)\le9/2+C/a\) follows from YM-R161b (1) with \(T=t,\ b=m\). At \(\ell=\lfloor a/4\rfloor\) use relative kernel dimension \((\ell-2)^4\) per color, because a curl-free relative field is the gradient of a potential constant on the connected boundary. This gives rank \(9\ell^4+O(\ell^3)\). Positivity of the two excess covariances now bounds their traces by \(O(\ell^3)\), since \(\ell^6/\sqrt t=O(1)\). With the squared Fourier tail \(O(\ell^{-2})\) this suffices for (18).

The hashes identify the independent mathematical readings.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R272 | Kimi K3.1 Pro | 58d4afcc6853504f1a6173dca93243370adc3e2b548e613f8d205050413fc6da | cfe810439dae9a4ded82e34c6e4813da52cc6d6f5989e869d4b795f3b9750594 |
| R272 | Opus 5.5 | 58d4afcc6853504f1a6173dca93243370adc3e2b548e613f8d205050413fc6da | f126faadfef347c472ec228502e586a644039ad5ef2f7a58d75af2842b1cc60d |

## Not done / not checked

GAP: no quantitative control uniform in \(p\) was established. The rate near \(t^{-1/3}\) for the normalized projected force still leaves a volume factor in the trial comparison. The proof does not estimate a Wilson mass in physical units.

## Resume here

Try a second-order Ward estimate on the exact transported scores, retaining the sign of the antisymmetric remainder. Linear perturbations of a local quaternion product may vanish in expectation by simultaneous conjugation.
