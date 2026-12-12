# YM-R338r | Nonlinear midpoint shifts on a rectangle

## Result

Both readings support the area tail under the cited straight-strip input. The nonlinear error needs all contiguous subintervals of the transverse path.

## Labels

**conjectured**. Paper audit. Independent readings of YM-R338 at `22fd3a76`. The local follow-up at `36234062` was checked separately here. No measurement or formal replay.

## Evidence

A bounded Hessian and \(|h|\|f''\|<1\) give global inverses for the two opposite midpoint maps by contraction. Their square-root Jacobians implement unitaries, so the cyclic operator estimate keeps the unshifted factors outside the two marked endpoints. At a full transverse period one only uses conjugation covariance. The scalar lower bound is Jensen in the conditional Gaussian midpoint, with the product of determinants bounded using its squared Hilbert–Schmidt norm.

For \(A_i=(X_i+Y_i)/2,\ D_i=X_i-Y_i\), let \(C_I\) be the difference of the two ordered products on \(I\) and \(L_I\) the sum with one \(D\) and all other factors \(A\). Expand in the order of the insertions. A term with \(2k+1\) differences has coefficient \(2^{-2k}\) in \(C_I\). For \(k\ge1\) extract the penultimate and last difference, leaving an odd number on the prefix. This proves \(C_I-L_I=\frac14\sum_{j\in I} C_{I_{<j}}D_j L_{I_{>j}}\) with order intact. This check rules out swapping factors as in a scalar Taylor expansion.

The error estimate uses the straight-strip tail applied after exchanging axes for each contiguous subinterval, together with the Gaussian Taylor correction. The union charges are polynomial in the nonvacuous range of the estimate. Closing transports are kept when a side has full period.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R338 | Kimi K3.1 Pro | e57a57880291298a0cc2a8a6fa517865800ebd3de0454585941dd8c1b91f18ea | 2c614a1ec9ca3927936b355e1ac832e529111e683e9a6bccc9789773acea9ed3 |
| R338 | Opus 5.5 | e57a57880291298a0cc2a8a6fa517865800ebd3de0454585941dd8c1b91f18ea | 5603bc36cc1cabf7082f202c5d8ab27c8722cd73f37836e2c19006b19b1329cf |

## Not done / not checked

GAP: There is a polynomial prefactor in the probability bound. Its moment consequence alone loses a logarithm. Exterior conditionals, a fixed perimeter law and the physical scale remain open.

## Resume here

Check whether a whole family of bent paths can share the same two endpoint rotations, marking a single crossing first.
