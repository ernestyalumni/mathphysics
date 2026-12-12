# YM-R270r | Local predictors at a growing radius

## Result

Three independent readings disagree about the lower bound in YM-R270. Expanding the second moments with the Ward identity resolves the objection in favor of the stated range. The two-sided power \(R^{-4}\) refers to a squared error with \(\ell\ge A R^8\). The lower bound holds against nonlinear predictors as well.

## Labels

**conjectured**. Review of fe983779 and check of the clarifications at 0a6c55a7. Uses the local action and one-face inputs of YM-R161b (1) and YM-R267 (2). The review is a paper calculation. The additional requested reading that returned no answer is excluded.

## Evidence

### 1. What is uniform

The action input in YM-R161b at c337e149 applies with \(T=t,\ b=m\) to the mean. YM-R267 at 3d4713bf supplies uniform moments at one face. The proof does not apply a fixed-list convergence theorem to a growing list. Each ordered path and its closing edge require at most \(O(\ell^2)\) elementary swaps. Apply Minkowski in a fixed moment after bounding each face by the one-face input. The commutator from the variation of a transport of length \(O(\ell)\) contributes at most \(C\ell/\sqrt t\) to the scaled derivative in a fixed moment. The multiplier in (4) covers it.

For a single face coordinate the truncated inverse has a counting first norm \(O(\ell)\). Its squared curl error is \(O(\ell^{-1})\). The Ward error in the curl square is \(O(\ell^{-4}\ell^2)\). The squared residuals are nonnegative, so summing over the 18 face-color components at a site against the action estimate and the projection rank nine bounds each of them separately by \(C/\ell\). For any pair of sites Cauchy now controls the residual covariance. Expanding against the two truncated curls gives (3). This is an entrywise result.

### 2. Main objection and its resolution

One reader replaces the mixed covariance by an error of order \(\ell^{-1}R^9\). That would indeed be too large. It comes from using the general entrywise estimate on a test with special form. Write \(H=\|h_B\|_1,\ U=\|u_B\|_1,\ J=\|du_B\|_1\). In the square of \(F(h_B)-F(du_B)\) only the first square uses (3). In both other terms one argument is a curl. The exact Haar integration by parts against \(W(u_B)\) gives the third line of (4), also for the choice of test \(du_B\) in its first argument. Thus the error in the expanded square is bounded by
\[
 C\big(\ell^{-1}H^2+\varepsilon HU+\varepsilon JU\big)
 \le C A^{-1}R^{-4}+C_K A^{-4}R^{-18}.
\]
Here \(\varepsilon=\ell^2/\sqrt t\le\ell^{-4}\), \(H\le CR^2\) and \(J+U\le C_K R^7\). The replacement of \(F(du_B)\) by \(W(u_B)\) costs \(C\varepsilon U\) in second norm. Neither calculation needs a second-norm bound for a growing matrix of nonlinear covariances. The mixed error would be too large if the identity for a curl were dropped.

The field varying the links has zero components on all observed links. It can depend on them through its frames. Acting on a function of just those links gives zero before integration by parts. The full divergence is included in the score. In particular \(Z\) is orthogonal to every square-integrable function of \(X_R\). The test \(Y\) needs measurability only on the full spatial slice. That is precisely what allows the marginal score to pair with it. Variation at the root costs at most \(C\varepsilon H\), including the transported faces. The second norm of the score divided by \(\sqrt t\) stays bounded by the six one-face estimates.

### 3. Extension and scale order

For the exterior bump the multiplier of the root pairing after rescaling tends to \(-2i|u|u_j\) up to orientation. The derivative of the inverse transform away from the support has strict sign by the heat integral and the one-sided bump. The time-zero trace of the four-dimensional extension is \(w=d_s^*\psi_R\), which is zero on the observed links. Its curl is the projection of the uncut spatial test. Cutting at \(B\) of order \(K R^3\) has error \(O(K^{-1}R^{-2})\) from the first weighted moment of the curl and the second norm of the potential. The weighted spatial tail of the test is no larger. Choose the bump first, then \(K\), then \(A\) large enough to preserve the root pairing after all losses. Squaring the dual estimate gives the lower bound. Increasing \(A\) once handles the finite exceptional radii by monotonicity in the observed set.

For the upper bound the two arms are independent conditional on the initial and opposite slices and have a common conditional mean by reflection. Subtracting the error of the single-slice predictor from the cross product leaves the conditional variance of that mean, which is nonnegative. In the curl projection the residual cost after a smooth spatial cutoff is at most half the product of the tail and its first-difference second norms, of orders \(R^{-3/2}\) and \(R^{-5/2}\). The nonlinear error \(O(\ell^{-1}\log^2(2+R))\) fits in the same upper bound.

The following hashes record the supplied mathematical packets and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R270 | Grok 4.7 | 3c9cbd3e239955dfeb07553232ab59407ba2285d4c8f3fc2ab4deade66438057 | 045055fd630e96d5e90ea1f12d9cdadc966eb85c4ab946b89a8e117eb2ad8fea |
| R270 | Kimi K3.1 Pro | 3c9cbd3e239955dfeb07553232ab59407ba2285d4c8f3fc2ab4deade66438057 | 61389784e6f61aad71558c6d2ba5d9dddc55db0e15d342c71f454733951971ac |
| R270 | Opus 5.5 | 3c9cbd3e239955dfeb07553232ab59407ba2285d4c8f3fc2ab4deade66438057 | 8c2445d72eb28b884e89df13285c837fb9254251f032c59f8d353d25624ea677 |

## Not done / not checked

GAP: at running coupling this window is at most of order \(t^{1/96}\). It gives no lower bound for a predictor on a macroscopic fraction of a slice. It does not exclude a ground-state shift, an integrated trial heat bound or a physical gap.

## Resume here

Try to replace the entrywise error in the first square by a bound on the divergence-free part of the test using the local Bianchi identity. This would need control of the boundary of a truncated primitive.
