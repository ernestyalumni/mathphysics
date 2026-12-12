# YM-R246r | Mixed norms and projected gradients

## Result

The two orders of the norms in YM-R246 have different entropy costs. The stated order gives the sharp \(n\theta^{-p}\) product estimate at polynomial times. On the interacting exterior, YM-R248 retains quadratic energy for the stated family of projections. Both the soft information and conditional entropy estimates in its (3) are still separate inputs.

## Labels

**conjectured**. Paper review of a4ddc3ec and 9d04fe1b from three independent model families, with Codex checks of the objections and clarifications 5c8076f7 and 92453f31. No simulation, formal check or transfer of Gaussian independence to the Wilson law.

## Evidence

SHA-256 digests of the public mathematical inputs and individual reports follow.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R246 | Grok 4.7 | a76b39aafc38aa19df5f66afd09fcb62e71a6baacc91e1316e62739a8604823d | 8d6630662fdddcc0ed30b2e41beb4999f920286f9d7e017de1b4272ecf99452a |
| R246 | Kimi K3.1 Pro | a76b39aafc38aa19df5f66afd09fcb62e71a6baacc91e1316e62739a8604823d | 80791557a13d17921af2da70b9658772eb5cebcd0348f5f03cd17794edcaa08b |
| R248 | Kimi K3.1 Pro | 47481f9db62dbfbb9bd45c6055f5b17c9a02e00604287b2827d6bf8d5ea6dc9b | fa9aabc5f38a9959ca2a5b101358f396cf668c324b5c90288a694ae32f24a66e |
| R248 | Opus 5.5 | 47481f9db62dbfbb9bd45c6055f5b17c9a02e00604287b2827d6bf8d5ea6dc9b | 1cd1eebc378ae24c70c7d2f82f821426b76718892d7777b4500b6ae86ae5fafc |

### 1. Product bounds and the nonproduct example

For normalized \(f\ge0\), a compact Sobolev–Poincaré estimate at some exponent \(r>q\) gives \(\|f-1\|_r\lesssim\|df\|_q\) by comparing the scalar mean to \(\|f\|_q=1\). At small energy, \(q<2\) controls the quadratic zero of the scalar entropy integrand, and \(r>q\) its growth. For large energy, Jensen with probability \(f^q d\rho\) gives the logarithmic bound \(qr\log\|f\|_r/(r-q)\). These two cases justify the one-coordinate inequality used in the product argument. Tensorization acts on \(F_i^2\), and the power to differentiate is \(F_i^{2/q}\). Summing its \(q\)-th gradient powers uses \(\sum F_i^2=1\) **at each point**. Maximization of \(A x^q-\theta x^2\) gives \((p/(p+1))^p A^{p+1}\theta^{-p}/(p+1)\).

For the lower bound, every prior is exactly the integral of the squared amplitude, including the dummy label. The inactive amplitude contributes the term \(H^2|dH|^2/(1-H^2)\), so summing with active labels gives \(|dH|^2/(1-H^2)\) on the gate. The power \(\delta^{2/q}=\delta^{1+1/p}\) from the small support pays for differentiation of the payload. With \(\delta=(u/\theta)^p\), the relative gate error is at most a constant times \(u k(\theta/u)^{2p/(kd)}/(n-k)\). Taking \(kd>2p\alpha\) before the limit gives decay for \(\theta\le n^\alpha\). The construction allows exponentially many labels. It does not assert sharpness under a fixed label cap.

In the other order of norms the factor \(b^{n-1}\) comes from integrating the undifferentiated factors label by label. Strict \(L^q\) to \(L^2\) comparison gives \(b<1\). The two one-coordinate derivatives may have coincident supports, which is consistent with this argument. In the interacting example the marginal is Haar in either coordinate and the derivative of the binary response lies outside the two peaks. Relative mass \(O(\varepsilon)\) there gives the squared norm \(O(\varepsilon^{2/q})\) with unit coefficients. Even the correct order therefore needs an interacting entropy input.

### 2. The questioned normalization of the tilt

The Grok reading proposed a second oscillation factor from normalization. At fixed exterior and block average the likelihood over the other independent blocks, writing the result \(h_b(y)\). Oscillation already compares **any two** values,
\[
 e^{-\delta_b}h_b(y')\le h_b(y)\le e^{\delta_b}h_b(y').
\]
Integrating only \(y'\) with the original conditional block law gives the bound on \(h_b/g\) with the same exponent. An extra factor is unnecessary. For a unit variation at one link the unnormalized block score is bounded by \(tn_{be}\) directly from the affected plaquettes. A sum-of-squared-derivatives estimate for arbitrary variations can be weaker and puts no restriction on this single-link estimate. The score contribution is a difference of two averages of the **unnormalized** score and is bounded by \(tn_{be}(e^{\delta_b}-1)\). Summing gives the stated six. This confirms the Kimi reading. The quotient additionally uses the Haar factorization of YM-R245, since fixing a tree by itself would not verify the priors.

### 3. Uniformity of the projection and the entropy time

In YM-R248, for a unit vector of the deterministic range the weights sum to at most six and each is bounded by \(108\ell/n\). Expanding the product of the exponential chords needs joint moments only for distinct blocks. A \(1/4\)-net costs \(9^r\) and a factor two on the quadratic form. Conjugation by independent rotations of the link frames preserves every incidence matrix. This makes the exceptional event common to all those rotations even for field-dependent choices. The proof gives no such permission for arbitrary adaptive subspaces of a given rank. Small rank alone does not imply small leverage.

The two errors, after the factor \(n(1+t)^3\), vanish when \(\beta p>2\) and \(2\gamma+\beta<1\). At \(p=35/4\) these conditions give \(\gamma<27/70\). The constants in the moment bound may require extremely fine meshes. Only the actual optimizing families have the stated pointwise slope bound. The energy estimate is applied there, before replacing their entropy by any unrestricted exterior supremum.

The mixed energy part in (4) spends the remaining half of the quadratic charge. The defect is paid once by exact normalization. At stride \(j\) the exponent in \(b_j\) is \(2p-4\) after taking the power \(p+1\) and the powers of \(t\) cancel. With restart weights \(64^{-j}\) the terms are bounded by \(C4^{-j}\min(1,2^j/L)^{2p-4}\). Splitting at \(2^j=L\) gives \(O(L^{-2})\) for \(p>3\), including the final repeated stride. Both readings confirm these powers.

In the massless Gaussian test the variance of the longest nonconstant mode is of order \(m^2/t\) in the site metric. Its normalized binary channel yields the lower power \(3q-4=(2p-4)/(p+1)\). Keeping one cosine per specified wave number gives \(16^j\) independent amplitudes on fine meshes. The cross terms vanish because each channel's squared amplitudes sum to one. The test retains positive information already at the initial stride. It does not determine the Wilson information or its decay.

## Not done / not checked

GAP: The projected energy gives no coarse record and no bound on the distribution on a fiber of such a record. YM-R248 (3) and its weighted defects are unverified for the interacting exterior. No conclusion on a physical mass gap follows.

## Resume here

Seek a record for which one can estimate the derivative of the averaged response, including the conditional score. Check the width dependence in the true metric before using a product comparison.
