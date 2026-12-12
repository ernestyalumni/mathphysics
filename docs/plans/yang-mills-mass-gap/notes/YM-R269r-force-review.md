# YM-R269r | Trial energy, projected force and the bulk limit

## Result

The two-arm identity and the finite trial test of YM-R266 survive independent checks. The bulk limit in YM-R269 uses uniform moment bounds and the conditional independence of the arms. It controls an extensive term. The required absolute cost in the trial test can be much smaller. The order of magnitude of the unconditioned noise of a Gaussian mode does not carry over to the signed trial.

## Labels

**conjectured**. Paper review of YM-R266 at efbf2d57, updated at 70f6ec72, and YM-R269 at 0f81faae, updated at 35e884f7. The additional reading of 70f6ec72 checks the shifted comparison and the scalar normalization. The local inputs to YM-R269 retain the status recorded in YM-R267r.

## Evidence

### 1. Finite identities

Given the two opposite spatial slices \(X,Z\), the two Wilson arcs are conditionally independent with a common mean score \(g\) after reflection. The first derivative of a magnetic half weight has the factor \(1/2\) in each score. The conditional derivative of the initial marginal is \(2b\) in logarithmic coordinates. Expanding the reflected product and using Haar integration by parts gives
\[
 U_B=\mathbb E|g-B|^2
      =\Gamma+\mathbb E|b-B|^2,\qquad
 {\cal R}_B=U_B+\mathbb E|G^+-g|^2.
\]
The signed term is a quadratic form in the normalized transfer row, whose density operator has trace one and largest eigenvalue \(1/S_m\). The projection onto a unit trial ground function has weight at most that eigenvalue. This proves the sign and the use of the **second** invariant eigenvalue. Removing conditional noise by an interior divergence in (7) requires a mean-zero right side at each pair of endpoints. The compact connected fiber and smooth positive density give the inverse for a fixed box. No estimate on its spatial locality is part of the proof.

For a general equivariant trial vector field, the positive normalized ground function \(\phi\) is invariant by simplicity. Substituting \(B_*=\nabla\log\phi\) subtracts \(\nu_1\) from the scalar Schrödinger potential. Thus the shifted comparison is exactly
\[
 U_B-\nu_1\ \ge\ (\nu_2-\nu_1)(1-1/S_m),\qquad
 {\rm Err}(B_*)={\rm Err}(B)-\nu_1 .
\]
The shifted success condition uses \(U_B-\nu_1<(1-e^{-1/40})(\nu_2-\nu_1)\). Even for a local input field the positive ground function could be nonlocal. Applying the local predictor obstruction to the shifted quantity would require new information.

In (9) the lower variational estimate uses total overlap at most one with the first eigenfunction across an orthonormal list. Taking list length three gives a necessary \(O(t)\) bound on successful unshifted energy. At trial scale \(t/M\) one needs small cost compared to \(t/M\) instead. An upper bound on a trial gap is needed to infer that last scale as a necessary absolute bound. A lower bound makes a correspondingly small cost sufficient. For \({\rm Err}(B)/t\to\infty\), (9) gives \(\liminf U_B/\nu_2\ge1\) by taking any fixed list length first and then sending it to infinity. The separate obstruction using the raw noise applies without this premise. For example YM-R270 in its own window gives \({\rm Err}(B)/t\ge c V/R^4\) for a separate radius-\(R\) predictor at every spatial translate. The divergence follows from \(m\ge A R^8\) as \(m\to\infty\).

### 2. Scalar check

One suggested diagnostic treated a soft mode as having cost of order \(t\) even after subtracting the raw noise. For one real massive scalar mode put \(s=\sinh\omega\) and \(q=m\omega>0\). With the nonlocal trial in YM-R266, its energy is \(2ts/(e^q-1)\). Subtracting the half-score squared error gives
\[
 \frac{{\rm Err}_k}t
    =\frac{s}{2}(1-\tanh(q/2))^2\coth(q/2)
    =\frac{2s}{e^{2q}-1},\qquad
 \frac{\Gamma_k}t=\frac{s}{\sinh q}.
\]
At fixed \(q\) all three are of order \(t/m\) in absolute units. The raw conditional noise divided by \(t\) is instead \(e^{-\omega}(1-e^{-(m-2)\omega})/(1-e^{-m\omega})\), which tends to one. No unpinned massless zero mode was used.

### 3. Local limit in the Wilson law

The joint weak limit on fixed patches needs uniform integrability for the force products. The one-face moments and finite transport estimates supplied in YM-R267 give it, also for every fixed convolution radius. In the transverse spatial potential the equal-time covariance is \(P/\sigma\), the one-step regression multiplier is \(z\) and \(z-(1+\kappa/2)=-\sigma/2\). There are two transverse polarizations and three colors, giving \(6\sigma/4\) for the common product. The independent longitudinal component and the innovations of the two transverse components give \(3(1+2z)\) for the noise. Since \(\sigma+2z=2+\kappa\) and \(\int\kappa=6\), the sum with twice the common product integrates to 27.

The conditional mean on opposite slices cannot be obtained by simply passing a growing conditional expectation through a weak limit. The proof instead subtracts a fixed spatial convolution before taking the mirrored product. Its limit is the squared Fourier error in (7). The multiplier may be discontinuous at zero. Fourier second-norm convergence suffices because the face covariance has bounded norm. Send the truncation radius to infinity **after** taking the limit superior in \(t,m\). This controls \(\Gamma/(tV)\) even in the presence of unobserved global variables.

The hashes cover all five mathematical readings.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R266 | Kimi K3.1 Pro | 19bbdefeaa59c6817c0e03b97caa4c16aa387147806ecdf6a85a46c19d58b8a4 | 3d3fcc3709c7c086c43da23473c05017645a53dcc907ebe59754fcd05a26391f |
| R266 | Opus 5.5 | 19bbdefeaa59c6817c0e03b97caa4c16aa387147806ecdf6a85a46c19d58b8a4 | aa6eb5381dd6bf31a80cb5bd35f0bddbcf685517851c237f811b0f6818c6d34a |
| R266shift | Kimi K3.1 Pro | 9a2ec3b7017ce728ce3c6393ec936a02a4668159e962e1dddf025734cade86c8 | 1f961da9ee36a7893b6997cc480e50ace9a27f48efef20db41f49f8019bca65a |
| R269 | Kimi K3.1 Pro | 6d4f801b13739e5c4c8260f2d2a82510dd1e57cf65f6762709dfdbce9387043d | dce1b390d581bbba3b67ba4dfd722644b6b5124a39f2adc8fa2cc51839a3eb6e |
| R269 | Opus 5.5 | 6d4f801b13739e5c4c8260f2d2a82510dd1e57cf65f6762709dfdbce9387043d | 9c1e420dc70e5b497eea936d2e04ee06114e66aae8525231051453521b205726 |

## Not done / not checked

GAP: \(o(tV)\) can be much larger than \(t/M\). No spatial predictor with a useful invariant gap has been constructed in the Wilson law. These conditional tests and the scalar calculation do not imply a physical gap.

## Resume here

Check projected costs with the bulk noise removed exactly. A trial that leaves even a fixed fraction of the local error at each link must confront (9).
