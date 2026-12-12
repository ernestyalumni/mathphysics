# YM-R284r | The scalar bridge, both divergences and the normalization cost

## Result

Both readers recover the full-field scalar construction for an invariant endpoint likelihood of finite entropy. It preserves the opposite prediction, with energy controlled by the entropy loss. Applying the lift to each member of a prior mixture need not preserve the original field law pointwise.

## Labels

**conjectured**. Paper audit. Independent mathematical readings at cfae436c. Clarifications of the representative, prior weighting and scope at d388e3f1. No measurement or formal replay.

## Evidence

### 1. Interpolation and normalization

The quadratic form of each Euclidean crossing after the indicated transport is exactly that in a free Gaussian transition between the two signal lists. Their lengths are fixed and the extra Gaussian normalization is constant. The negative arm has an isometric inversion of its time links. Compact endpoint lists and strictly positive Gaussian transition densities give well-defined forward and backward weights on each open interval.

For a bounded source potential, the evolution in the interpolation parameter uses a conditional expectation with bounded integrand and strictly positive weight. On every bounded ball of potentials the map is Lipschitz in essential supremum. The expectation is uniformly bounded by the original supremum, so the flow extends to the full interval. Differentiating the unnormalized mass gives zero because the time weight integrates to one. Pairing with any endpoint test gives zero as well by the split at each intermediate observation. This verifies both normalization and the prescribed endpoint. The restriction to a partial path introduces the remaining time weight \(a(u)\). This gives the logarithmic ratio \(R=a\ell_1\) and the potential \(V=\lambda R\).

### 2. Signs and regularity

In the forward logarithmic difference the potential enters with a minus sign. Subtracting the two current terms produces opposite signs for the score squares. Subtract the equations for the two means, multiply by \(\lambda^2\), and use \(2\lambda'=\lambda^2+\omega^2\). This yields (7), including the term \(-\omega^2\lambda D\). At the initial endpoint \(\lambda\) vanishes. At the other endpoint \(\lambda^2 a\) is bounded and the two terminal predictions agree. The bridge estimates establish continuity of the current means across the intervening integer levels. These checks are needed before integration of the identity. With the terminal likelihood represented by the exponential of the potential, the result is the **difference** of the input entropy and two divergences, exactly the bracket in (8).

On compact interior time intervals the continuous representative of the logarithmic ratio is legitimate. Spatial cutoff and smoothing justify the log calculation. The derivative estimates do not have to hold uniformly up to an endpoint. The projection step first truncates inside every interval and only then removes the truncation using bounded potentials and lower semicontinuity. Bounded source approximations converge in entropy for a general entropy-finite likelihood. Compactness of the square roots in second norm and lower semicontinuity of both divergences preserve the endpoint and energy inequality along a subsequence.

### 3. The full metric

The adjustment subtracts one half of the common infinitesimal rotation on a whole bridge. Separate time-dependent changes of the Gaussian path would need a different argument. The integrated squared signal tangent is bounded by four under the full link metric. The factor \(1/4\) from differentiating the square root cancels this cost. The remaining \(2t\omega^2\) in (9) is \(2\pi^2t/r^2\). Contracting the divergence to the actual field can only lower it. The log-Sobolev consequence uses \({\rm Ent}(F^2)\le2C\mathcal E(F)\), so its factor is \(4\pi^2Ct/(r^2+4\pi^2Ct)\).

The claim does not extend to arbitrary finite channels. For the identity channel with a form whose only zero-energy functions are constants, a nonconstant likelihood has zero endpoint entropy loss. A zero-energy lift with that endpoint is impossible. The Wilson proof uses more than an entropy drop.

### 4. Several likelihoods

The two chain rules in (10) charge both directions of the divergence between the mixture and the original field. The normalized spherical replacement in (11) has radial and angular Lipschitz bounds \(\pi/2\). It restores pointwise total probability. The energy is weighted by the **new** priors, and the bounded divergence has the original joint label law in the first argument. Neither bound fixes the endpoint after this replacement or controls the relative change of a rare prior. Gauge invariance gives product Haar on an edge forest, which does not determine a spatial slice with cycles.

The table records SHA-256 digests of the mathematical inputs and replies.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R284 | Kimi K3.1 Pro | 65723b80d38e6a97e30a80267ad905c35c20e9cfaf9582d3f5c0f8c8bbc4a7f8 | 3344c4e84bbf03228f057e4daff2dec71371c3d69d41036201417be2c91471ea |
| R284 | Opus 5.5 | 65723b80d38e6a97e30a80267ad905c35c20e9cfaf9582d3f5c0f8c8bbc4a7f8 | 12476bd1c24ed29a53d21fb2cc46ee0805378a5b145d17e20483bf5df1681863 |

## Not done / not checked

GAP: This argument supplies neither the simultaneous constraints at uniform cost nor a physical-size log-Sobolev coefficient. It proves no continuum gap or uniqueness.

## Resume here

Test a simultaneous probability lift for a binary source directly on the bridge. Verify normalization before projecting out the path.
