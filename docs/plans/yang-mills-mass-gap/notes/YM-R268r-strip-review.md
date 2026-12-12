# YM-R268r | Spatial strip and compressed heat

## Result

Four independent readings support the spatial strip restart and the one-level heat test. Both use the actual marginal with the two exterior kernels. The comparisons are sufficient for a trace hit if the proposed estimate holds simultaneously for every required step. They give no estimate of that size for Wilson fields.

## Labels

**conjectured**. The mathematical inputs were YM-R268 at ad2ba998 and YM-R271 at 630e61f7. Editorial and scope revisions at a2d9e8e7 and 9a2c4f5f checked against the reports. Paper audit only.

## Evidence

### 1. Two projected endpoints

A product of two unprojected one-step kernels would generally give the wrong marginal. The two projected exterior powers are positive integer powers. At their attachments the site averages absorb the independent choices of temporal frames. Integrating the interior kernels into these powers uses the composition identity with at least one projected factor. This is why the common larger strip gives the smaller law. No temporal derivatives enter the strip form. In particular it cannot be identified with the form on the unmodified four-dimensional field. At the merged level the product strip coordinates become singular.

For arbitrary input the projected relative entropy increments in the two directions are bounded by the full conditional chain increments by convexity. Their sum gives \(2J\le2D-D_0-D_d\). Under the reference law, the Gaussian cancels the crossing. Conditioning further on the other endpoint cannot change the corresponding reference posterior mean. Integrating each mismatch term with respect to log amplitude uses one of the two increments. Squaring the sum therefore costs at most \(4J\). A Markov assumption on the competing tilt here would have left a gap in the subsequent optimization.

The optimizer linearizes against its own output log likelihoods. Strict convexity of input divergence and the finite-dimensional multiplier construction identify that optimizer with the smooth positive normalized Gibbs family. Subtracting the pointwise posterior mean in the gradient only decreases its mean square. In YM-R268 (6) the \(D\) appearing in bounds on the optimum is the optimum's mean divergence. For the last line, \(P-qD=S+J/d-qD\le S-(q-1/d)J\). The strict condition \(qd>1\) gives a positive heat time. At the balanced weights the positive minimizing vector is an eigenvector of the nonnegative matrix of edge costs, so the Rayleigh bound is sharp for this matrix argument. Truncating the weights and passing from smaller times uses the convex, finite profile at positive time.

### 2. One observed level

On each fiber the row integral of the positive symmetric heat kernel is the Schur weight. After integration over the observation using the normalized observed density, congruence gives \(P_\theta\preceq M_{W/g}\). The logarithm preserves order on adding a positive scalar to both sides. Its spectral expectation in \(\sqrt h\) has a finite limit by the energy hypothesis on the invariant subspace. The term still charged is \(\int h\log W\), which becomes \(\int\log W\) **only after** averaging with pointwise mean one. Jensen gives the more convenient log of the compressed diagonal. The latter is nonincreasing because the diagonal is a squared norm after running half the heat. Neither pointwise monotonicity of the row integral nor a semigroup law on the observed level is needed.

For the noisy variant use the conditional reference law given each output and equivariant versions almost everywhere. A common bound independent of the partition and priors is essential when refining the initial label. In the Gaussian check the constant spatial mode contributes a log singularity at small scaled time. Positive mass and the stated volume factor absorb that singularity. No such Gaussian comparison is established for the Wilson strip.

### 3. Time list

With \(N=2^J\) the last distance starting at one is at most
\(1+m/8+m(1-1/N)/4\le3m/8\) for \(m\ge16N\). For \(qd\ge2\) the last time of YM-R268 (1) is at least \(q^3d^2/(4t)\). One can reduce the time in the variational supremum, then apply YM-R271 (1). The extra terms of (6) use \(N\) distinct starts on the shortest scale. The majorant series has ratio \(8q<1\), while \(tVq^N\to0\) at each fixed multiplier on the stated trajectory. The limiting choice is a large fixed multiplier followed by arbitrarily fine meshes on that multiplier's sequence. The existence of such a sequence is an input.

The table gives public packet and return SHA-256 digests.

| Reading | Family | Public packet SHA-256 | Reply SHA-256 |
|---|---|---|---|
| R268 | Kimi K3.1 Pro | bd67ba2c9ff2cc141c51f8e4f8c5ec16750f89d2d9deb7aedd710ca4156e852f | ac68914510409cec9c1b585b1cd8e33fbbdb15228bbc2aefe5801d876bd0baeb |
| R268 | Opus 5.5 | bd67ba2c9ff2cc141c51f8e4f8c5ec16750f89d2d9deb7aedd710ca4156e852f | 688c151fd2ab7bc71285361ffd6c9f1fef6862f9abe17865c5df1fd8c1ede213 |
| R271 | Kimi K3.1 Pro | 34dab576957d4601ed0da49b37dd6ed253e16e85d7cff47d2eeb14d7329cc0f8 | 1f6712da8c7e0df7458b632914b2582798c7ea5a34bebcd1cef3f584a4900a1f |
| R271 | Opus 5.5 | 34dab576957d4601ed0da49b37dd6ed253e16e85d7cff47d2eeb14d7329cc0f8 | c916962bac2dcfde0853bfee26b83c3ff0f90c948c67ea71765f8396a552fa9d |

## Not done / not checked

GAP: no Wilson estimate of the form YM-R271 (7), comparison of strip and ring heat kernels, proof of the physical trace hit, or continuum mass gap.

## Resume here

Test the same compressed-return inequality directly on the invariant heat of the full unmodified ring. Retain both endpoint identifications in the derivatives.
