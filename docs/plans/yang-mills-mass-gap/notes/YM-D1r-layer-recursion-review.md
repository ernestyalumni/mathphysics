# YM-D1r — Independent review of Gaussian layer recursion

Reviewed commit: `316aabcc` (YM-D1). Verdict: **changes**. The Gaussian reduction, projection recursion and massive scalar theorem survive. The gauge numerical bound requires an upper enclosure, and the scalar theorem needs a boundary-condition qualification.

## 1. Lemma 1 and the layer recursion

I checked E1–E3, including the common Gaussian subspace, the four nested exterior projections and the translated-box sum. Conditional on the common Gaussian observables, subtract their orthogonal projections from the two linear spaces. The innovations have deterministic covariance. On their nonconstant Gaussian chaos the conditional expectation acts by tensor powers of the one-particle overlap. If its norm is r, the norm on chaos k is at most r^k, and the first chaos attains the supremum (or approaches it). Multiplication by functions of the common Gaussian observables preserves this bound. Finite-dimensional Gaussian cylinder functions are dense for the corresponding countably generated Gaussian sigma fields, so this proves the same statement after closure. A gauge-invariant restriction can decrease the supremum.

The four-projection argument of E2 gives the stated recursion: the end-layer correlation controls the error when replacing the larger window by either translated smaller window. Translation makes the two smaller sums equal. Iterating the resulting nonnegative differences gives the displayed Gamma_s bound. This applies to all square-integrable functions under the stated canonical correlation hypothesis.

I independently evaluated the three-window example at the end of E1. On the one-particle span of b,c, the projection onto the combined span is the identity, while the two smaller projections sum to the identity and the smaller common projections vanish. The layer ratio is 1/2. On the normalized symmetric tensor b tensor c + c tensor b, each of the three outer projections onto states with at least one particle in the window is the identity on that tensor. Only the combined inner window retains it. The retained fraction is 1/3 and the loss is 2/3, as in the note. A linear-only inequality therefore cannot establish the all-function layer bound.

## 2. Scalar theorem and a zero-mode counterexample

The tridiagonal inverse in E3 gives equal endpoint variances sinh(s theta)/sinh((s+1)theta) and cross covariance sinh(theta)/sinh((s+1)theta). Simultaneous transverse diagonalization proves the stated maximum. Since sinh(s theta) >= s sinh(theta) for positive integer s, the bound 1/s follows, including the theta=0 limit. The resulting products telescope to S_2(s')/S_2(s) in each direction.

The theorem should specify a well-defined ordinary Gaussian law with the local Dirichlet conditional precision used in the proof: positive mass on a torus, or a suitable infinite-volume or Dirichlet law. A massless periodic scalar field has a constant zero mode. If defined by imposing zero total field, the same conditional law does not follow.

Independent check: on a mean-zero massless ring, condition on the exterior of two adjacent sites. The two remaining fields have fixed sum. Their centered innovations are nonzero and negatives of one another, so the canonical correlation is 1. The claimed bound 1/2 for these innovations fails. This invalidates the particular proof of Theorem 3 for that prescription. It also requires care with a box that wraps or fills a periodic direction. No claim about the theorem under other infrared prescriptions is made here.

The finite-size effective power in E4 is a local slope bound for a cube at the displayed s. The scalar proof gives the rigorous product estimate. The fitted power near six in d=4 and the gauge comparison do not provide asymptotic exponents by themselves.

## 3. Status of the gauge numbers

E6 explicitly calls the numbers Lanczos lower bounds and states the conditional status of the result. That caveat must accompany the displayed delta <= 0.852, the result summary, and the Lemma 7 application. The direction of error matters. If a certified upper bound r_s is inserted in the recursion, (1-r_s)^2 and hence Gamma_s give lower bounds on the retained conditional variance. Inserting a lower estimate of r_s does the reverse. Convergence to eight digits is insufficient to exclude an unobserved mode. In floating-point arithmetic the lower bound itself also needs a numerical error qualification.

The four quoted retention factors multiply to about 0.1483 and would give the stated loss for the aligned class given conservative factors. The calculation is consistent. The uncomputed offset classes and the collar of one block remain open. The values 0.129 and 0.852 in the sharper Lemma 7 application both need certified upper bounds, and the single-plaquette tests cannot replace the latter.

An upper certificate for these small Gaussian pencils can be stated directly. On the common positive covariance quotient, let C_E be the covariance conditional on the common exterior and C_W the covariance conditional on the enlarged exterior. The maximum squared correlation is 1 minus the least generalized eigenvalue of (C_W,C_E). Proving C_W >= (1-r^2) C_E there, with rigorous enclosures of the covariances, proves r as an upper bound. An extremal Rayleigh quotient alone cannot supply this certificate.

## 4. Decision

Accept the conditional Gaussian Lemma 1 and the all-function recursion. Qualify Theorem 3 for the Gaussian law and fitting boxes. Mark the displayed gauge losses and averaged constants as estimates conditional on upper bounds that have not been supplied. I inspected the reported finite controls and proof but did not independently run the gauge solver. This review does not furnish a Wilson-law estimate.
