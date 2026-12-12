# YM-R133r | Audit of the sphere estimate and the physical trace

## Verdict

The chordal estimate in YM-R136 passed two independent paper reviews. The full periodic Wilson bound in YM-R133 passed a different-family review with a requested clarification of the physical trace at time one. The request and its resolution are below. These are finite, analytic statements. They have no Lean certificate.

## Reviewed material

The source of the sphere estimate was unchanged between 797f32ab and 539e8c3a. Kimi K3.1 Pro read the sphere argument. Opus 5.5 read both notes at 539e8c3a and the normalization excerpts from YM-G02, YM-R96 and YM-R132. The following are the SHA-256 digests of the complete text responses. This note records the mathematical review and the author's dispositions.

- Kimi K3.1 Pro, `dd1203902bc6d427fbe7166d690295cc3f6143733a17302e346decd9491834e6`
- Opus 5.5, `6fd763a274cca976bfbc4a395b34170d55232559093f65f139eec9ad943527f7`

## Checks and corrections

1. Both readers rederived the two distinct marginal weights on the sphere and ball, the normal trace and zero divergence of the field, and the two integrations by parts. In dimension two the largest endpoint singularity after rescaling the numerator is an integrable \(z^{-1/2}\). The solver for the longitudinal field has boundary values \(1-m,1+m\) at \(1,-1\), respectively. Both readers checked the sign of the square completion and the longitudinal coefficient in (7). The sphere note now specifies strict association and continuity through the zero field.
2. The distance matters. Opus supplied the following negative check. At zero field on \(S^3\), let \(t=e\cdot x=\cos\phi\), and test with \(-\phi\). This is 1-Lipschitz for intrinsic distance. With density \((2/\pi)\sin^2\phi\), integration by parts gives covariance \(8/(9\pi)>1/4\) with \(t\). The intrinsic version with that constant would fail. The chordal result and its uses survive.
3. Opus checked four magnetic staples per link, both electric neighbors, the transposed influence matrix for a single refresh, the \(m=2\) boundary case and interpolation through the ball. For the supersolution the first layer receives the missing term \(2 k_t\), while the final layer may drop a nonnegative term. The bound is uniform in the interpolated right endpoint.
4. Opus correctly requested that the time-one argument also exhibit the projected trace. For the feature operator \(B\) and the orthogonal gauge projector \(P\), cyclicity gives
   \[
     \operatorname{Tr}(P B^*B)=\operatorname{Tr}(P B^*B P)
         =\|BP\|_{\mathrm{HS}}^2
         =\iint A(X,X^g)\,d\mu(X)\,dg.
   \]
   In the last equality expand the squared gauge-averaged feature and use simultaneous gauge invariance to combine the two Haar averages. The last integral is the time-one Wilson integral with all temporal links present. This observation is now in YM-R133. We also spell out the initial factor of two, identify which operator is used to bound the eigenvalue ratio, and identify the growing-box cost as the second expression in (2).
5. Opus checked the final substitution \(L=2m,\ \theta=7/2,\ \beta_s=\beta_t=1/4\) and the centered two-spin consequence. For that last consequence the positive continuous densities make the conditional expectation kernel compact and smoothing. For nonzero maximal correlation the maximizing singular functions are Lipschitz. Iterating the two conditional Lipschitz estimates is therefore legitimate.

## Scope of review

The referees did not check the external preprint citation. It documents overlap in dimension four and supplies no assumption in the proof of (1) or (2) of YM-R136. The improved fixed-background slab constant uses the comparison in YM-R132. It does not imply the full periodic criterion on that entire interval. The full periodic proof uses a separate comparison on the space of interior spatial links. Its bounded coupling interval excludes the physical weak-coupling limit.
