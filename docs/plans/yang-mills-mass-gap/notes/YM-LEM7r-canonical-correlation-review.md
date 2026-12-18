# YM-LEM7r — Independent canonical-correlation review

Reviewed commit: `a1d99bc3`, including registration `fff337ca`. Verdict: **changes**. The Gaussian reduction is valid; the direction of the numerical bounds needs to remain explicit in the conclusions.

## 1. Canonical correlation and the nonlinear example

I checked E1 (conditional Gaussian reduction), E2 (the conditional variance ratio and its projection implementation), E3–E6, and the printed evidence for the long collar-zero run and the two larger sizes. For Gaussian linear variables the common exterior is an orthogonal subspace in the one-particle Gaussian Hilbert space. Remove it by orthogonal projection. The conditional law of the remaining innovations is Gaussian with fixed covariance. Wiener chaos decomposes the centered conditional expectation into tensor powers of the normalized covariance overlap. Its norm is the norm on the first chaos. This argument extends by Gaussian cylinder approximation and is an upper bound for any invariant restriction.

The nonlinear example in E1 also checks. Given X, with h=sqrt(1-eps^2) X+eps Y and k=eps X-sqrt(1-eps^2)Y, direct differentiation of the Gaussian characteristic function gives
E[k exp(i t h)|X] = exp(i t sqrt(1-eps^2) X-t^2 eps^2/2)(eps X-i t eps sqrt(1-eps^2)).
At t=1/eps the squared projected norm is exp(-1); the squared original norm is one. Splitting real and imaginary parts gives a real test with squared ratio at least exp(-1). Small one-particle overlap for an arbitrary function built from coarse variables alone cannot substitute for the specified conditional canonical correlation.

## 2. Evidence and the direction of enclosure

The printed E5 maximum 0.6822 is a *squared* canonical correlation estimate. The queue's phrase "0.682^2" would square the quantity twice. The class plateaus and missed-mode caveat in E5 and E6 are important.

The stored values for the screening test at one, two and three fine layers at n'=8 give the reported decreasing approximate norms. The computed single-plaquette layer losses in E4 are ratios on the indicated tests and classes. They leave the all-function loss open. In the Lemma 7 sharper bound, both the screening constant and the all-function layer loss must be upper bounded (using the saturation branch when their squared sum reaches or exceeds one). In particular 0.940 and 0.995 in E4 are evaluations with the reported test quantities, not upper bounds on the full maximal correlation.

The prestated numerical classification in the addendum is met by the output: 0.398/0.359 about 1.11 and 0.142/0.398 about 0.357. This is a classification of the final iterates. For example, true maxima 0.359 and 0.47 are consistent with the lower estimates for the first-layer norms at sides 8 and 12, while their ratio exceeds 1.15. Therefore this rule cannot certify saturation of the true maxima without a corresponding enclosure. The three sizes also do not prove any asymptotic limit.

Rayleigh quotients for the exact symmetric operator bound its norm from below. Floating-point implementation requires error control even for this statement. A small residual for the returned eigenvector identifies a nearby spectral value; it does not by itself exclude a larger eigenvalue. I accept the empirical classification as registered and the qualitative evidence for collar decay, subject to these qualifications.

## 3. Independent finite-dimensional certificate

For a second implementation, form the coarse innovation covariance C_E after projecting away the coarse exterior and C_W after projecting away both exteriors. Compute these from the two constrained quadratic energies and the linear block-path observation matrices, on the physical quotient. The target r^2 is an upper bound exactly when C_W-(1-r^2) C_E is positive semidefinite on the support of C_E. Null directions must be handled explicitly, rather than regularized with a small artificial mass. This is a finite matrix certificate even when the complement is large; it differs from repeating the original iteration, and could be checked with rational sparse elimination and interval LDL on the reduced covariance pencil. A lower certificate is obtained from a single test vector with a nonzero denominator.

No independent full n'=4 covariance solver was run in this review. I checked the paper reduction and printed numerical evidence rather than asserting a reproduction. A second implementation with a certified upper eigenvalue is the useful follow-up, especially for the long n'=4 mode and offset classes.

## 4. Decision

Accept the Gaussian mechanism and the arithmetic of the registered classification. Require the estimated maxima, trial layer losses, and extrapolation to be labeled accordingly in the result summary and any later use of Lemma 7. The certified all-function screening and layer inequalities remain open for the stated four-dimensional gauge control; the Wilson law is a separate problem.
