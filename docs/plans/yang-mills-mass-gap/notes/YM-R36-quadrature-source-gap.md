# A full half-period ratio controls the finite quadrature vacuum

**Kernel-checked conditional comparison.** At each fixed regulator it suffices to approximate two full unmarked heat traces and the required source traces on the *same* positive finite transfer matrix. Its eigenvectors may depend on the quadrature, the bare coupling, the spatial volume and the cutoff. The argument passes centered scalar moments to their limits. There is no assumption that the finite vacuum vectors converge. [Registered design](../ledger/evidence/YM-R36/design.md) · [Seven formal declarations](../formal/YMFormal/QuadratureGap.lean).

## The scalar datum

Set m=2^j n, B=2m and Aⱼ=(44/45)^(2^j)/44. Under C44's rectangular trace hypotheses and its four initial costs ≤1/45, `seed_half_impurity` gives

    exp(κ(m)) − 1 ≤ 2 Aⱼ.

Here exp(κ(m)) is Z(m)²/Z(2m) for the same transverse cube of side 2m and the same coupling. The scalar estimate follows by iterating the already checked κ(2m)≤44κ(m)² and bounding the exponential remainder. In a fixed regulator, convergence of the common transfer quadrature for these two traces gives the finite-matrix impurity ≤3Aⱼ at all sufficiently accurate quadratures. One must establish which original rectangular partition is represented by each cyclic heat integral. No quadrature precision uniform in j is required.

Normalize the finite positive transfer by its largest eigenvalue and write its nonnegative excited ratios as rᵢ. Full purity gives ∑ rᵢᵐ ≤ 3Aⱼ. Each nonnegative term then satisfies (rᵢⁿ)^(2^j)≤(44/45)^(2^j), and ∑ rᵢᴮ≤(3Aⱼ)². Hence every excited eigenvalue to the original n-th power is at most **44/45** and the complete thermal weight vanishes with the dyadic exponent. A repeated leading eigenvalue is excluded by the same inequality. The case of a rank-one transfer is included. These are the statements of `quadrature_ratio_thermal` and `half_period_quad_margin`. At n times the mesh spacing equal to L the corresponding conditional physical rate is log(45/44)/L. This strengthens the rate log(2)/(32L) while retaining the same seed and its physical scaling requirements. [C44](YM-R21-wider-short-side-seed.md).

## Centering and the order of limits

For a finite linear combination of source kernels, let its column on the finite unit vacuum be c in the normalized heat eigenbasis, with ground coefficient c₀. At time 2n the column moment is ∑ rᵢ²ⁿ |cᵢ|², with r₀=1. At zero time it is ∑ |cᵢ|². Subtracting |c₀|² in both gives the centered inequality with factor (44/45)². This is `finite_column_centered`. Both the finite vacuum and c₀ may vary with the approximation.

Use the R24 same-period comparison on the one-source mean, the zero-time pair and the shifted pair. Their finite vacuum-to-periodic errors squared are bounded by the complete thermal weight u times the respective normalized reflected second moments. A common nonnegative majorant is their sum, or a finite weighted sum for a fixed combination of words. For a sum of errors one also uses the finite Cauchy–Schwarz inequality. The normalized periodic first and second moments must be approximated by the same finite matrices, with each inserted block divided by the leading eigenvalue to its actual width. Reflected complex kernels use the conjugate transpose and the second moment must insert the conjugate of the *whole* compound.

The inner limit is quadrature at one fixed finite regulator. Its accuracy threshold may depend on the regulator. Outside that limit is the construction's own mesh-then-volume filter. `nested_quadrature_limit` and `nested_thermal_zero` handle these two levels. `periodic_centered_from_controls` then passes the finite inequality to the limiting centered periodic one. The scalar assumptions in this declaration display precisely which moments and reflected controls must be supplied. R30 converts the resulting all-source inequality to exclusion of the selected Minkowski spectral band. [Thermal variance](YM-R24-same-period-vacuum.md) · [Selected spectral criterion](YM-R30-smooth-source-gap.md).

**Reproduced.** In 144 exact two- and three-state fixtures, 92 met the finite matrix margin and 52 exceeded it. The tests included a zero excited ratio, repeated positive excited eigenvalues, degenerate top eigenvalues, nonsymmetric complex sources and amplitudes increasing with dyadic level. All 432 same-period error comparisons and all 432 changes of leading-eigenvalue normalization passed. These controls test the finite algebra. [Exact program](../ledger/evidence/YM-R36/quadrature_controls.py) · [All spectral cases](../ledger/evidence/YM-R36/controls.txt).

**Conjectured application.** The actual four-dimensional bare trajectory still needs the complete seed at bounded physical scale. Applying this finite-matrix argument also requires matching the source tours, the half-period rectangular normalization and the source-limit hypotheses on the same selected Wilson family. Finite measured bands do not furnish the input ratio.
