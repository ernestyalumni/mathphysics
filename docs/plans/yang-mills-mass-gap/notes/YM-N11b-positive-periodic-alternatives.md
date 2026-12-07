# Opposite four-time signs survive periodic covariance and boundedness

## Result

For both archived 24³×16 Wilson ensembles in YM-N11, there are two possible **bounded real periodic observation datasets** within the recorded zero-momentum rounding cells that produce opposite signs for the frozen primary statistic. Both reproduce the first moments and all nine stored lag matrices to their printed precision in every held-out bin. All centered Fourier blocks are strictly positive definite. The extrema of the original entrywise rounding box can be approached arbitrarily closely even after imposing these periodic covariance and bounded-observation constraints. The realizations describe possible measurement arrays; constructing link configurations with all the Wilson and smearing relations is a different constraint.

## Labels

**Reproduced** for the fraction-free positivity certificates, exact signed bounds and original stream hashes. **Conjectured** under the program convention for the general realization argument below. **Inconclusive** for the sign of the historical unrounded Wilson samples or of the underlying Wilson ensemble mean.

## Evidence

This is a retrospective follow-up to the frozen N11 primary. All six odd training streams and their two learned directions are retained as in N11. Only the six even held-out streams enter the perturbation. Their data comprise 484 complete bins at β=2.47 and 486 at β=2.52. Each has 100 measurements. For the four zero-momentum smear levels the writer stores symmetrized lags Cₜ for 0≤t≤8 and the four means m. See `Rust/lattice-gauge/examples/dispersion_scan.rs:8–22` and the `.10e` writer at line 158. The N11 hashes were checked again when reading the bin means.

The primary is vᵀ(C₁−4C₂+5C₃−2C₄)v/2. For every printed upper-triangle entry at a contributing lag, move to the endpoint of its rounding cell in the direction of the signed coefficient in this quadratic form, or move to the opposite endpoint. The two entries related by symmetry always move together. Other lags and the first-moment records are fixed at their centers. To avoid any tie in printing use a common factor 1−ε, ε>0, times the signed displacement. All matrices below are affine between the two endpoints for fixed means.

| β | Infimum of equal-stream sample mean | Supremum of equal-stream sample mean |
|---:|---:|---:|
| 2.47 | approximately −1.159×10⁻¹¹ | approximately +9.589×10⁻¹¹ |
| 2.52 | approximately −4.249×10⁻¹¹ | approximately +9.049×10⁻¹¹ |

The exact rational enclosures for each endpoint are in `checks.txt`. Here a frozen training component is the binary64 number printed in the original analysis receipt, decoded as an exact rational. Each bound weights the three held-out stream means equally. The endpoints are sharp for this stated data class because they are already the linear extrema over the larger rounding box, and the following construction reaches their interior limits.

### Positivity at every lag in every bin

Form a symmetric 64×64 block-circulant covariance matrix Γ with entry Cₖ(i,j)−mᵢmⱼ between coordinates (t,i) and (s,j), with k the shorter ring distance between t and s. Its nine distinct, real Fourier blocks are

    Sν = C₀ + (−1)^ν C₈ + 2 Σ_{t=1}^7 cos(πνt/8) Cₜ − 16·1[ν=0] m mᵀ.

We certified Sν>10⁻¹⁰I for both box endpoints in every bin, hence throughout the segment by convexity. The 17,460 four-by-four endpoint matrices were tested by strict leading principal minors using fraction-free integer elimination. Cosines are enclosed from the exact half-angle square roots, with error <4×10⁻²⁰ for each cosine. At each endpoint the normalized raw entries have magnitude at most one. An entry error of ≤56×10⁻²⁰ and spectral norm error ≤224×10⁻²⁰ are subtracted before the positivity test. Decimal bin sums and first moments use exact common-denominator arithmetic.

### Explicit existence of bounded observations

For a bin let B be a real square root factor of Γ, so BBᵀ=Γ. Construct a 100×64 real array Q from the first 32 positive integer frequencies on a 100-point circle, using both cosine and sine multiplied by √2. Its column means vanish, QᵀQ/100=I, and each row has squared length 64. At measurement a assign the 64 real observations Xₐ=m_repeated + B Qₐᵀ. Their mean at every time is m, and their covariance across measurements is Γ. Averaging the two orientations and the sixteen time origins gives the required stored Cₖ exactly. The componentwise deviation is at most 8√(C₀(i,i)−mᵢ²). The checker verifies in every bin that this is less than 1−|mᵢ|. Therefore each value lies strictly between −1 and 1, including the highly smeared near-unit means. The bound uses no independence assumption about rounding. Choosing an interior displacement sufficiently near either endpoint gives the corresponding sign and rounds to the original printed sums.

### Reproduction

Use the N11 `extract.rs` output and the twelve historical *-disp.tsv files with the hashes listed in its `decimal.txt`. With their names in the shell array INPUTS, run from `ledger/evidence/YM-N11b`:

~~~bash
python3 means.py ../YM-N11/decimal.txt "$OUT/means.tsv" "${INPUTS[@]}"
python3 covariance.py "$OUT/bins.tsv" "$OUT/means.tsv" ../YM-N11/holdout.txt
~~~

The independent floating Fourier scan in `float_check.py` uses ordinary cosines and symmetric eigenvalue decomposition at 99% of both displacements and at the midpoint. To run it, pass the paths to bins.tsv, means.tsv and the N11 holdout.txt, in that order. Its lowest observed eigenvalue exceeds 3.0×10⁻¹⁰ and it finds no failed bin. The exact proof uses the full displacement.

## Not done / not checked

These constructed arrays satisfy the boundedness, first-moment, symmetrized second-moment and finite time-circle constraints of the zero-momentum observables. They do not impose the nonlinear relations among the four APE smear levels, the full link configurations, or the nonzero-momentum and torelon measurements in the same files. Thus the result identifies precisely what these archived local statistics can distinguish. It gives no lower or upper bound on the true physical mass.
