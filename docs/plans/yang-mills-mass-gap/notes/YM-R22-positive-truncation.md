# Positive finite representation cutoff for the SU(2) short-side cost

**Conjectured SU(2) application, with reproduced exact sheet controls.** A positive polynomial approximation reduces the full Wilson trace seed to finite polynomial Haar integrals with a specified absolute error. At the six registered planning points, degrees 19 through 35 suffice for the representation-tail budget below. The outstanding problem is the cost and precision of contracting the resulting four-dimensional integral. [F03 threshold](YM-R21-wider-short-side-seed.md).

**Kernel-checked.** The offline Lean kernel checked the uniform relative Taylor lower approximation, the integrated product sandwich, the two-volume log error, and the sufficient finite cost test. The latter declaration takes the two partition sandwiches as explicit hypotheses. Neon supplied the product proof after compiler feedback, Kimi supplied the logarithm proof, and Codex supplied the series and tolerance proofs. The SU(2) representation cutoff and tensor-contraction interpretation below are paper arguments. [Lean source](../formal/YMFormal/WeightApproximation.lean).

## A pointwise approximation with volume accounting

Use the Wilson weight w(a)=exp[β(a−1)], where −1≤a=tr(U)/2≤1 and β≥0. Put x=β(1+a) and w_m=exp(−2β)Σⱼ₌₀ᵐ xʲ/j!. Then w_m/w is the probability that a Poisson variable of mean x is at most m. Its complement increases with x (differentiate the partial sum times exp(−x)). Set δ equal to that complement at 2β. For any 0≤x≤2β, termwise exponential tilting gives

    0 ≤ 1−w_m/w ≤ δ ≤ exp(2β)/2^(m+1).

Indeed Σⱼ≥ₘ₊₁ xʲ/j!≤2⁻⁽ᵐ⁺¹⁾Σⱼ≥₀(2x)ʲ/j!; divide by exp(x). If the tilting bound exceeds one, the exact Poisson tail can still be used. Relative error has one sign. For any periodic box with P faces, pointwise multiplication and positive integration give (1−δ)ᴾZ≤Z_m≤Z. The n×2n×2n×2n box has P=48n⁴ faces; the 2n cube has 2P. For κ=2log Z_short−log Z_cube the two positive log deficits enter with opposite signs, giving

    |κ−κ_m| ≤ −96n⁴ log(1−δ) ≤ 192n⁴δ                 (δ≤1/2).

For the last inequality integrate (1−u)⁻¹≤2 from 0 to δ. If δ≤1/(69120n⁴), the error is at most 1/360. In particular an upper enclosure κ_m≤7/360 certifies κ≤1/45. Conversely a lower enclosure κ_m>1/45+1/360 rules out this wide seed at that size. The rank needed for a specified truncation and the possible magnitude of the retained contribution are separate questions.

It suffices to take m+1≥[2β+log(69120n⁴)]/log 2. Thus the local degree grows at most logarithmically along β=O(log n). Using directed rational upper bounds for exp(2β) in the exact retained fraction improves that planning estimate. [Registered inputs](../ledger/evidence/YM-R22/design.md) · [Computed degrees](../ledger/evidence/YM-R22/sheet-controls.tsv).

## Finite exact problem

In SU(2), 1+a=χ₁+χ₂/2, where χ_d is the character of the d-dimensional irreducible. Tensor multiplication by the fundamental character couples dimensions d−1 and d+1, omitting the zero representation at d=1. All coefficients of (1+a)ʲ are nonnegative. The truncated convolution consequently has positive spectrum on its support and includes only d≤m+1. With E spatial links, the electric transfer rank is at most (Σ_{d≤m+1} d²)ᴱ, E=3(2n)³. Gauge projection and magnetic multiplication preserve this upper rank limit. At fixed $m$ this rank bound has a constant base raised to the spatial volume. For $m$ of order $\log n$, the displayed upper bound grows as $\exp(\Theta(n^3\log\log n))$. It supplies no lower bound on the work of a different contraction.

At rational β each box integral after removing exp(−2βP) is rational. In unit-quaternion coordinates the half-trace of a plaquette is a real polynomial multilinear in its four link occurrences, including the sign changes for inverse links. Each link occurs a total of six times across all plaquette words in four dimensions, counting repeated incidences on small tori. Hence its degree is at most 6m. A monomial with any odd coordinate integrates to zero on S³; for even powers 2a_i its unit-Haar moment is ∏ᵢ(1/2)_{a_i}/(2)_{Σa_i}, using rising factorials. This follows either from normalized four-dimensional standard Gaussians or direct spherical integration. The removed factors cancel between the short and doubled boxes. Thus exp(κ_m) is a positive rational ratio. Directed rational bounds on exp(7/360) suffice for a finite certificate. A practicable certified contraction at the intended physical volumes is open.

## Checks against solvable sheets

On a two-dimensional torus the exact partition function is the sum over d of the A-th powers of the convolution eigenvalues, with eigenvalue equal to the character coefficient divided by d. The controls expand the polynomial exactly, form the ratio at A=8 and 16 and compare it against independently enclosed Bessel series. The code checks both signed partition bounds and the cost bound in rational arithmetic before displaying logarithms. At β=4 the exact reference cost is about 0.06823924510, compared with 0.03407290535 at degree 7 and 0.06823924509 at degree 31. At β=12/5 the reference is 0.00701470923. The order-1 approximations substantially underestimate both costs. [Implementation](../ledger/evidence/YM-R22/check_polynomial.py) · [All controls](../ledger/evidence/YM-R22/sheet-controls.tsv) · [Two-dimensional character derivation](YM-R16-sheet-seed.md).
