# Original Wilson source moments as normalized finite matrix traces

**Kernel-checked at the pinned construction.** The original finite-volume Wilson law, with its normalized Haar measure and original inverse coupling parameter β, admits one common finite matrix approximation for the smeared one-point function, a shifted two-source function and a reflected four-source control. At each fixed regulator the approximation converges as the spatial slice quadrature is refined. Each insertion may be complex and may depend on the cutoff. [Fifty-declaration replay](../ledger/evidence/YM-R35/verify.py) · [Declaration receipt](../ledger/evidence/YM-R35/lean-audit.txt).

Let K be the matrix obtained by sampling the original one-step Wilson heat kernel, and let A and B be the matrices obtained by sampling two original source kernels. Each matrix entry carries the square root of the Haar-cell mass at each end. All matrices in a calculation use the same tags and cell masses. N is the full period in lattice steps. The three expressions below are divided by the sampled trace tr(Kᴺ), which converges to the finite Wilson partition along the pinned quadrature sequence. Exponents are in native lattice steps.

| Source moment | Unnormalized numerator |
|---|---|
| One word occupying d steps | tr(A Kᴺ⁻ᵈ) |
| Two words, near ends separated by t | tr(A* Kᵗ B Kʰ), with h=N−d_A−t−d_B |
| Shifted pair reflected against itself | tr(B* Kᵗ A Kʳ A* Kᵗ B Kʰ) |

In the last row the first word occupies [k−d_A,k] and the second [k+t,k+t+d_B]. Their reflected copies fill the other side of the site seam. The gaps are r=2(k−d_A) and h=N−2(k+t+d_B). For t=0 the source supports can still have an internal margin relative to their near ends. The finite matrix represents each elementary insertion separately. This preserves the order of multiplication when intermediate links are integrated and the kernels are complex. [Checked chronological layout](../ledger/evidence/YM-R35/WordTour.lean) · [Normalized moments](../ledger/evidence/YM-R35/FourTrace.lean).

For every sufficiently large common integer physical width d, the pinned source on each sufficiently late regulator has the original continuous slab representation of width d times the mesh denominator. Boundary links, both endpoints, and modular time wrapping are taken from the original source. Reflection reverses the slab and translates its start to the reflected far endpoint. Sampling a reflected slab gives the conjugate transpose. Cyclic integration of the positive Wilson action then yields the stated Haar expectation. [Source localization and reflection](../ledger/evidence/YM-R35/SourceBrick.lean) · [Common quadrature](../ledger/evidence/YM-R35/DriveTrace.lean) · [Two-source formula](../ledger/evidence/YM-R35/BrickTrace.lean).

**Scope.** These formulas are original finite-regulator identities and limits. A physical rate from R36 also needs a uniform complete short-side seed, consistent rectangular partition functions, and passage of the centered estimates through the ordered limits. The source identity supplies an explicit normalized periodic reflected moment that can be used to control otherwise large source insertions. [Thermal inequality](YM-R24-same-period-vacuum.md) · [Finite spectral criterion](YM-R36-quadrature-source-gap.md).
