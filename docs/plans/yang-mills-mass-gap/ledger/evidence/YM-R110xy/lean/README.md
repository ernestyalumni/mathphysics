# YM-R110xy: the group with one pair of signs for every copy of SU(2)

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. The note is `notes/YM-R110xy-pair-group.md`.

Lean 4.32.0 with Mathlib and the patched source, compiled in the container of YM-R110x. Every theorem below is on the three
standard axioms (`propext`, `Classical.choice`, `Quot.sound`). `C` is any finite abelian group; it numbers the copies.

| File | Lines | Imports | Content |
|---|---|---|---|
| `PairGroup.lean` | 481 | `SheetSimple` | `Lab C`: the group of components; `pairGroup C`: the matrix group; `comp C`: the homomorphism to the components; **`price_Phi`**, `comp_price`: the price is the mean of the SU(2) prices on the identity component and 1 on every other component; **`pairGroup_simple`** |
| `CopyCasimir.lean` | 187 | `Copies` | for every group as in `simple_of_copies`: `casimir_of_copies` (8 times the number of copies), **`slope_of_copies`** (the number of copies times 11/(3π²)), `slope_nine` |
| `PairSlope.lean` | 28 | `PairGroup`, `CopyCasimir` | the same for `pairGroup C`; `pairGroup_nine`: the condition of `flow_test` (YM-R110s) for 25 copies or more |
| `FlatFields.lean` | 220 | `SheetSector` | for every group `Γ`: `std` is one flat field with given commuting holonomies at the origin; `good_of_gauge`, **`gauge_of_good`**, **`gauge_unique`**: the flat fields with these holonomies are its gauge transforms, each from exactly one gauge transformation that is 1 at the origin |
| `PairSector.lean` | 257 | `PairGroup`, `FlatFields` | `haar_comp`: Haar measure on one component; **`sector_formula₀`**, `sector_formula`: for commuting holonomies, the integral of an integrable function that is invariant under the gauge transformations with `t 0 = 1` over their sector is `KK` times its integral over the fields of the copies in the standard field; `KK` does not depend on the holonomies |
| `PairCover.lean` | 443 | `PairSector`, `SheetBox` | `cov δ s B`: holonomies for a rectangular cover with components `P` and any choice `B : P → ZMod 2` of classes; `cover_energy`, `cover_integral`, **`cover_formula`**: the weight of the sector is `KK` times the product of the SU(2) partition functions of the components, each in its class; `cov_pat`, **`pat_formula`**: every pattern of classes on single copies, with the products of the pairs of the copies in class b as holonomies |
| `PairRect.lean` | 121 | `PairCover` | **`rect_formula`**: `C = Z_(k₀ q₀) × Z_(k₁ q₁)`, components `(k₀ n, k₁ n; n, n)`, any classes |

Compile order, after the files of YM-R110x: `PairGroup CopyCasimir PairSlope FlatFields PairSector PairCover PairRect`.

`cover_check.py`, `cover_check.txt`: exact check of the group law and of the sectors with two covers for 4 ≤ 2c ≤ 14.

For the string-tension note YM-R110xv take `C = ZMod 12 × ZMod 12`, 144 copies. `pat_formula` gives the sectors with every copy alone and
any set of copies in class b. `rect_formula` with `k₀ = k₁ = 6`, `q₀ = q₁ = 2` gives four boxes `(6n, 6n; n, n)`, with `k₀ = 3`, `q₀ = 4` it gives
eight boxes `(3n, 6n; n, n)`.

The files `FlatFields`, `PairSector` and `PairCover` were changed and compiled again on December 25, 2026, 08:28 to 08:35 UTC: the second
holonomy of `cov` has `r₂` only in the components of class b, `sector_formula₀` asks for invariance only under the gauge transformations that
are 1 at the origin, and a comment names the right theorems.

**What is not here.** Hypothesis (S) for this group and the gap (both are in YM-R110xz), and the string tension. Nothing about ℝ⁴. Two sessions of the same model family have read the statements, see the note.
