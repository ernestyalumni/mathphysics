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
| `PairSector.lean` | 246 | `PairGroup`, `FlatFields` | `haar_comp`: Haar measure on one component; **`sector_formula`**: for commuting holonomies, the integral of an integrable gauge invariant function over their sector is `KK` times its integral over the fields of the copies in the standard field; `KK` does not depend on the holonomies |
| `PairCover.lean` | 423 | `PairSector`, `SheetBox` | `cov δ s B`: holonomies for a rectangular cover with components `P` and any choice `B : P → ZMod 2` of classes; `cover_energy`, `cover_integral`, **`cover_formula`**: the weight of the sector is `KK` times the product of the SU(2) partition functions of the components, each in its class; **`pat_formula`**: every pattern of classes on single copies |
| `PairRect.lean` | 121 | `PairCover` | **`rect_formula`**: `C = Z_(k₀ q₀) × Z_(k₁ q₁)`, components `(k₀ n, k₁ n; n, n)`, any classes |

Compile order, after the files of YM-R110x: `PairGroup CopyCasimir PairSlope FlatFields PairSector PairCover PairRect`.

`cover_check.py`, `cover_check.txt`: exact check of the group law and of the sectors with two covers for 4 ≤ 2c ≤ 14.

For the string-tension note YM-R110xv take `C = ZMod 12 × ZMod 12`, 144 copies. `pat_formula` gives the sectors with every copy alone and
any set of copies in class b. `rect_formula` with `k₀ = k₁ = 6`, `q₀ = q₁ = 2` gives four boxes `(6n, 6n; n, n)`, with `k₀ = 3`, `q₀ = 4` it gives
eight boxes `(3n, 6n; n, n)`.

**Three remarks.** (1) The second holonomy of `cov` contains `r₂` on one row of copies in every component, also if its class is a.
So for class a these are not literally the holonomies `(1, 1, q₃, q₄)`, `(S, T, q₃, q₄)` of the note. The weights are the same
(by hand). A version with `B` in both holonomies is written and waits for a compile. (2) The comment at the top of `FlatFields.lean`
names a theorem `flat_iff`. It means the pair `good_of_gauge`, `gauge_of_good`. (3) The proof of `sector_formula` uses only gauge
transformations that are 1 at the origin. So it holds also for functions of the fields of one copy, which a translation of the
copies at the origin would rename. The statement asks for full gauge invariance.

**What is not here.** Hypothesis (S) for this group (it follows from `pairGroup_simple` when the source is built), the gap, and the
string tension. Nothing about ℝ⁴. Two sessions of the same model family have read the statements, see the note.
