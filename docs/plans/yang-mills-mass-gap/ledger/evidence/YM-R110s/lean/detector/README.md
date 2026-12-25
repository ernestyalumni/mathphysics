# The detector of YM-R110sd in Lean: cancellation of the sixteen terms, and the cost of a slowly changing field

Lean 4.32.0 accepts all files below against the objects of the source at the pin of YM-R110x. Each prints the axioms `propext`, `Classical.choice`, `Quot.sound` and no other.

**What is proved.** `four_dens` (`Sixteen.lean`): the detector of the bridge of YM-R110yb, `YM.Bridge.four`, is **exactly zero** for every density `exp (-short action) * g (sites of the large plaquettes)` with any function `g`, for the group `pairGroup C` with any finite group of labels `C`, on every lattice. The hypotheses are collected in the structure `Frame`. All of them are elementary statements about the window except one:

* `below` is Lemma 2 of the note (a vortex costs at most the factor `c`). **It is a hypothesis here, not a theorem.** `SlowField.lean` and `QuadForm.lean` are its first half.

| File | Imports besides the source and Mathlib | Content |
|---|---|---|
| `CutAction.lean` | none | The action with paths of length at most `r` (`cut r R`); the error of the cut (`cut_bound`); the action as a mean over the symmetries of the cube of pieces that are gauge invariant and local (`cut_sum`, `piece_gauge`, `piece_local`) |
| `SignLine.lean` | YM-R110xy | A line of signs in one copy moves a twist from the corner to a plaquette (`blind`) |
| `Exchange.lean` | none | A bounded function in place of a weight, by the mean over measure preserving maps (`exchange`); the algebra of the cancellation (`cancel`) |
| `WindowObs.lean` | YM-R110xy, `Average` | The two functions of a window: `ind` and `obs`. Values in [0,1], measurable, invariant under the whole gauge group with its permutations of the copies, local |
| `ExchangeWin.lean` | the files above | `exchange_obs`: `obs` in the sector `B` against the mean over the copies `k` of `ind` in the sector `B + 1_k` |
| `Marks.lean` | YM-R110xz | Marks that are not constant along the line have the weight 0 (`const_of_chain`) |
| `Windows.lean` | the files above | The window in a quarter of the torus; the pieces that meet its inner part; `exchange_dens` |
| `Sixteen.lean` | YM-R110yb | Reflections (`sector_pull`), independence of the four quarters, **`four_dens`** |
| `SlowField.lean` | `CutAction` | `Slow`: the curvature of the field is near `M`, and `M` changes slowly under transport. The curvature seen along any path from `x` is near `M x` (`slot_near`) |
| `QuadForm.lean` | `SlowField` | `flat_norm`: by `metric_zero` of the source the quadratic part of a constant curvature is at most the sum of its squares, without a constant that depends on the group. `piece_upper`, `piece_lower`: bounds of one piece of the short action |

**Where it differs from the note.** (1) The terms that are not in the short action are not in `obs`; they are a relative error. (2) The action is cut at the length `r`, so locality is exact. (3) The detector takes the mean over all copies for the line, so that `obs` is invariant under gauge transformations that permute the copies. (4) There are two functions, `obs` and `ind`, and the constant `c` stays outside.

**True for U(1) too.** Nothing here uses that the group is not abelian. An area law on this torus also holds for free photons.
