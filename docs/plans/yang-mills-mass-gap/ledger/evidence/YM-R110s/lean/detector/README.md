# The detector of YM-R110sd in Lean, and the string tension on the small twisted torus

Lean 4.32.0 accepts all files below against the objects of the source at the pin of YM-R110x. Each prints the axioms `propext`, `Classical.choice`, `Quot.sound` and no other.

**What is proved.** `string_tension_holds : OnePage.TheoremStringTension` (`StringTension.lean`). The statement is on the page `TensionPage.lean` of YM-R110yb, with everything it does not say. In short: there are sequences of lattices with arbitrarily weak bare coupling, on which SU(2) on (two long directions) x (small torus with a twist) has the gap of YM-R110x **and** a string tension between `s / l^2` and `1 / (2000 l^2)`, with one number `s > 0` for each sequence. In this statement the lower bound holds from some cutoff on; `TheoremStringTensionAll` of YM-R110yb has it on every lattice of the sequence. YM-R110ye joins it to the lowest mass and to the limit of zero spacing. No hypothesis is left open. What the statement and the proof depend on: folder `../audit`.

**What this is not.**

* It is not a statement about four long directions, and it is not the mass gap on R^4.
* **An area law in this geometry is not special to SU(2).** Free U(1) photons on the same torus have one, because their flux cannot spread. In SU(2) with the twist it comes from vortices, and it is exponentially small.
* `s` depends on the sequence. It is a positive number and nothing more. The constants are finite, but of no practical size: the proof uses rectangles of more than `80 Pv^2`, about `10^85`, cells of the small torus. The cause is the crude constant of the vortex in `vortex/VortexField.lean`, not the method.

**The steps.**

| File | Imports besides the source and Mathlib | Content |
|---|---|---|
| `CutAction.lean` | none | The action with paths of length at most `r` (`cut r R`); the error of the cut (`cut_bound`); the action as a mean over the symmetries of the cube of pieces that are gauge invariant and local (`cut_sum`, `piece_gauge`, `piece_local`) |
| `SignLine.lean` | YM-R110xy | A line of signs in one copy moves a twist from the corner to a plaquette (`blind`) |
| `Exchange.lean` | none | A bounded function in place of a weight, by the mean over measure preserving maps (`exchange`); the algebra of the cancellation (`cancel`) |
| `WindowObs.lean` | YM-R110xy, `Average` | The two functions of a window: `ind` and `obs`. Values in [0,1], measurable, invariant under the whole gauge group with its permutations of the copies, local |
| `ExchangeWin.lean` | the files above | `exchange_obs`: `obs` in the sector `B` against the mean over the copies `k` of `ind` in the sector `B + 1_k` |
| `Marks.lean` | YM-R110xz | Marks that are not constant along the line have the weight 0 (`const_of_chain`) |
| `Windows.lean` | the files above | The window in a quarter of the torus; the pieces that meet its inner part; `exchange_dens` |
| `Sixteen.lean` | YM-R110yb | Reflections (`sector_pull`), independence of the four quarters, **`four_dens`**: the sum of the sixteen terms is exactly zero for the short action times any function of the sites of the large plaquettes |
| `SlowField.lean` | `CutAction` | `Slow`: the curvature of the field is near `M`, and `M` changes slowly under transport. The curvature seen along any path from `x` is near `M x` (`slot_near`) |
| `QuadForm.lean` | `SlowField` | `flat_norm`: by `metric_zero` of the source the quadratic part of a constant curvature is at most the sum of its squares, without a constant that depends on the group. `piece_upper`, `piece_lower`: bounds of one piece of the short action |
| `VortexConf.lean` | `vortex/` | The vortex of Lemma 1 in one of the copies, as a field of the group `pairGroup C` |
| `VortexCost.lean` | the files above | **`below_of`**: Lemma 2 of the note, a vortex costs at most the factor `c`, from a list of inequalities between numbers. `bal_lower`: the measure of a small ball |
| `CostNum.lean` | none | `cost_num`: the total cost is at most `20 P^2 b / K`, `K` the number of copies |
| `Concrete.lean` | the files above | A concrete window and line; `frame_of` |
| `TailNumbers.lean` (folder `tail`), `Scale.lean` | none | What "b is large" means, and what follows for the lattice of the level |
| `Frames.lean` | the files above | **`frame_num`**: the hypotheses of `four_dens` hold for every large `b`, with `c = exp (-20 Pv^2 b / K)` |
| `Errors.lean` | `Sixteen` | **`four_near`**: a density that differs from the short action by a relative error, and is only bounded on fields with a large plaquette |
| `ShapeLevel.lean` | `Loud` | `shape_of`, `four_level`: a density in the form of the source is of this kind |
| `WindowLevel.lean` | the files above | **`window_level`**: Lemma 3 of YM-R110xv for the density of one level |
| `WindowHyp.lean` | `tail/`, YM-R110yb | `window_history`: the same for a real history at every cutoff |
| `StringTension.lean` | YM-R110yb | `window_holds`: the open hypothesis of YM-R110yb holds. **`string_tension_holds`** |

**Where it differs from the note.** (1) The terms that are not in the short action are not in `obs`; they are a relative error. (2) The action is cut at the length `r`, so locality is exact. (3) The detector takes the mean over all copies for the line, so that `obs` is invariant under gauge transformations that permute the copies. (4) There are two functions, `obs` and `ind`, and the constant `c` stays outside.

**Where SU(2) enters.** The vortex needs two Wilson lines that anticommute, which U(1) does not have. The cancellation of the sixteen terms does not use that the group is not abelian.
