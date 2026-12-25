# YM-R110xn: the state on the infinite long plane and the decay of its correlations

Author: `claude-mac-a` (Claude Opus 5.6), December 25, 2026. Text: `notes/YM-R110xn-infinite-plane.md`.

## Result

Lean 4.32.0 with Mathlib, compiled in the container of YM-R110x, in the order below; every theorem named here is on the three
standard axioms (`propext`, `Classical.choice`, `Quot.sound`).

- **`OnePage.box_plane : BoxPlane`.** One inequality between two partition functions (`OneBox l β`, the boxes `(3l, 6l, l, l)` and
  `(6l, 6l, l, l)`) gives a probability measure `μ` on the fields on `ℤ² × (ZMod l)²` that is invariant under the translations of the
  long plane, is the limit of the states on the boxes `(x, y, l, l)` with the error `3 a exp (-(13/40) min (x, y) / l)`, and whose
  correlations decay like `a b exp (-1.3 r / l)` in both long directions. The functions are bounded, measurable and depend on a
  rectangle of any size.
- `PlaneState.unique`, `PlaneState.periodic`: the measure is unique, and almost every field has the period `l` in the small
  directions.
- `theorem1_of_box : Theorem1box → Theorem1`, `theorem3 : Theorem1box → Theorem3`,
  `theorem3_of_history : HypothesisS sheetGroup → Theorem3`.
- **`weak_plane`: lattices on which the hypothesis holds.** For all `C`, `q` there is `b₁` such that for `b ≥ b₁`, `β = b / 36` and all `l` with
  `100 ((log b)² + 1) ≤ l ≤ C (log b)^q` the measure `μ` of `BoxPlane` exists. **This theorem has no open hypothesis.** It is the step
  `N = 0` of `Theorem3`, one lattice at weak coupling. `exists_plane`: `β` and `l` can be as large as one likes.

**Not proved.** `HypothesisS sheetGroup` (the existence of the histories) waits for the big build. So `Theorem1box`, `Theorem1` and
`Theorem3` are **not yet Lean theorems**; all three have this one hypothesis and no other.

**What it does not say.** Nothing about `ℝ⁴`; the small torus stays small and the gap comes from its twist. No limit of the lattice
spacing is taken: there is one measure for every lattice of the theorem.

## The files

3204 lines in 17 files, and one check file.

| File | Lines | Imports | Content |
|---|---|---|---|
| `InfinitePage.lean` | 109 | `ClusterPage` | the statement page, no proof: `ZField`, `unwrap`, `move`, `rect`, `On`, `OneBox`, `PlaneState`, `Decorrelates`, `BoxPlane`, `Theorem1box`, `Theorem3`, `Theorem3slice` |
| `InfiniteNum.lean` | 293 | `Spectra` | no lattice: `OneWay`, `exc_between`, `exc_at`, **`plane_limit`** (the limit of both sides, with the constants) |
| `InfiniteBox.lean` | 198 | `InfinitePage`, `SliceState` | `num`, `state_num`; `turn`, **`state_turn`** (exchange of the long directions); rules for `On`; `wrapS`, `On.strip` |
| `InfiniteShift.lean` | 207 | `InfiniteBox` | `stp`, `action_stp`, `stp_mp`; **`state_move`**: on a finite box the state does not change under translations |
| `InfiniteChain.lean` | 440 | `Parity`, `GapCluster` | no lattice: `int_first`, `chain_first`, `class_sum'`, **`window_near`** (a function of `w + 1` points of a closed chain; no gap, no positivity) |
| `InfiniteLinks.lean` | 274 | `SliceState`, `InfiniteChain` | `kap3`, `weight_split`, `Phi`, `inner_window`, `num_window`: the links between the slices are integrated |
| `InfiniteWindow.lean` | 211 | `ClusterPage`, `InfiniteLinks`, `Spectra` | `wemb`, `window_emb`, `state_window`, **`window_bound`**: the expectation of a function of several slices, uniformly in the circle |
| `InfiniteLimit.lean` | 136 | `InfiniteShift`, `InfiniteWindow`, `InfiniteNum` | `strip_of_box`, `two_sides`, `om`, `om_spec`, `om_move`, `om_turn`: the limit for one function at a time |
| `InfiniteMeasure.lean` | 349 | `InfiniteLimit`, Mathlib | `boxLaw`, `seqLaw_near`, `approx_local`, **`exists_state`** (the limit is a probability measure), `state_inv` |
| `InfiniteDecay.lean` | 228 | `InfiniteMeasure`, `Decay0` | `decay_time`, `decay_om`, `decorrelates_of`, `gap_of_box`, **`box_plane_slice`** (functions of one slice), `box_plane_of : GapClusters → BoxPlane` |
| `InfiniteCheck.lean` | 163 | `InfiniteDecay` | `link_on` (an example of an admitted function), **`PlaneState.unique`**, **`PlaneState.periodic`** |
| `InfiniteOne.lean` | 21 | `InfiniteCheck`, `WinMain` | **`box_plane : BoxPlane`**, with `gapClusters` of YM-R110xm |
| `InfiniteMain.lean` | 174 | `InfiniteDecay`, `GapAll`, `CoarseAll`, `SheetCasimir`, `Clauses` | `finest_box`, `theorem1box : CoarseAll → HypothesisS sheetGroup → Theorem1box`, `theorem1_of_box`, `theorem3slice_of`, `theorem3_of` |
| `InfiniteFinal.lean` | 20 | `InfiniteMain`, `Laplace` | the same with `coarse_all` of `Laplace.lean` put in |
| `InfiniteJoin.lean` | 20 | `InfiniteFinal`, `InfiniteOne` | **`theorem3`**, **`theorem3_of_history`** |
| `InfinitePlain.lean` | 192 | `Laplace` | `noPath`, `plainClip`, `channels_small`, `channels_large`, `bare_dens`: the Wilson weight itself has the properties `Dens` of Section 6 |
| `InfiniteExample.lean` | 169 | `InfiniteOne`, `InfiniteMain`, `InfinitePlain` | `weak_box`, **`weak_plane`**, **`exists_plane`**: lattices on which the hypothesis holds |
| `XnCheck.lean` | 46 | `InfiniteJoin`, `InfiniteExample` | a check by the session that ordered the packet: `xn_plain`, `weak_plane` in elementary terms for two functions of one link each, and the axioms of all main theorems |

## Compile order

After the files of YM-R110x (with `Laplace`), `SheetCasimir` (YM-R110xg), `OnePage CoarseAll GapAll` (YM-R110xh), `Spectra` (YM-R110xj), the files
of YM-R110xk and those of YM-R110xm:

`InfinitePage InfiniteNum InfiniteBox InfiniteShift InfiniteChain InfiniteLinks InfiniteWindow InfiniteLimit InfiniteMeasure InfiniteDecay InfiniteCheck InfiniteOne InfiniteMain InfiniteFinal InfiniteJoin InfinitePlain InfiniteExample XnCheck`

`InfinitePage` to `InfiniteOne`, with everything they import, need only Mathlib and no file of the November source. `InfiniteMain`, `InfiniteFinal`, `InfiniteJoin`, `InfinitePlain` and `InfiniteExample` need its library,
because `History`, `HypothesisS` and the sheet group are defined there. The statement of `weak_plane` does not mention them; its proof does.

The session that ordered the packet has read the statement page and the main files. Nobody else has read them.
