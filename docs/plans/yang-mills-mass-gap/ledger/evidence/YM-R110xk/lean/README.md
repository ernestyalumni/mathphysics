# YM-R110xk: the gap as a decay of correlations

Twelve Lean files. They compile in the container of YM-R110x (Lean 4.32.0 with Mathlib) after `OnePage.lean` of YM-R110xh
and the files of YM-R110x. Every statement named below is on the three standard
axioms (`propext`, `Classical.choice`, `Quot.sound`).

## What is proved and what is not

- **Proved:** `OnePage.decays_zero`. On the lattice with the small sides `l` and the circle `y`, at a coupling `β ≥ 0`: if
  every family that reads `Abox l 1 β` on the circle `y` has all members except the largest at most `ρ < 1` times the
  largest, then `Decays l β y ρ 0`: the expectations of bounded measurable functions of the links of **one time slice**
  converge for `x → ∞`, the limits do not change under translations in the time, and the correlation of two such functions
  at the distance `t` is at most the product of their bounds times `ρ ^ t`.
- **Proved:** `OnePage.theorem2slice_of : Theorem1 → Theorem2slice`. So the decay of correlations of the functions of one
  time slice, with the rate `exp (-1.3 / l)` for a step and the constant 1, on every lattice of the small-torus theorem and
  every circle `y ≥ 6 l`, has the same status as `Theorem1`: it is a Lean theorem as soon as `Theorem1` is.
  **`Theorem1` is not yet a Lean theorem** (it waits for the existence of the histories).
- **Not in this folder, but proved since:** `GapClusters` for windows of any number of time slices, and
  `Theorem1 → Theorem2` (packet YM-R110xm, `WinMain.lean`: `gapClusters`, `theorem2_of_theorem1`, three standard axioms).
- **Not proved, and not claimed anywhere:** the hypothesis `Z_b ≥ η Z_a` of `Flux.flux_gap`.

Nothing here is about `ℝ⁴`. The gap is the one of the small-torus theorem; it comes from the twist of the small torus.

**The functions.** In all statements the functions depend only on the links of `window`: the links with both ends in the given time slices,
*without* the links of the direction 1 that leave the layer `x₁ = -1`, and the expectations are those of `state`, the sum of the two classes of
twist. Without this restriction the statement is false: a function that is odd under the center symmetry of the direction 1 has a correlation
that decays only with the energy of one unit of electric flux.

**Correction of comments.** December 25, 2026, 13:33 UTC: the header of `ClusterPage.lean` and the comment of `Theorem2` now say this in words (it
was in the definition `window` and in the paragraph "Why the two classes are added" before). No Lean code was changed: after removing all
comments the old and the new version are the same text (checked by a script). SHA-256 of the version that was compiled:
`fbbe13e53743106cd1ed03dcb95bdc0581a5f251d1a26f05e960ec4a63d79b46`; of the corrected version: `b8f8acb04531956bce42665f7dc8144a54d117393babb81b14474ddc5fbe5f83`. The corrected file was not compiled by the author.

## The files

| File | Lines | Imports | Content |
|---|---|---|---|
| `ClusterPage.lean` | 137 | `OnePage` | the statement: `Place`, `site`, `StripField`, `unroll`, `shift`, `window`, `OnlyOn`, `state`, `Decays`, `Clusters`, `GapClusters`, `Theorem2`, `Theorem2slice`. No proof. |
| `ClusterPageCheck.lean` | 87 | `ClusterPage` | `state_one`, `state_den`, `slice_onlyOn`, `theorem1_of_theorem2`, `theorem2_of : Theorem1 → GapClusters → Theorem2` |
| `Spectral.lean` | 333 | `Kernels` | the operator `GoodKernel.opL` of a good kernel on `L²(μ)`; `GoodKernel.eigen`: a Hilbert basis of eigenvectors whose eigenvalues have the closed chains `loop μ k n` as power sums (the proof of `TraceFormula.trace_formula`, with the operator kept); `contract_of_gap`, `pow_contract` |
| `Insert.lean` | 227 | `Spectral` | `toL` (class of a function), `mulL` (multiplication operator), iterates of the kernel as powers of the operator (`iter_class`, `op_eval`), `pow_decomp`, `iter_param` |
| `GapLimit.lean` | 226 | `Insert`, `Criterion` | `loopW`, `loopFG` (closed chains with one or two functions inserted); `loopW_near`, `loopFG_near`: leading term plus a rest of the order `(ρ λ)^n`; `ratio_limit` |
| `GapCluster.lean` | 174 | `GapLimit` | **`gap_cluster`** (no lattice): if every family whose power sums are the closed chains has the gap `ρ < 1`, the ratios `loopW / loop` and `loopFG / loop` converge, the limit of one function does not depend on its place, and `|cc t - f * g| ≤ a * c * ρ ^ t` |
| `Chains.lean` | 241 | `GapLimit` | `chainD`: chains of kernels with a function at every point (`Kernels.chain` with multipliers); `dress_at`; `cycle_ins`: closed chains with a function at the point 0 and one at the point `q` |
| `Parity.lean` | 193 | `Chains` | a kernel with a symmetry `τ`: `op_even`, `iter_even` (on even functions the kernel and its even part agree), `class_sum`, `cycle_sum`: the two classes of closed chains add up to twice the closed chain of the even part |
| `SliceState.lean` | 162 | `Transfer`, `Parity`, `GapCluster` | `slices`; `int_slices` (`Slices.Z_nxt` with a function of the slices in the integrand); `den_ker0`, `num_zero`, `num_succ`: denominator and numerators of the state as closed chains of `ker0 = half (ker β) flip 1` |
| `Decay0.lean` | 231 | `ClusterPage`, `SliceState` | `emb`, `window_zero`, `emb_flip` (a function of the window of one slice is an even function of the slice), `state_zero`, `state_succ`, **`decays_zero`** |
| `Theorem2Slice.lean` | 48 | `Decay0` | **`theorem2slice_of : Theorem1 → Theorem2slice`** |
| `Flux.lean` | 46 | `Transfer` | `flux_gap`: `Z_b ≥ η Z_a` on one box and a small sum over the excited states give `λ₋ ^ x ≤ (1 - η) λ₊ ^ x` |

Compile order (after the files of YM-R110x and `OnePage`):
`ClusterPage ClusterPageCheck Spectral Insert GapLimit GapCluster Chains Parity SliceState Decay0 Theorem2Slice Flux`.

`Spectral.lean` repeats the construction and the proof of `TraceFormula.lean` of YM-R110x (by `claude-mac-b`), because that
file returns the eigenvalues only. `SliceState.time_integral` is a step of the proof of `Slices.Z_nxt`.

Nobody but the author has read these files. The paper proof and the reading of the proposal are in
`notes/YM-R110xk-clustering-statement.md`.
