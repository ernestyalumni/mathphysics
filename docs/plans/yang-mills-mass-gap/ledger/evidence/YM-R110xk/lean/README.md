# YM-R110xk: the gap as a decay of correlations, statement

Three Lean files. They compile in the container of YM-R110x (Lean 4.32.0 with Mathlib) after `OnePage.lean` of YM-R110xh
(branch `ym/YM-R110xh-claude-mac-a-main`) and the files of YM-R110x; every statement below is on the three standard axioms.

| File | Lines | Imports | Content |
|---|---|---|---|
| `ClusterPage.lean` | 121 | `OnePage` | definitions `Place`, `site`, `StripField`, `unroll`, `shift`, `window`, `OnlyOn`, `state`, and the statements `Decays`, `Clusters`, `GapClusters`, `Theorem2`. **No proof.** |
| `ClusterPageCheck.lean` | 87 | `ClusterPage` | `state_one`, `state_den`, `slice_onlyOn`, `theorem1_of_theorem2`, `theorem2_of : Theorem1 → GapClusters → Theorem2` |
| `Flux.lean` | 46 | `Transfer` | `flux_gap`: `Z_b ≥ η Z_a` on one box and a small sum over the excited states give `λ₋ ^ x ≤ (1 - η) λ₊ ^ x` |

Compile order: `OnePage ClusterPage ClusterPageCheck`, and `Flux` after `Transfer`.

## The proof of `GapClusters`, first half: a gap of a kernel gives the decay (no lattice)

Four files of general measure theory. They need `Kernels.lean` and `Criterion.lean` of YM-R110x and Mathlib; every
statement is on the three standard axioms.

| File | Lines | Imports | Content |
|---|---|---|---|
| `Spectral.lean` | 333 | `Kernels` | the operator `GoodKernel.opL` of a good kernel on `L²(μ)` and its sections `sec`; `GoodKernel.eigen`: a Hilbert basis of eigenvectors whose eigenvalues have the closed chains `loop μ k n` as power sums (the proof of `TraceFormula.trace_formula`, with the operator kept); `contract_of_gap`, `pow_contract` |
| `Insert.lean` | 227 | `Spectral` | `toL` (class of a function), `mulL` (multiplication operator), iterates of the kernel as powers of the operator (`iter_class`, `op_eval`), `pow_decomp` |
| `GapLimit.lean` | 226 | `Insert`, `Criterion` | `loopW`, `ins` (closed chains with one or two functions inserted); `loopW_near`, `ins_near`: leading term plus a rest of the order `(ρ λ)^n`; `ratio_limit` |
| `GapCluster.lean` | 174 | `GapLimit` | **`gap_cluster`**: if every family whose power sums are the closed chains has the gap `ρ < 1`, then the ratios `loopW / loop` and `ins / loop` converge, the limit of one function does not depend on its place, and `|cc t - f * g| ≤ a * c * ρ ^ t` |

Compile order: `Spectral Insert GapLimit GapCluster` (after `Kernels` and `Criterion`).

**Still open for `GapClusters`:** the lattice half. The expectations `state` of `ClusterPage.lean` have to be written as the
ratios of `gap_cluster` for the kernel `half (ker β) flip 1` of `Transfer.lean`: for functions of one time slice this is a
variant of `Slices.Z_nxt` and `Slices.cycle` with two functions in the integrand; for windows of several slices the links
between the slices enter.

**Not proved:** `GapClusters` (so `Theorem2` is not proved either, also after Theorem 1 is). A proof on paper and the plan for
Lean are in `notes/YM-R110xk-clustering-statement.md`. The hypothesis `Z_b ≥ η Z_a` of `flux_gap` is not proved anywhere.

Nobody but the author has read these files.
