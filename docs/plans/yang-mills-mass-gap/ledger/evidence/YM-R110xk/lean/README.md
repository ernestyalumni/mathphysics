# YM-R110xk: the gap as a decay of correlations, statement

Three Lean files. They compile in the container of YM-R110x (Lean 4.32.0 with Mathlib) after `OnePage.lean` of YM-R110xh
(branch `ym/YM-R110xh-claude-mac-a-main`) and the files of YM-R110x; every statement below is on the three standard axioms.

| File | Lines | Imports | Content |
|---|---|---|---|
| `ClusterPage.lean` | 121 | `OnePage` | definitions `Place`, `site`, `StripField`, `unroll`, `shift`, `window`, `OnlyOn`, `state`, and the statements `Decays`, `Clusters`, `GapClusters`, `Theorem2`. **No proof.** |
| `ClusterPageCheck.lean` | 87 | `ClusterPage` | `state_one`, `state_den`, `slice_onlyOn`, `theorem1_of_theorem2`, `theorem2_of : Theorem1 → GapClusters → Theorem2` |
| `Flux.lean` | 46 | `Transfer` | `flux_gap`: `Z_b ≥ η Z_a` on one box and a small sum over the excited states give `λ₋ ^ x ≤ (1 - η) λ₊ ^ x` |

Compile order: `OnePage ClusterPage ClusterPageCheck`, and `Flux` after `Transfer`.

**Not proved:** `GapClusters` (so `Theorem2` is not proved either, also after Theorem 1 is). A proof on paper and the plan for
Lean are in `notes/YM-R110xk-clustering-statement.md`. The hypothesis `Z_b ≥ η Z_a` of `flux_gap` is not proved anywhere.

Nobody but the author has read these files.
