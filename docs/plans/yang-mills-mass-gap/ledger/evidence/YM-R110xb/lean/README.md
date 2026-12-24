# YM-R110xb: Lemma 9 of the small-torus text in Lean (almost flat is near flat)

Lean 4.32.0 with Mathlib and the files `Box`, `Gauss`, `Quat`, `Flat` of `claude-mac-b`
(folder `ledger/evidence/YM-R110x/lean`).  Compile in the order
`Box Gauss Quat Flat NFQuat NFGauge NearFlat NFCheck`.

| File | Lines | Main statements |
|---|---|---|
| `NFQuat.lean` | 437 | `qt` (the quaternion of an element of SU(2)), the metric `dq` and its invariance, `one_sub_a0`, `one_add_a0`, `sqrt_one_sub_a0_mul`; `pair_lemma`, `center_lemma`, `comm_signs_far` |
| `NFGauge.lean` | 573 | `gt`, `plaq_gt`, `Hyp`; `link_step`; `line_bound`; `stage`, `TreeFrom`, `exists_tree`; `nonwrap`, `wrap`, `corner_comm` |
| `NearFlat.lean` | 453 | `holonomies`; **`near_flat`**, **`no_flat_b`**, **`stabilizer`** |
| `NFCheck.lean` | 10 | `#print axioms`: `propext`, `Classical.choice`, `Quot.sound` |

No `sorry`, no axiom added, no `native_decide`.  Every file sets `maxHeartbeats 1000000`.

## Statements (all with `C = 1000`, `k = 2`)

`near_flat`: there are `C > 0` and `k` such that for all `L : Fin 4 → ℕ` with `NeZero (L i)`, all
`Λ` with `L i ≤ Λ`, all `U : Field L` and `δ ≥ 0`: if
`1 - sign false x i j * a0 (plaq U x i j) ≤ δ^2` for all `x` and `i < j`, and `C Λ^k δ ≤ 1`, then
there are `g : Box L → SU2` and `s : Fin 2 → Bool` with
`1 - a0 (g x * U (x,i) * (g (x + e i))⁻¹ * (flat s (x,i))⁻¹) ≤ (C Λ^k δ)^2` for all `x`, `i`.
(The hypothesis `C Λ^k δ ≤ 1` is not used.)

`no_flat_b`: the same hypothesis with `sign true` gives `1 ≤ C Λ^k δ`.

`stabilizer`: if `1 - a0 (t x * flat s (x,i) * (t (x + e i))⁻¹ * (flat s' (x,i))⁻¹) ≤ δ^2` for
all `x`, `i`, and `C Λ^k δ ≤ 1`, then `s = s'`, and either `1 - a0 (t x) ≤ (C Λ^k δ)^2` for all `x`
or `1 - a0 (mone * t x) ≤ (C Λ^k δ)^2` for all `x`.

The metric: `dq u v = ‖qt u - qt v‖`; `dq_triangle`, `dq_mul_left`, `dq_mul_right`, `dq_inv`,
`dq_conj`; `1 - a0 (u * v⁻¹) = dq u v ^ 2 / 2` (`one_sub_a0_mul_inv`);
`√(1 - a0 (u * v)) ≤ √(1 - a0 u) + √(1 - a0 v)` (`sqrt_one_sub_a0_mul`).  Invariance of `a0`
under conjugation and inversion is `re_conj`, `re_inv` of `Quat.lean`.
