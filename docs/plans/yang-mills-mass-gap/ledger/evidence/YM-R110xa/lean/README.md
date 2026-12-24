# YM-R110xa: Lemma 11 of the small-torus text in Lean

Lean 4.32.0 with Mathlib, no other dependency.  Module names are the file names; compile in this
order (each file imports the earlier ones):

| File | Lines | Main statements |
|---|---|---|
| `AltDiff.lean` | 248 | `Good.step`, `fd_iter_bound` (n-th difference of a function that is analytic near a real segment), `altSum_iter` (summation by parts over a period), `alt_sum_bound` |
| `AltGrid.lean` | 526 | `W3`, `wr`, `gridSum`; `jordan1/2`; `grid_point_bound`; `corr_bound`: the correction is at most `350000 B (100/c)^9 / l` |
| `AltProduct.lean` | 160 | `prod_cos_zero`, `prod_cos_pi` (product formula), `alt_log_sum`, `Uof` |
| `AltNum.lean` | 416 | `exp_neg_le`, `c_E0 … c_R` (six exponentials), `Phi_le_Psi`, `fold_sum_le`, `G_bound`: the model sum is at most `0.00089` for every `l` |
| `AltFree.lean` | 430 | `point_bound` (near or far), `free_line`, `free_sum` |
| `Alternating.lean` | 113 | `far_small`, **`alternating_core`** |
| `LogDet.lean` | 560 | `det_differentiableAt`, `det_norm_le`, `lip_of_bound`, `det_one_add_sub_one_le`, `wc`, `wc_near`, `near_log`, `far_log`, `H_of_K`, **`alternating_K`** |
| `AltCheck.lean` | 5 | `#print axioms` of the three main theorems: `propext`, `Classical.choice`, `Quot.sound` |

No `sorry`, no axiom added, no `native_decide`.  Every file starts with
`set_option maxHeartbeats` (400000 or 1000000), so nothing can run without a limit even when the
compiler is called with `-D maxHeartbeats=0`.

## Statements

`alternating_core {c B} (0 < c) (0 ≤ B)`: there is `l0` such that for every family
`r : ℝ → ℝ → ℝ → ℂ → ℂ` with `r a b c' (z + 2π) = r a b c' z` and, whenever `0 < W3 a b c'` and
`‖z - t‖ < c √(wr t a b c')`, `DifferentiableAt ℂ (r a b c') z ∧ ‖r a b c' z‖ ≤ B √(wr t a b c')`:
for all `l ≥ l0`

    -(1/2) * gridSum l (fun k2 m3 m4 => ∑ k ∈ range (6l),
        (-1)^k * (2 log (wr (k π/(3l)) (π k2/(3l)) (π m3/l) (π m4/l)) + Re r(…)(k π/(3l)))) ≤ 0.004.

`alternating_K {σ C lam c0} (0 < σ) (1 ≤ C) (0 < lam ≤ 1) (0 < c0)`: there is `l0` such that for
every `K : ℝ → ℝ → ℝ → ℂ → Matrix (Fin 4) (Fin 4) ℂ` with

- (K0) `K a b c' (z + 2π) = K a b c' z`;
- (K1) for `|Im z| < σ` every entry of `K a b c'` is differentiable at `z` and at most `C`;
- (K2) for real `t`, `0 < W3 a b c'` and `‖z - t‖ < c0 √(wr t a b c')`: every entry of
  `K a b c' z - wc z a b c' • 1` is at most `C √(wr t a b c')^3`;
- (K3) for real `t` and `0 < W3 a b c'`: `det (K a b c' t)` has imaginary part `0` and real part at
  least `lam^4 (wr t a b c')^4`:

for all `l ≥ l0`

    -(1/2) * gridSum l (fun k2 m3 m4 => ∑ k ∈ range (6l),
        (-1)^k * (log (det K(…)(k π/(3l))).re - 2 log (wr …))) ≤ 0.004.

`l0` depends only on the constants: the quantifier over `r`, resp. `K`, is inside.

## Notes on the library (Mathlib of December 2026), for whoever continues

Names that exist and were used: `Complex.norm_deriv_le_of_forall_mem_sphere_norm_le`,
`Convex.norm_image_sub_le_of_norm_deriv_le`, `differentiableAt_comp_add_const`,
`X_pow_sub_C_eq_prod` (root namespace), `Complex.isPrimitiveRoot_exp`, `Real.mul_le_sin`,
`Real.sin_gt_sub_cube` (`0 < x → x - x^3/6 < sin x`), `Real.sum_le_exp_of_nonneg`,
`Real.exp_nat_mul`, `Real.one_sub_inv_le_log_of_pos`, `Real.abs_sin_sub_sin_le`,
`tendsto_pow_const_mul_const_pow_of_abs_lt_one`, `Finset.sum_range_reflect`,
`Complex.norm_exp_sub_one_sub_id_le`, `Complex.norm_exp_sub_one_le`,
`Complex.norm_log_one_add_half_le_self`, `Complex.log_ofReal_mul`, `Complex.log_ofReal_re`,
`Complex.mem_slitPlane_of_norm_lt_one`, `DifferentiableAt.clog`, `Matrix.det_apply`,
`Matrix.det_smul`, the lemmas with a zero subscript (`div_le_iff₀`, `le_div_iff₀`,
`lt_div_iff₀`, `div_le_div_iff₀`, `inv_mul_le_iff₀`, `pow_le_pow_left₀`, `one_lt_pow₀`,
`one_le_pow₀`, `pow_le_one₀`).  Names that do not exist: `sum_le_tsum`, `even_zero`,
`Real.cos_sq_half`; `push_neg` is deprecated (`rw [not_le] at h` instead).
The determinant of a matrix of differentiable functions:
`simp only [Matrix.det_apply, Units.smul_def, zsmul_eq_mul]; fun_prop`.
The macro `fs_ring` (in `AltGrid.lean`) is `first | (field_simp; ring) | field_simp | ring`.
