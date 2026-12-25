import Transfer
import Parity
import GapCluster
/-!
# YM-R110x: expectations of functions of time slices as closed chains of the transfer kernel

`M = ![y, l, l]` are the sides of a time slice, `spm M` the measure of its fields, `ker β` the kernel of the transfer
matrix, `flip` the center symmetry of the second long direction, and `ker0 y l β = half (ker β) flip 1` the even part.

* `slices U`: the fields of the time slices of a field `U` on the box.
* `int_slices`: an integral of a function of the slices against the weight of the class `b` is an integral over closed
  chains of kernels (`Slices.Z_nxt` with a function in the integrand).
* `den_ker0`: `Z_a + Z_b = 2 * loop (ker0)`;  `num_zero`, `num_succ`: the two classes of the integral of
  `F (slice 0) * G (slice q)` add up to `2 * loopW (ker0) (F G)` for `q = 0` and to `2 * loopFG (ker0) F G t (m - t)` for
  `q = t + 1`, if `G` is even.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped BigOperators

section General
variable {M : Fin 3 → ℕ} {n : ℕ} [∀ i, NeZero (M i)] {β : ℝ}

omit [∀ i, NeZero (M i)] in
/-- The fields of the time slices. -/
def slices (U : Field (sd n M)) : ZMod n → Space M := fun t p => U (pt t p.1, p.2.succ)

omit [∀ i, NeZero (M i)] in
theorem slices_glue (p : (ZMod n → Space M) × (ZMod n → Tim M)) : slices (glue p) = p.1 := by
  funext t q; exact glue_succ p t q.1 q.2

omit [∀ i, NeZero (M i)] in
theorem slices_meas : Measurable (slices (n := n) (M := M)) := by
  refine measurable_pi_lambda _ fun t => measurable_pi_lambda _ fun p => ?_
  exact measurable_pi_apply _

/-- The integral over the links between the slices (from the proof of `Slices.Z_nxt`). -/
theorem time_integral [NeZero n] (b : Bool) (V : ZMod n → Space M) :
    ∫ g : ZMod n → Tim M, Real.exp (-β * action b (glue (V, g))) ∂(Measure.pi fun _ : ZMod n => tmm M) =
      ∏ t, ker β (V t) (nxt b V t) := by
  have h3 : ∀ g : ZMod n → Tim M, Real.exp (-β * action b (glue (V, g))) =
      (∏ t, (wt β (V t) * wt β (nxt b V t))) * ∏ t, Real.exp (-β * dis (V t) (gact (g t) (nxt b V t))) := by
    intro g
    have h4 : ∀ t, wt β (nxt b V t) = wt β (V (t+1)) := by
      intro t; unfold nxt; split_ifs
      · exact wt_flip _
      · rfl
    have h5 : ∏ t, wt β (V (t+1)) = ∏ t, wt β (V t) := Equiv.prod_comp (Equiv.addRight (1 : ZMod n)) fun t => wt β (V t)
    rw [action_split, Finset.prod_mul_distrib]
    simp only [h4]
    rw [h5, ← Finset.prod_mul_distrib, ← Finset.prod_mul_distrib, Finset.mul_sum, Real.exp_sum]
    refine Finset.prod_congr rfl fun t _ => ?_
    unfold wt
    rw [← Real.exp_add, ← Real.exp_add]
    congr 1
    ring
  rw [integral_congr_ae (Eventually.of_forall h3), integral_const_mul]
  have h6 := integral_fintype_prod_eq_prod (μ := fun _ : ZMod n => tmm M)
    (f := fun (t : ZMod n) (g : Tim M) => Real.exp (-β * dis (V t) (gact g (nxt b V t))))
  rw [h6, ← Finset.prod_mul_distrib]
  rfl

/-- An integral of a function of the slices is an integral over closed chains. -/
theorem int_slices [NeZero n] (b : Bool) (H : (ZMod n → Space M) → ℝ) (hH : StronglyMeasurable H) {c : ℝ}
    (hc : ∀ V, |H V| ≤ c) :
    ∫ U, H (slices U) * Real.exp (-β * action b U) ∂links (sd n M) =
      ∫ V, H V * ∏ t, ker β (V t) (nxt b V t) ∂(Measure.pi fun _ : ZMod n => spm M) := by
  have hcont : Continuous fun U : Field (sd n M) => Real.exp (-β * action b U) :=
    Real.continuous_exp.comp (continuous_const.mul (continuous_action b))
  have h1 := glue_mp (n := n) (M := M)
  have hi : Integrable (fun p => Real.exp (-β * action b (glue p)))
      ((Measure.pi fun _ : ZMod n => spm M).prod (Measure.pi fun _ : ZMod n => tmm M)) :=
    (hcont.comp glue_cont).integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)
  have hm : StronglyMeasurable fun U : Field (sd n M) => H (slices U) * Real.exp (-β * action b U) :=
    (hH.comp_measurable slices_meas).mul hcont.stronglyMeasurable
  have h2 : ∫ U, H (slices U) * Real.exp (-β * action b U) ∂links (sd n M) =
      ∫ p, H p.1 * Real.exp (-β * action b (glue p))
        ∂((Measure.pi fun _ : ZMod n => spm M).prod (Measure.pi fun _ : ZMod n => tmm M)) := by
    rw [← h1.map_eq, integral_map glue_cont.measurable.aemeasurable hm.aestronglyMeasurable]
    simp only [slices_glue]
  have hi2 : Integrable (fun p : (ZMod n → Space M) × (ZMod n → Tim M) => H p.1 * Real.exp (-β * action b (glue p)))
      ((Measure.pi fun _ : ZMod n => spm M).prod (Measure.pi fun _ : ZMod n => tmm M)) := by
    refine Integrable.mono' (hi.const_mul c)
      ((hH.comp_measurable measurable_fst).mul (hcont.comp glue_cont).stronglyMeasurable).aestronglyMeasurable
      (Eventually.of_forall fun p => ?_)
    rw [norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_pos (Real.exp_pos _)]
    exact mul_le_mul_of_nonneg_right (hc p.1) (Real.exp_pos _).le
  rw [h2, integral_prod _ hi2]
  refine integral_congr_ae (Eventually.of_forall fun V => ?_)
  change ∫ g : ZMod n → Tim M, H V * Real.exp (-β * action b (glue (V, g))) ∂(Measure.pi fun _ : ZMod n => tmm M) =
    H V * ∏ t, ker β (V t) (nxt b V t)
  rw [integral_const_mul, time_integral]
end General

/-! ### The slices with the sides `(y, l, l)` -/

variable {y l : ℕ} [NeZero y] [NeZero l] {β : ℝ}

/-- The even part of the kernel of the transfer matrix. -/
abbrev ker0 (y l : ℕ) [NeZero y] [NeZero l] (β : ℝ) : Space ![y, l, l] → Space ![y, l, l] → ℝ :=
  half (ker β) flip 1

theorem ker0_good (hβ : 0 ≤ β) : GoodKernel (spm ![y, l, l]) (ker0 y l β) 1 :=
  half_good (ker_good (M := ![y, l, l]) hβ) flip_mp flip_flip ker_flip (Or.inl rfl)

theorem den_ker0 (hβ : 0 ≤ β) (m : ℕ) :
    Z (sd (m+2) ![y, l, l]) false β + Z (sd (m+2) ![y, l, l]) true β = 2 * loop (spm ![y, l, l]) (ker0 y l β) m := by
  have h := ker_good (M := ![y, l, l]) hβ
  have h4 : (Z (sd (m+2) ![y, l, l]) false β + 1 * Z (sd (m+2) ![y, l, l]) true β) / 2 =
      loop (spm ![y, l, l]) (half (ker β) flip 1) m := by
    rw [loop_half h flip_mp flip_flip ker_flip (Or.inl rfl) m, Z_slices hβ, Z_slices hβ]; rfl
  change _ = 2 * loop (spm ![y, l, l]) (half (ker β) flip 1) m
  linarith

theorem num_zero (hβ : 0 ≤ β) (m : ℕ) {F G : Space ![y, l, l] → ℝ} (hF : BM F) (hG : BM G)
    (hGe : ∀ V, G (flip V) = G V) :
    (∫ U, F (slices U 0) * G (slices U 0) * Real.exp (-β * action false U) ∂links (sd (m+2) ![y, l, l])) +
      (∫ U, F (slices U 0) * G (slices U 0) * Real.exp (-β * action true U) ∂links (sd (m+2) ![y, l, l])) =
    2 * loopW (spm ![y, l, l]) (ker0 y l β) (fun u => F u * G u) m := by
  have hH : StronglyMeasurable fun V : ZMod (m+2) → Space ![y, l, l] => F (V 0) * G (V 0) :=
    (hF.1.comp_measurable (measurable_pi_apply 0)).mul (hG.1.comp_measurable (measurable_pi_apply 0))
  have hHb : ∀ V : ZMod (m+2) → Space ![y, l, l], |F (V 0) * G (V 0)| ≤ hF.2.choose * hG.2.choose := fun V => by
    rw [abs_mul]
    exact mul_le_mul (hF.2.choose_spec _) (hG.2.choose_spec _) (abs_nonneg _) ((abs_nonneg _).trans (hF.2.choose_spec (V 0)))
  rw [int_slices false (fun V => F (V 0) * G (V 0)) hH hHb, int_slices true (fun V => F (V 0) * G (V 0)) hH hHb]
  have h := cycle_sum_zero (ker_good (M := ![y, l, l]) hβ) flip_mp flip_flip ker_flip m hF hG hGe
  unfold nxt
  exact h

theorem num_succ (hβ : 0 ≤ β) (m t : ℕ) (ht : t ≤ m) {F G : Space ![y, l, l] → ℝ} (hF : BM F) (hG : BM G)
    (hGe : ∀ V, G (flip V) = G V) :
    (∫ U, F (slices U 0) * G (slices U ((t+1 : ℕ) : ZMod (m+2))) * Real.exp (-β * action false U)
        ∂links (sd (m+2) ![y, l, l])) +
      (∫ U, F (slices U 0) * G (slices U ((t+1 : ℕ) : ZMod (m+2))) * Real.exp (-β * action true U)
        ∂links (sd (m+2) ![y, l, l])) =
    2 * loopFG (spm ![y, l, l]) (ker0 y l β) F G t (m - t) := by
  have hlt : t + 1 < m + 2 := by omega
  obtain ⟨q, hq1, hq2⟩ : ∃ q : ZMod (m+2), ((t+1 : ℕ) : ZMod (m+2)) = q ∧ ZMod.val q = t + 1 :=
    ⟨_, rfl, ZMod.val_cast_of_lt hlt⟩
  rw [hq1]
  have hH : StronglyMeasurable fun V : ZMod (m+2) → Space ![y, l, l] => F (V 0) * G (V q) :=
    (hF.1.comp_measurable (measurable_pi_apply 0)).mul (hG.1.comp_measurable (measurable_pi_apply q))
  have hHb : ∀ V : ZMod (m+2) → Space ![y, l, l], |F (V 0) * G (V q)| ≤ hF.2.choose * hG.2.choose := fun V => by
    rw [abs_mul]
    exact mul_le_mul (hF.2.choose_spec _) (hG.2.choose_spec _) (abs_nonneg _) ((abs_nonneg _).trans (hF.2.choose_spec (V 0)))
  rw [int_slices false (fun V => F (V 0) * G (V q)) hH hHb, int_slices true (fun V => F (V 0) * G (V q)) hH hHb]
  have h := cycle_sum (ker_good (M := ![y, l, l]) hβ) flip_mp flip_flip ker_flip m q hF hG hGe
  have hval : Fin.val (n := m+2) q = t + 1 := hq2
  have e : m + 1 - (t + 1) = m - t := by omega
  rw [hval, e] at h
  unfold loopFG
  unfold nxt
  exact h

end YMR110x
#print axioms YMR110x.int_slices
#print axioms YMR110x.den_ker0
#print axioms YMR110x.num_zero
#print axioms YMR110x.num_succ
