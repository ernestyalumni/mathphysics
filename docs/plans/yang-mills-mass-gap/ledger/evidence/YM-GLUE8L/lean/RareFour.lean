import RareMain
/-!
# YM-GLUE8L: explicit constants in dimension 4, and a control

* `rare_four`: for cells of a four-dimensional torus (at most `5⁴ - 3⁴ = 544` cells at distance exactly 2, `5⁴ = 625` within distance 2 and
  `9⁴ = 6561` within distance 4) and the influence `δ = 1/1088`, half of the threshold: `z = 13600 ^ (-446148000000)` and the rate
  `ρ = exp (-1/48960000)` are enough.  The numbers have no practical size; they show that nothing is hidden.
* `criterion_of_empty`: a field without factors (independent cells) satisfies the criterion with `δ = 0` and every `z`.  So the hypotheses can be
  satisfied.
-/
set_option autoImplicit false
noncomputable section
open MeasureTheory Finset
open scoped ENNReal

namespace Rare

theorem const_four : Const 544 625 (1/1088) (1 + 1/5440000) (1/4352) (1 + 1/5440000 * (3/2176))⁻¹ (Real.exp (1/48960000)) 68000000 := by
  obtain ⟨u, hu⟩ : ∃ u : ℝ, u = 1/5440000 := ⟨_, rfl⟩
  obtain ⟨x, hx⟩ : ∃ x : ℝ, x = u * (3/2176) := ⟨_, rfl⟩
  have x0 : 0 ≤ x := by rw [hx, hu]; norm_num
  rw [← hu, ← hx]
  refine ⟨by rw [hu]; norm_num, by norm_num, by norm_num, by positivity, inv_le_one_of_one_le₀ (by linarith), Real.one_le_exp (by norm_num),
    ?_, ?_, ?_, ?_⟩
  · have h1 : (1 + u) ^ 625 ≤ Real.exp (1/8704) := by
      calc (1 + u) ^ 625 ≤ Real.exp u ^ 625 :=
            pow_le_pow_left₀ (by rw [hu]; norm_num) (by linarith [Real.add_one_le_exp u]) _
        _ = Real.exp (1/8704) := by rw [← Real.exp_nat_mul, hu]; congr 1; norm_num
    have h2 : (1 : ℝ) - 1/4352/2 ≤ Real.exp (-(1/8704)) := by
      have := Real.one_sub_le_exp_neg (1/8704 : ℝ)
      linarith
    calc (1 + u) ^ 625 * (1 - 1/4352/2) ≤ Real.exp (1/8704) * Real.exp (-(1/8704)) := mul_le_mul h1 h2 (by norm_num) (Real.exp_pos _).le
      _ = 1 := by rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  · have e : 1 + (1 + u - 1) * (1/1088 + 2 * (1/4352)) = 1 + x := by rw [hx]; ring
    rw [e]
    exact (inv_mul_cancel₀ (by positivity)).le
  · have h1 : (1 + x) ^ 544 ≤ Real.exp (3/4 * u) := by
      calc (1 + x) ^ 544 ≤ Real.exp x ^ 544 := pow_le_pow_left₀ (by linarith) (by linarith [Real.add_one_le_exp x]) _
        _ = Real.exp (3/4 * u) := by rw [← Real.exp_nat_mul, hx]; congr 1; push_cast; ring
    have h2 : Real.exp (-(3/4 * u)) ≤ (1 + x)⁻¹ ^ 544 := by
      rw [Real.exp_neg, inv_pow]
      exact inv_anti₀ (by positivity) h1
    have h3 : Real.exp (35/36 * u) ≤ 1 + u := by
      have h4 := Real.abs_exp_sub_one_sub_id_le (x := 35/36 * u) (by rw [hu, abs_of_nonneg (by norm_num)]; norm_num)
      have h5 := (abs_le.1 h4).2
      have h6 : (35/36 * u) ^ 2 ≤ 1/36 * u := by rw [hu]; norm_num
      linarith
    calc Real.exp (1/48960000) ^ 2 = Real.exp (35/36 * u) * Real.exp (-(3/4 * u)) := by
          rw [← Real.exp_nat_mul, ← Real.exp_add, hu]; congr 1; norm_num
      _ ≤ (1 + u) * (1 + x)⁻¹ ^ 544 := mul_le_mul h3 h2 (Real.exp_pos _).le (by rw [hu]; norm_num)
  · rw [← Real.exp_nat_mul]
    have h1 : Real.log 4 ≤ ((68000000 : ℕ) : ℝ) * (1/48960000) := by
      rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]
      have := Real.log_two_lt_d9
      push_cast
      linarith
    calc (4 : ℝ) = Real.exp (Real.log 4) := (Real.exp_log (by norm_num)).symm
      _ ≤ _ := Real.exp_le_exp.2 h1

variable {V : Type} [Fintype V] [DecidableEq V] {D : Cells V} {X : V → Type} [∀ v, MeasurableSpace (X v)]

/-- **The criterion in dimension 4 with explicit constants.** -/
theorem rare_four {F : Field D X} {good : V → Finset V → Set (∀ v, X v)} (h2 : ∀ v, (D.shell v 2).card ≤ 544)
    (hb : ∀ v, (D.ball v 2).card ≤ 625) (h4 : ∀ v, (D.ball v 4).card ≤ 6561)
    (hC : Criterion F good (ENNReal.ofReal (1/1088)) (ENNReal.ofReal ((1/3400 / 4) ^ (68000000 * 6561)))) :
    Decays F (Real.exp (-(1/48960000))) := by
  intro A A' M f g hf hg hf1 hg1 hfA hgA far
  have hw : (1/3400 : ℝ) * (1 + 1/625) ^ 625 ≤ 1/1250 := by
    have e1 : (1 + 1/625 : ℝ) ^ 625 ≤ Real.exp 1 := by
      calc (1 + 1/625 : ℝ) ^ 625 ≤ Real.exp (1/625) ^ 625 :=
            pow_le_pow_left₀ (by norm_num) (by linarith [Real.add_one_le_exp (1/625 : ℝ)]) _
        _ = Real.exp 1 := by rw [← Real.exp_nat_mul]; congr 1; norm_num
    calc (1/3400 : ℝ) * (1 + 1/625) ^ 625 ≤ 1/3400 * Real.exp 1 := mul_le_mul_of_nonneg_left e1 (by norm_num)
      _ ≤ 1/1250 := by linarith [Real.exp_one_lt_d9]
  have h := decays_of_const (w := 1 + 1/625) const_four (by norm_num) h2 hb h4 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by norm_num) hw hC hf hg hf1 hg1 hfA hgA far
  refine h.trans ?_
  obtain ⟨ρ, hρ⟩ : ∃ ρ, ρ = Real.exp (-(1/48960000)) := ⟨_, rfl⟩
  have e : (Real.exp (1/48960000))⁻¹ = ρ := by rw [hρ, Real.exp_neg]
  rw [e, ← hρ]
  have ρ0 : 0 < ρ := by rw [hρ]; exact Real.exp_pos _
  have ρ1 : 1/2 ≤ ρ := by
    rw [hρ]
    have := Real.add_one_le_exp (-(1/48960000 : ℝ))
    linarith
  have k1 : (1 + 1/5440000 : ℝ) ^ A.card ≤ 2 ^ A.card := pow_le_pow_left₀ (by norm_num) (by norm_num) _
  have k2 : (1 / 2 : ℝ) ^ M ≤ ρ ^ M := pow_le_pow_left₀ (by norm_num) ρ1 M
  have k3 : (1 : ℝ) ≤ 2 ^ A.card := one_le_pow₀ (by norm_num)
  have k4 : (1 + 1/5440000 : ℝ) ^ A.card * ρ ^ M ≤ 2 ^ A.card * ρ ^ M := mul_le_mul_of_nonneg_right k1 (by positivity)
  have k5 : (1 / 2 : ℝ) ^ M ≤ 2 ^ A.card * ρ ^ M := k2.trans (le_mul_of_one_le_left (by positivity) k3)
  linarith

/-- **Control**: independent cells satisfy the hypotheses. -/
theorem criterion_of_empty (F : Field D X) (h : F.ι = ∅) (z : ℝ≥0∞) : Criterion F (fun _ _ => Set.univ) 0 z where
  meas _ _ := MeasurableSet.univ
  loc _ _ _ _ _ _ := Set.mem_univ _
  influence Q K hQ _ x _ y _ _ B hB := by
    have h1 : F.h = fun _ => 1 := by
      funext w
      rw [Field.h, h, prod_empty]
    have m1 : Measurable fun w : ∀ v, X v => B.indicator (1 : X Q → ℝ≥0∞) (w Q) := (measurable_one.indicator hB).comp (measurable_pi_apply Q)
    rw [add_zero, Field.cond, Field.cond, h1]
    simp only [mul_one]
    refine le_of_eq ?_
    congr 1
    unfold lmarginal
    refine lintegral_congr fun w => ?_
    simp only [Function.updateFinset, hQ, dite_true]
  rare N _ := by
    rcases N.eq_empty_or_nonempty with rfl | ⟨Q, hQ⟩
    · simp only [card_empty, pow_zero]
      exact (measure_mono (Set.subset_univ _)).trans (le_of_eq measure_univ)
    · have : {x : ∀ v, X v | ∀ Q ∈ N, x ∈ bad D (fun _ _ => Set.univ) Q} = ∅ := by
        ext x
        simp only [Set.mem_setOf_eq, Set.mem_empty_iff_false, iff_false]
        intro hx
        obtain ⟨K, -, -, h1⟩ := hx Q hQ
        exact h1 (Set.mem_univ _)
      rw [this, measure_empty]
      exact zero_le

end Rare
#print axioms Rare.rare_four
#print axioms Rare.criterion_of_empty
