import InfiniteDecay
/-!
# YM-R110x: checks of the page `InfinitePage.lean`

* `PlaneState.unique`: there is at most one measure with the properties `PlaneState l β`.  So "the state on `ℤ² × (ZMod l)²`"
  is well defined.
* `PlaneState.periodic`: almost every field is periodic with the period `l` in the two small directions.  So `μ` is a measure
  on the fields on `ℤ² × (ZMod l)²`.
* `link_on`: a function of one link of the rectangle is an admitted function.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology Set

variable {l : ℕ} {β : ℝ}

theorem link_on {u v : ℕ} (f : SU2 → ℝ) {q : (Fin 4 → ℤ) × Fin 4} (hq : q ∈ rect u v) : On u v fun U => f (U q) := by
  intro U U' h
  change f (U q) = f (U' q)
  rw [h q hq]

theorem PlaneState.integral_eq (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {μ : Measure ZField} (h : PlaneState l β μ)
    {u v : ℕ} {F : ZField → ℝ} {a : ℝ} (hm : Measurable F) (ha : ∀ U, |F U| ≤ a) (hF : On u v F) :
    ∫ U, F U ∂μ = om l β F := by
  have h1 : Tendsto (fun n : ℕ => state l β n n fun U => F (unwrap U)) atTop (𝓝 (∫ U, F U ∂μ)) := by
    rw [tendsto_iff_norm_sub_tendsto_zero]
    have h2 := (err_tendsto hl).const_mul a
    rw [mul_zero] at h2
    refine squeeze_zero' (Eventually.of_forall fun n => norm_nonneg _) ?_ h2
    filter_upwards [eventually_ge_atTop (6*l), eventually_ge_atTop (4 * max u v)] with n hn1 hn2
    have h3 := h.limit u v F a hm ha hF n n (by rwa [min_self]) (by rwa [min_self])
    rw [min_self] at h3
    rw [Real.norm_eq_abs]
    refine h3.trans (le_of_eq ?_)
    unfold err; ring
  exact tendsto_nhds_unique h1 (om_tendsto hl hβ hbox hm ha hF)

/-- **The state is unique.** -/
theorem PlaneState.unique (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {μ ν : Measure ZField} (hμ : PlaneState l β μ)
    (hν : PlaneState l β ν) : μ = ν := by
  haveI := hμ.prob
  haveI := hν.prob
  refine ext_of_generate_finite (measurableCylinders fun _ : (Fin 4 → ℤ) × Fin 4 => SU2)
    (generateFrom_measurableCylinders (α := fun _ : (Fin 4 → ℤ) × Fin 4 => SU2)).symm isPiSystem_measurableCylinders ?_
    (by rw [measure_univ, measure_univ])
  intro A hA
  obtain ⟨I, S, hS, rfl⟩ := (mem_measurableCylinders _).1 hA
  have hAm : MeasurableSet (cylinder I S) :=
    MeasurableSet.cylinder (α := fun _ : (Fin 4 → ℤ) × Fin 4 => SU2) I hS
  obtain ⟨w, hw⟩ := finite_place I
  have hB : MeasurableSet (move (w : ℤ) w ⁻¹' cylinder I S) := move_meas w w hAm
  -- both measures of the moved set are the same limit
  have key : ∀ ρ : Measure ZField, PlaneState l β ρ → ρ.real (cylinder I S) =
      om l β ((move (w : ℤ) w ⁻¹' cylinder I S).indicator fun _ => 1) := by
    intro ρ hρ
    haveI := hρ.prob
    have h1 : ρ.real (move (w : ℤ) w ⁻¹' cylinder I S) = ρ.real (cylinder I S) := by
      have h2 := congrArg (fun m : Measure ZField => m.real (cylinder I S)) (hρ.inv w w)
      simp only [Measure.real] at h2 ⊢
      rw [Measure.map_apply (move_meas _ _) hAm] at h2
      exact h2
    rw [← h1, ← hρ.integral_eq hl hβ hbox (u := 2*w) (v := 2*w) (a := 1) (measurable_const.indicator hB) ?_ ?_,
      integral_indicator_const _ hB, smul_eq_mul, mul_one]
    · intro U
      by_cases hU : U ∈ move (w : ℤ) w ⁻¹' cylinder I S
      · rw [Set.indicator_of_mem hU]; simp
      · rw [Set.indicator_of_notMem hU]; simp
    · intro U U' hU
      have h3 : I.restrict (move (w : ℤ) w U) = I.restrict (move (w : ℤ) w U') := by
        funext q; exact hU _ (hw q.1 q.2)
      have e : (U ∈ move (w : ℤ) w ⁻¹' cylinder I S) = (U' ∈ move (w : ℤ) w ⁻¹' cylinder I S) := by
        rw [mem_preimage, mem_preimage, mem_cylinder, mem_cylinder, h3]
      by_cases hU2 : U ∈ move (w : ℤ) w ⁻¹' cylinder I S
      · rw [Set.indicator_of_mem hU2, Set.indicator_of_mem (e ▸ hU2)]
      · rw [Set.indicator_of_notMem hU2, Set.indicator_of_notMem (e ▸ hU2)]
  exact (measureReal_eq_measureReal_iff).1 ((key μ hμ).trans (key ν hν).symm)

/-- **Almost every field is periodic in the two small directions.** -/
theorem PlaneState.periodic (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {μ : Measure ZField} (h : PlaneState l β μ)
    (i : Fin 4) (hi : i = 2 ∨ i = 3) : ∀ᵐ U ∂μ, ∀ q : (Fin 4 → ℤ) × Fin 4, U (q.1 + Pi.single i (l : ℤ), q.2) = U q := by
  haveI := h.prob
  haveI : NeZero l := ⟨hl⟩
  rw [ae_all_iff]
  intro q
  -- the set where the field is not periodic at the link `q`, moved into the first quadrant
  set t : ℕ := (q.1 0).natAbs with ht
  set s : ℕ := (q.1 1).natAbs with hs
  set D : Set ZField := {U | U (q.1 + Pi.single i (l : ℤ), q.2) ≠ U q} with hD
  have hDm : MeasurableSet D := by
    have h1 : MeasurableSet {U : ZField | U (q.1 + Pi.single i (l : ℤ), q.2) = U q} :=
      measurableSet_eq_fun (measurable_pi_apply _) (measurable_pi_apply _)
    exact h1.compl
  have hB : MeasurableSet (move (t : ℤ) s ⁻¹' D) := move_meas t s hDm
  have h0 : ∀ j : Fin 4, j = 0 ∨ j = 1 → (Pi.single i (l : ℤ) : Fin 4 → ℤ) j = 0 := by
    rintro j (rfl | rfl) <;> rcases hi with rfl | rfl <;> rfl
  have hon : On (2*t + 1) (2*s + 1) ((move (t : ℤ) s ⁻¹' D).indicator fun _ => 1) := by
    intro U U' hU
    have hmem : ∀ z : Fin 4 → ℤ, z 0 = q.1 0 → z 1 = q.1 1 → (z + ![(t : ℤ), s, 0, 0], q.2) ∈ rect (2*t+1) (2*s+1) := by
      intro z h1 h2
      refine ⟨?_, ?_, ?_, ?_⟩
      · change 0 ≤ z 0 + (t : ℤ); omega
      · change (if q.2 = 0 then z 0 + (t : ℤ) + 1 else z 0 + (t : ℤ)) ≤ ((2*t+1 : ℕ) : ℤ)
        split_ifs <;> omega
      · change 0 ≤ z 1 + (s : ℤ); omega
      · change (if q.2 = 1 then z 1 + (s : ℤ) + 1 else z 1 + (s : ℤ)) ≤ ((2*s+1 : ℕ) : ℤ)
        split_ifs <;> omega
    have e1 : move (t : ℤ) s U q = move (t : ℤ) s U' q := hU _ (hmem q.1 rfl rfl)
    have e2 : move (t : ℤ) s U (q.1 + Pi.single i (l : ℤ), q.2) = move (t : ℤ) s U' (q.1 + Pi.single i (l : ℤ), q.2) :=
      hU _ (hmem (q.1 + Pi.single i (l : ℤ))
        (show q.1 0 + (Pi.single i (l : ℤ) : Fin 4 → ℤ) 0 = q.1 0 by rw [h0 0 (Or.inl rfl), add_zero])
        (show q.1 1 + (Pi.single i (l : ℤ) : Fin 4 → ℤ) 1 = q.1 1 by rw [h0 1 (Or.inr rfl), add_zero]))
    have e : (U ∈ move (t : ℤ) s ⁻¹' D) = (U' ∈ move (t : ℤ) s ⁻¹' D) := by
      change (move (t : ℤ) s U (q.1 + Pi.single i (l : ℤ), q.2) ≠ move (t : ℤ) s U q) =
        (move (t : ℤ) s U' (q.1 + Pi.single i (l : ℤ), q.2) ≠ move (t : ℤ) s U' q)
      rw [e1, e2]
    by_cases hU2 : U ∈ move (t : ℤ) s ⁻¹' D
    · rw [Set.indicator_of_mem hU2, Set.indicator_of_mem (e ▸ hU2)]
    · rw [Set.indicator_of_notMem hU2, Set.indicator_of_notMem (e ▸ hU2)]
  have hb : ∀ U : ZField, |((move (t : ℤ) s ⁻¹' D).indicator fun _ => (1:ℝ)) U| ≤ 1 := by
    intro U
    by_cases hU : U ∈ move (t : ℤ) s ⁻¹' D
    · rw [Set.indicator_of_mem hU]; simp
    · rw [Set.indicator_of_notMem hU]; simp
  -- on every box the function vanishes
  have hz : ∀ n : ℕ, state l β n n (fun U => ((move (t : ℤ) s ⁻¹' D).indicator fun _ => (1:ℝ)) (unwrap U)) = 0 := by
    intro n
    have hv : ∀ U : Field (bx n n l), ((move (t : ℤ) s ⁻¹' D).indicator fun _ => (1:ℝ)) (unwrap U) = 0 := by
      intro U
      refine Set.indicator_of_notMem ?_ _
      change ¬ (unwrap U (q.1 + Pi.single i (l : ℤ) + ![(t : ℤ), s, 0, 0], q.2) ≠ unwrap U (q.1 + ![(t : ℤ), s, 0, 0], q.2))
      rw [not_not]
      change U (fun j => ((q.1 j + (Pi.single i (l : ℤ) : Fin 4 → ℤ) j + (![(t : ℤ), s, 0, 0] : Fin 4 → ℤ) j : ℤ) :
          ZMod (bx n n l j)), q.2) =
        U (fun j => ((q.1 j + (![(t : ℤ), s, 0, 0] : Fin 4 → ℤ) j : ℤ) : ZMod (bx n n l j)), q.2)
      congr 2
      funext j
      rw [Int.cast_add, Int.cast_add, Int.cast_add]
      have e : (((Pi.single i (l : ℤ) : Fin 4 → ℤ) j : ℤ) : ZMod (bx n n l j)) = 0 := by
        by_cases hj : j = i
        · subst hj
          rw [Pi.single_eq_same]
          have e2 : bx n n l j = l := by rcases hi with rfl | rfl <;> rfl
          rw [e2, Int.cast_natCast, ZMod.natCast_self]
        · rw [Pi.single_eq_of_ne hj, Int.cast_zero]
      rw [e, add_zero]
    unfold state
    split_ifs with hs
    · simp only [hv, zero_mul, integral_zero, add_zero, zero_div]
    · rfl
  have h1 : om l β ((move (t : ℤ) s ⁻¹' D).indicator fun _ => (1:ℝ)) = 0 := by
    refine tendsto_nhds_unique (om_tendsto hl hβ hbox (measurable_const.indicator hB) hb hon) ?_
    simp only [hz]
    exact tendsto_const_nhds
  have h2 := h.integral_eq hl hβ hbox (measurable_const.indicator hB) hb hon
  rw [h1, integral_indicator_const _ hB, smul_eq_mul, mul_one] at h2
  have h3 : μ (move (t : ℤ) s ⁻¹' D) = 0 := (measureReal_eq_zero_iff).1 h2
  rw [← Measure.map_apply (move_meas _ _) hDm, h.inv] at h3
  exact h3

end OnePage
#print axioms OnePage.PlaneState.unique
#print axioms OnePage.PlaneState.periodic
