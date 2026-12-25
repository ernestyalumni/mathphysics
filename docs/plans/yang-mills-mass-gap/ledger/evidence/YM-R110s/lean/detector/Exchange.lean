import Mathlib
/-!
# YM-R110sd, Section 4: the exchange of an observable for a weight, and the cancellation

`Ω` is a probability space, `a v` are measure preserving maps of `Ω`, `avg f` is the mean of `f` over the maps.

* **`exchange`**: if `Ψ`, `avg w` and `avg y` are invariant under the maps and `c * avg w ≤ avg y`, then
  `∫ (c * avg w / avg y) * y * Ψ = c * ∫ w * Ψ`.
* `chain`, **`cancel`**: if a function `Y` of the subsets of a finite set gets the factor `c` for every new element, then
  `Y A = c ^ |A| * Y ∅` and `∑ A, (-c) ^ |Aᶜ| * Y A = 0`.
* `mean_update`: the mean over all functions can be taken first over one of the values.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110sd
open MeasureTheory Set Function
open scoped BigOperators

section Exchange
variable {Ω V : Type*} [MeasurableSpace Ω] [MeasurableSpace V] {μ : Measure Ω} {ν : Measure V} [IsProbabilityMeasure μ]
  [IsProbabilityMeasure ν] {a : V → Ω → Ω}

/-- The mean over the maps. -/
def avg (ν : Measure V) (a : V → Ω → Ω) (f : Ω → ℝ) (ω : Ω) : ℝ := ∫ v, f (a v ω) ∂ν

/-- Bounded and measurable. -/
structure Bd (f : Ω → ℝ) : Prop where
  meas : Measurable f
  bound : ∃ K : ℝ, ∀ ω, |f ω| ≤ K

theorem Bd.mul {f g : Ω → ℝ} (hf : Bd f) (hg : Bd g) : Bd fun ω => f ω * g ω := by
  obtain ⟨K, hK⟩ := hf.bound
  obtain ⟨K', hK'⟩ := hg.bound
  refine ⟨hf.meas.mul hg.meas, K * K', fun ω => ?_⟩
  rw [abs_mul]
  exact mul_le_mul (hK ω) (hK' ω) (abs_nonneg _) ((abs_nonneg _).trans (hK ω))

theorem Bd.add {f g : Ω → ℝ} (hf : Bd f) (hg : Bd g) : Bd fun ω => f ω + g ω := by
  obtain ⟨K, hK⟩ := hf.bound
  obtain ⟨K', hK'⟩ := hg.bound
  exact ⟨hf.meas.add hg.meas, K + K', fun ω => (abs_add_le _ _).trans (add_le_add (hK ω) (hK' ω))⟩

theorem Bd.const (c : ℝ) : Bd fun _ : Ω => c := ⟨measurable_const, |c|, fun _ => le_rfl⟩

theorem Bd.sum {ι : Type*} (s : Finset ι) {f : ι → Ω → ℝ} (hf : ∀ i ∈ s, Bd (f i)) : Bd fun ω => ∑ i ∈ s, f i ω := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using Bd.const (Ω := Ω) 0
  | insert i s hi ih =>
    simp only [Finset.sum_insert hi]
    exact (hf i (Finset.mem_insert_self i s)).add (ih fun j hj => hf j (Finset.mem_insert_of_mem hj))

theorem Bd.prod {ι : Type*} (s : Finset ι) {f : ι → Ω → ℝ} (hf : ∀ i ∈ s, Bd (f i)) : Bd fun ω => ∏ i ∈ s, f i ω := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using Bd.const (Ω := Ω) 1
  | insert i s hi ih =>
    simp only [Finset.prod_insert hi]
    exact (hf i (Finset.mem_insert_self i s)).mul (ih fun j hj => hf j (Finset.mem_insert_of_mem hj))

theorem Bd.comp {Ω' : Type*} [MeasurableSpace Ω'] {f : Ω → ℝ} (hf : Bd f) {g : Ω' → Ω} (hg : Measurable g) : Bd fun ω => f (g ω) := by
  obtain ⟨K, hK⟩ := hf.bound
  exact ⟨hf.meas.comp hg, K, fun ω => hK _⟩

theorem Bd.integrable {f : Ω → ℝ} (hf : Bd f) (μ : Measure Ω) [IsFiniteMeasure μ] : Integrable f μ := by
  obtain ⟨K, hK⟩ := hf.bound
  exact Integrable.of_bound hf.meas.aestronglyMeasurable K (Filter.Eventually.of_forall hK)

theorem avg_bd (ha : Measurable (uncurry a)) {f : Ω → ℝ} (hf : Bd f) : Bd (avg ν a f) := by
  obtain ⟨K, hK⟩ := hf.bound
  refine ⟨?_, K, fun ω => ?_⟩
  · exact (StronglyMeasurable.integral_prod_left (f := fun v ω => f (a v ω)) (hf.meas.comp ha).stronglyMeasurable).measurable
  · have h := norm_integral_le_of_norm_le_const (μ := ν) (f := fun v => f (a v ω)) (C := K) (Filter.Eventually.of_forall fun v => hK _)
    rw [probReal_univ, mul_one] at h
    exact h

/-- The mean does not change the integral. -/
theorem avg_integral (ha : Measurable (uncurry a)) (hμ : ∀ v, MeasurePreserving (a v) μ μ) {f : Ω → ℝ} (hf : Bd f) :
    ∫ ω, avg ν a f ω ∂μ = ∫ ω, f ω ∂μ := by
  have h1 : Integrable (uncurry fun (ω : Ω) (v : V) => f (a v ω)) (μ.prod ν) :=
    (hf.comp (g := fun q : Ω × V => a q.2 q.1) (ha.comp measurable_swap)).integrable _
  have h2 : ∀ v, ∫ ω, f (a v ω) ∂μ = ∫ ω, f ω ∂μ := fun v => by
    rw [← integral_map (hμ v).measurable.aemeasurable hf.meas.aestronglyMeasurable, (hμ v).map_eq]
  unfold avg
  rw [integral_integral_swap h1]
  simp only [h2, integral_const, probReal_univ, one_smul]

/-- **The exchange.** -/
theorem exchange (ha : Measurable (uncurry a)) (hμ : ∀ v, MeasurePreserving (a v) μ μ) {w y Ψ : Ω → ℝ} (hw : Bd w) (hy : Bd y)
    (hΨ : Bd Ψ) (iw : ∀ v ω, avg ν a w (a v ω) = avg ν a w ω) (iy : ∀ v ω, avg ν a y (a v ω) = avg ν a y ω)
    (iΨ : ∀ v ω, Ψ (a v ω) = Ψ ω) (w0 : ∀ ω, 0 ≤ w ω) {c : ℝ} (hc : 0 ≤ c) (hle : ∀ ω, c * avg ν a w ω ≤ avg ν a y ω) :
    ∫ ω, c * avg ν a w ω / avg ν a y ω * y ω * Ψ ω ∂μ = c * ∫ ω, w ω * Ψ ω ∂μ := by
  have z0 : ∀ ω, 0 ≤ c * avg ν a w ω := fun ω => mul_nonneg hc (integral_nonneg fun v => w0 _)
  have hr : Bd fun ω => c * avg ν a w ω / avg ν a y ω := by
    refine ⟨((avg_bd ha hw).meas.const_mul c).div (avg_bd ha hy).meas, 1, fun ω => ?_⟩
    rw [abs_of_nonneg (div_nonneg (z0 ω) ((z0 ω).trans (hle ω)))]
    exact div_le_one_of_le₀ (hle ω) ((z0 ω).trans (hle ω))
  have h1 : ∀ ω, avg ν a (fun ω => c * avg ν a w ω / avg ν a y ω * y ω * Ψ ω) ω = c * avg ν a (fun ω => w ω * Ψ ω) ω := by
    intro ω
    have e1 : avg ν a (fun ω => c * avg ν a w ω / avg ν a y ω * y ω * Ψ ω) ω =
        c * avg ν a w ω / avg ν a y ω * Ψ ω * avg ν a y ω := by
      change ∫ v, c * avg ν a w (a v ω) / avg ν a y (a v ω) * y (a v ω) * Ψ (a v ω) ∂ν = _ * ∫ v, y (a v ω) ∂ν
      rw [← integral_const_mul]
      refine integral_congr_ae (Filter.Eventually.of_forall fun v => ?_)
      change c * avg ν a w (a v ω) / avg ν a y (a v ω) * y (a v ω) * Ψ (a v ω) = _
      rw [iw, iy, iΨ]; ring
    have e2 : avg ν a (fun ω => w ω * Ψ ω) ω = avg ν a w ω * Ψ ω := by
      change ∫ v, w (a v ω) * Ψ (a v ω) ∂ν = (∫ v, w (a v ω) ∂ν) * _
      rw [← integral_mul_const]
      refine integral_congr_ae (Filter.Eventually.of_forall fun v => ?_)
      change w (a v ω) * Ψ (a v ω) = _
      rw [iΨ]
    rw [e1, e2]
    by_cases h : avg ν a y ω = 0
    · have h2 : c * avg ν a w ω = 0 := le_antisymm (by rw [← h]; exact hle ω) (z0 ω)
      rw [h, mul_zero, ← mul_assoc, h2, zero_mul]
    · field_simp
  rw [← avg_integral (ν := ν) ha hμ ((hr.mul hy).mul hΨ), ← avg_integral (ν := ν) ha hμ (hw.mul hΨ), ← integral_const_mul]
  exact integral_congr_ae (Filter.Eventually.of_forall h1)
end Exchange

/-! ### The cancellation -/
section Cancel
variable {ι : Type*} [DecidableEq ι] {Y : Finset ι → ℝ} {c : ℝ}

theorem chain (h : ∀ A i, i ∉ A → Y (insert i A) = c * Y A) (A : Finset ι) : Y A = c ^ A.card * Y ∅ := by
  induction A using Finset.induction_on with
  | empty => simp
  | insert i A hi ih => rw [h A i hi, ih, Finset.card_insert_of_notMem hi, pow_succ]; ring

/-- **The cancellation.** -/
theorem cancel [Fintype ι] [Nonempty ι] (h : ∀ A i, i ∉ A → Y (insert i A) = c * Y A) :
    ∑ A : Finset ι, (-c) ^ (Fintype.card ι - A.card) * Y A = 0 := by
  have h1 : ∀ A : Finset ι, (-c) ^ (Fintype.card ι - A.card) * Y A = c ^ A.card * (-c) ^ (Fintype.card ι - A.card) * Y ∅ := by
    intro A; rw [chain h A]; ring
  rw [Finset.sum_congr rfl fun A _ => h1 A, ← Finset.sum_mul, Fintype.sum_pow_mul_eq_add_pow, add_neg_cancel,
    zero_pow Fintype.card_ne_zero, zero_mul]

/-- The sum over all functions, with one value replaced by all values. -/
theorem mean_update [Fintype ι] {C : Type*} [Fintype C] [DecidableEq C] (i : ι) (f : (ι → C) → ℝ) :
    ∑ a : ι → C, ∑ k : C, f (update a i k) = Fintype.card C * ∑ a : ι → C, f a := by
  let e : (ι → C) × C ≃ (ι → C) × C :=
    { toFun := fun q => (update q.1 i q.2, q.1 i)
      invFun := fun q => (update q.1 i q.2, q.1 i)
      left_inv := fun q => by ext <;> simp
      right_inv := fun q => by ext <;> simp }
  have h1 : ∑ q : (ι → C) × C, f (e q).1 = ∑ q : (ι → C) × C, f q.1 := Equiv.sum_comp e fun q => f q.1
  rw [Fintype.sum_prod_type, Fintype.sum_prod_type] at h1
  rw [show ∑ a : ι → C, ∑ k : C, f (update a i k) = ∑ a : ι → C, ∑ k : C, f (e (a, k)).1 from rfl, h1]
  simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  rw [Finset.mul_sum]
end Cancel
end YMR110sd
#print axioms YMR110sd.exchange
#print axioms YMR110sd.cancel
#print axioms YMR110sd.mean_update
