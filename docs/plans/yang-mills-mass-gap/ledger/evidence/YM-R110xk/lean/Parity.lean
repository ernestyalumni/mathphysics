import Chains
/-!
# YM-R110x: closed chains of a kernel with a symmetry, summed over the two classes

General measure theory.  `K` is a good kernel with a symmetry `τ` (`τ² = 1`, `τ` preserves the measure and the kernel), and
`half K τ 1` is its even part.  A function is even if it does not change under `τ`.

* `op_even`, `iter_even`: on even functions the operators of `K` and of `half K τ 1` agree, and they map even functions to
  even functions.
* `class_sum`: the nested iterates of `K` that start from the column `K · u` and from the column `K · (τ u)` add up to twice
  the nested iterate of `half K τ 1`, if the function between the iterates is even.
* `cycle_sum`: the closed chains with a function `F` at the point 0 and an even function `G` at the point `q`, without and
  with `τ` in the last step, add up to twice the closed chain of `half K τ 1`;  `cycle_sum_zero`, `cycle_sum_succ`: this is
  `2 * loopW` for `q = 0` and `2 * loopFG` for `q = t + 1`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped BigOperators

variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {K : Ω → Ω → ℝ} {C : ℝ} {τ : Ω → Ω}

theorem BM.mul {f g : Ω → ℝ} (hf : BM f) (hg : BM g) : BM fun w => f w * g w :=
  ⟨hf.1.mul hg.1, hf.2.choose * hg.2.choose, fun w => by
    rw [abs_mul]
    exact mul_le_mul (hf.2.choose_spec w) (hg.2.choose_spec w) (abs_nonneg _) ((abs_nonneg _).trans (hf.2.choose_spec w))⟩

/-- Nested iterates with a parameter are measurable and bounded on the diagonal. -/
theorem GoodKernel.nest_meas (h : GoodKernel μ K C) {G : Ω → ℝ} {c : ℝ} (hG : StronglyMeasurable G) (hc : ∀ u, |G u| ≤ c)
    (Φ : Ω → Ω → ℝ) (d : ℝ) (hΦ : StronglyMeasurable (Function.uncurry Φ)) (hd : ∀ u w, |Φ u w| ≤ d) (p n : ℕ) :
    StronglyMeasurable (fun u => ((op μ K)^[p] (fun w => G w * ((op μ K)^[n] (Φ u)) w)) u) ∧
      ∀ u, |((op μ K)^[p] (fun w => G w * ((op μ K)^[n] (Φ u)) w)) u| ≤ C^p * (c * (C^n * d)) := by
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  have hc0 : 0 ≤ c := (abs_nonneg _).trans (hc (Classical.arbitrary Ω))
  obtain ⟨m1, m2⟩ := h.iter_param n Φ d hΦ hd
  obtain ⟨m3, m4⟩ := h.iter_param p (fun u w => G w * ((op μ K)^[n] (Φ u)) w) (c * (C^n * d))
    ((hG.comp_measurable measurable_snd).mul m1) (fun u w => by
      rw [abs_mul]; exact mul_le_mul (hc w) (m2 u w) (abs_nonneg _) hc0)
  exact ⟨m3.comp_measurable (measurable_id.prodMk measurable_id), fun u => m4 u u⟩

section Sym
variable (h : GoodKernel μ K C) (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u)
  (hK : ∀ u v, K (τ u) (τ v) = K u v)
include h hτ h2 hK

theorem op_even {f : Ω → ℝ} (hf : BM f) (hfe : ∀ u, f (τ u) = f u) :
    op μ (half K τ 1) f = op μ K f ∧ ∀ u, op μ K f (τ u) = op μ K f u := by
  have hK' : ∀ u v, K (τ u) v = K u (τ v) := fun u v => by rw [← hK u (τ v), h2]
  have i1 := fun u => h.section_int (hf.integrable (μ := μ)) u
  have e1 : ∀ u, ∫ v, K u (τ v) * f v ∂μ = op μ K f u := by
    intro u
    unfold op
    rw [← int_flip hτ h2 fun v => K u v * f v]
    refine integral_congr_ae (Eventually.of_forall fun v => ?_)
    change K u (τ v) * f v = K u (τ v) * f (τ v)
    rw [hfe]
  have i2 : ∀ u, Integrable (fun v => K u (τ v) * f v) μ := fun u =>
    prob_integrable ((h.meas.comp_measurable (measurable_const.prodMk hτ.measurable)).mul hf.1)
      (c := C * hf.2.choose) fun v => by
        rw [abs_mul]
        exact mul_le_mul (h.bound _ _) (hf.2.choose_spec v) (abs_nonneg _) h.C_nonneg
  constructor
  · funext u
    have e : ∀ v, half K τ 1 u v * f v = (1/2) * (K u v * f v) + (1/2) * (K u (τ v) * f v) := fun v => by
      unfold half; ring
    change ∫ v, half K τ 1 u v * f v ∂μ = op μ K f u
    rw [integral_congr_ae (Eventually.of_forall e), integral_add ((i1 u).const_mul _) ((i2 u).const_mul _),
      integral_const_mul, integral_const_mul, e1 u]
    change 1/2 * op μ K f u + 1/2 * op μ K f u = op μ K f u
    ring
  · intro u
    rw [← e1 u]
    exact integral_congr_ae (Eventually.of_forall fun v => by change K (τ u) v * f v = K u (τ v) * f v; rw [hK'])

theorem iter_even {f : Ω → ℝ} (hf : BM f) (hfe : ∀ u, f (τ u) = f u) (n : ℕ) :
    (op μ (half K τ 1))^[n] f = (op μ K)^[n] f ∧ ∀ u, ((op μ K)^[n] f) (τ u) = ((op μ K)^[n] f) u := by
  induction n with
  | zero => exact ⟨rfl, hfe⟩
  | succ n ih =>
    obtain ⟨o1, o2⟩ := op_even h hτ h2 hK (h.iter_BM hf n) ih.2
    constructor
    · rw [Function.iterate_succ_apply', Function.iterate_succ_apply', ih.1, o1]
    · intro u; rw [Function.iterate_succ_apply']; exact o2 u

theorem class_sum {G : Ω → ℝ} (hG : BM G) (hGe : ∀ u, G (τ u) = G u) (p n : ℕ) (u : Ω) :
    ((op μ K)^[p] (fun w => G w * ((op μ K)^[n] (fun w' => K w' u)) w)) u +
      ((op μ K)^[p] (fun w => G w * ((op μ K)^[n] (fun w' => K w' (τ u))) w)) u =
    2 * ((op μ (half K τ 1))^[p] (fun w => G w * ((op μ (half K τ 1))^[n] (fun w' => half K τ 1 w' u)) w)) u := by
  have hK' : ∀ u v, K (τ u) v = K u (τ v) := fun u v => by rw [← hK u (τ v), h2]
  have hX := h.iter_BM (h.col_BM u) n
  have hY := h.iter_BM (h.col_BM (τ u)) n
  have ecol : (fun w' => half K τ 1 w' u) = fun w' => 1/2 * K w' u + 1/2 * K w' (τ u) := by
    funext w'; unfold half; ring
  have hcolB : BM fun w' => half K τ 1 w' u := by
    rw [ecol]
    refine ⟨((h.col_BM u).1.const_mul _).add ((h.col_BM (τ u)).1.const_mul _), C, fun w => ?_⟩
    have a1 := abs_le.1 (h.bound w u)
    have a2 := abs_le.1 (h.bound w (τ u))
    rw [abs_le]; constructor <;> linarith [a1.1, a1.2, a2.1, a2.2]
  have hcole : ∀ w, (fun w' => half K τ 1 w' u) (τ w) = (fun w' => half K τ 1 w' u) w := by
    intro w
    change half K τ 1 (τ w) u = half K τ 1 w u
    unfold half
    rw [hK' w u, hK w u]; ring
  obtain ⟨A1, A1e⟩ := iter_even h hτ h2 hK hcolB hcole n
  have A2 : (op μ K)^[n] (fun w' => half K τ 1 w' u) = fun a => 1/2 * (op μ K)^[n] (fun w' => K w' u) a +
      1/2 * (op μ K)^[n] (fun w' => K w' (τ u)) a := by
    rw [ecol]; exact h.iter_add n (1/2) (1/2) (h.col_BM u) (h.col_BM (τ u))
  have eZ : (fun w => G w * ((op μ (half K τ 1))^[n] (fun w' => half K τ 1 w' u)) w) =
      fun w => 1/2 * (G w * ((op μ K)^[n] (fun w' => K w' u)) w) + 1/2 * (G w * ((op μ K)^[n] (fun w' => K w' (τ u))) w) := by
    funext w; rw [A1, A2]; ring
  have hZB : BM fun w => G w * ((op μ (half K τ 1))^[n] (fun w' => half K τ 1 w' u)) w := by
    rw [A1]; exact hG.mul (h.iter_BM hcolB n)
  have hZe : ∀ w, (fun w => G w * ((op μ (half K τ 1))^[n] (fun w' => half K τ 1 w' u)) w) (τ w) =
      (fun w => G w * ((op μ (half K τ 1))^[n] (fun w' => half K τ 1 w' u)) w) w := by
    intro w
    change G (τ w) * ((op μ (half K τ 1))^[n] (fun w' => half K τ 1 w' u)) (τ w) =
      G w * ((op μ (half K τ 1))^[n] (fun w' => half K τ 1 w' u)) w
    rw [A1, A1e w, hGe w]
  obtain ⟨B1, -⟩ := iter_even h hτ h2 hK hZB hZe p
  have B2 : (op μ K)^[p] (fun w => G w * ((op μ (half K τ 1))^[n] (fun w' => half K τ 1 w' u)) w) =
      fun a => 1/2 * (op μ K)^[p] (fun w => G w * ((op μ K)^[n] (fun w' => K w' u)) w) a +
        1/2 * (op μ K)^[p] (fun w => G w * ((op μ K)^[n] (fun w' => K w' (τ u))) w) a := by
    rw [eZ]; exact h.iter_add p (1/2) (1/2) (hG.mul hX) (hG.mul hY)
  rw [B1, B2]
  ring

/-- The two classes of closed chains add up to twice the closed chain of the even part. -/
theorem cycle_sum (m : ℕ) (q : Fin (m+2)) {F G : Ω → ℝ} (hF : BM F) (hG : BM G) (hGe : ∀ u, G (τ u) = G u) :
    (∫ V : Fin (m+2) → Ω, F (V 0) * G (V q) * ∏ t, K (V t) (if false = true ∧ t = -1 then τ (V (t+1)) else V (t+1))
        ∂(Measure.pi fun _ : Fin (m+2) => μ)) +
      (∫ V : Fin (m+2) → Ω, F (V 0) * G (V q) * ∏ t, K (V t) (if true = true ∧ t = -1 then τ (V (t+1)) else V (t+1))
        ∂(Measure.pi fun _ : Fin (m+2) => μ)) =
    2 * ∫ u, F u * ((op μ (half K τ 1))^[(q : ℕ)] (fun w => G w * ((op μ (half K τ 1))^[m + 1 - (q : ℕ)]
      (fun w' => half K τ 1 w' u)) w)) u ∂μ := by
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  rw [cycle_ins h.meas h.bound hτ.measurable false m q hF hG, cycle_ins h.meas h.bound hτ.measurable true m q hF hG]
  simp only [Bool.false_eq_true, if_false, if_true]
  obtain ⟨hFm, cF, hcF⟩ := hF
  have hcF0 : 0 ≤ cF := (abs_nonneg _).trans (hcF (Classical.arbitrary Ω))
  obtain ⟨n1, n2⟩ := h.nest_meas hG.1 hG.2.choose_spec (fun u w => K w u) C (h.meas.comp_measurable measurable_swap)
    (fun u w => h.bound w u) (q : ℕ) (m + 1 - (q : ℕ))
  obtain ⟨n3, n4⟩ := h.nest_meas hG.1 hG.2.choose_spec (fun u w => K w (τ u)) C
    (h.meas.comp_measurable (measurable_snd.prodMk (hτ.measurable.comp measurable_fst)))
    (fun u w => h.bound w (τ u)) (q : ℕ) (m + 1 - (q : ℕ))
  have i1 : Integrable (fun u => F u * ((op μ K)^[(q : ℕ)] (fun w => G w * ((op μ K)^[m + 1 - (q : ℕ)]
      (fun w' => K w' u)) w)) u) μ :=
    prob_integrable (hFm.mul n1) (c := cF * _) fun u => by
      rw [abs_mul]; exact mul_le_mul (hcF u) (n2 u) (abs_nonneg _) hcF0
  have i2 : Integrable (fun u => F u * ((op μ K)^[(q : ℕ)] (fun w => G w * ((op μ K)^[m + 1 - (q : ℕ)]
      (fun w' => K w' (τ u))) w)) u) μ :=
    prob_integrable (hFm.mul n3) (c := cF * _) fun u => by
      rw [abs_mul]; exact mul_le_mul (hcF u) (n4 u) (abs_nonneg _) hcF0
  rw [← integral_add i1 i2, ← integral_const_mul]
  refine integral_congr_ae (Eventually.of_forall fun u => ?_)
  have hs := class_sum h hτ h2 hK hG hGe (q : ℕ) (m + 1 - (q : ℕ)) u
  change F u * _ + F u * _ = 2 * (F u * _)
  rw [← mul_add, hs]; ring

theorem cycle_sum_zero (m : ℕ) {F G : Ω → ℝ} (hF : BM F) (hG : BM G) (hGe : ∀ u, G (τ u) = G u) :
    (∫ V : Fin (m+2) → Ω, F (V 0) * G (V 0) * ∏ t, K (V t) (if false = true ∧ t = -1 then τ (V (t+1)) else V (t+1))
        ∂(Measure.pi fun _ : Fin (m+2) => μ)) +
      (∫ V : Fin (m+2) → Ω, F (V 0) * G (V 0) * ∏ t, K (V t) (if true = true ∧ t = -1 then τ (V (t+1)) else V (t+1))
        ∂(Measure.pi fun _ : Fin (m+2) => μ)) =
    2 * loopW μ (half K τ 1) (fun u => F u * G u) m := by
  rw [cycle_sum h hτ h2 hK m 0 hF hG hGe]
  unfold loopW
  congr 1
  refine integral_congr_ae (Eventually.of_forall fun u => ?_)
  change F u * (G u * ((op μ (half K τ 1))^[m + 1 - ((0 : Fin (m+2)) : ℕ)] (fun w' => half K τ 1 w' u)) u) =
    F u * G u * ((op μ (half K τ 1))^[m + 1] (fun w => half K τ 1 w u)) u
  rw [Fin.val_zero, Nat.sub_zero]; ring

theorem cycle_sum_succ (m t : ℕ) (ht : t ≤ m) {F G : Ω → ℝ} (hF : BM F) (hG : BM G) (hGe : ∀ u, G (τ u) = G u) :
    (∫ V : Fin (m+2) → Ω, F (V 0) * G (V ⟨t+1, by omega⟩) *
        ∏ s, K (V s) (if false = true ∧ s = -1 then τ (V (s+1)) else V (s+1)) ∂(Measure.pi fun _ : Fin (m+2) => μ)) +
      (∫ V : Fin (m+2) → Ω, F (V 0) * G (V ⟨t+1, by omega⟩) *
        ∏ s, K (V s) (if true = true ∧ s = -1 then τ (V (s+1)) else V (s+1)) ∂(Measure.pi fun _ : Fin (m+2) => μ)) =
    2 * loopFG μ (half K τ 1) F G t (m - t) := by
  rw [cycle_sum h hτ h2 hK m ⟨t+1, by omega⟩ hF hG hGe]
  unfold loopFG
  have e : m + 1 - (t + 1) = m - t := by omega
  change 2 * ∫ u, F u * ((op μ (half K τ 1))^[t+1] (fun w => G w * ((op μ (half K τ 1))^[m + 1 - (t + 1)]
    (fun w' => half K τ 1 w' u)) w)) u ∂μ = _
  rw [e]
end Sym

end YMR110x
#print axioms YMR110x.class_sum
#print axioms YMR110x.cycle_sum_zero
#print axioms YMR110x.cycle_sum_succ
