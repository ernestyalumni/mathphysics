import LoopRep
import LoopNorm
/-!
# YM-R110yc: paths with a pair of static charges

General measure theory, no lattice.  A step of the path is a pair `(V, g)`: the slice `V : Ω` and the links `g : Γ` to the next slice, with the
weight `κ (V, g) V'` (`WinPair.lean`).  `e₀ g`, `e₁ g` are the links at the places of the two charges.

* `hol w h`: the ordered product `h 0 * h 1 * ⋯ * h (w-1)`;
* `un`: the uniform probability measure on the 8 indices;
* `qker γ κ e₀ e₁`: the kernel with charges on `Ω × Idx`, `8 ∫ κ (V, g) W * D (e₀ g) (e₁ g) i j dg`;
* `tr`: the transport of the charges along the first `w` steps of a path;
* **`path_charge`**: the iterates of this kernel are paths with the transport of the charges.

The closed paths and the quadratic form of a loop are in `LoopForm.lean`.
-/
set_option autoImplicit false
set_option maxHeartbeats 1600000
noncomputable section
namespace YMR110x.Loop
open MeasureTheory Filter Topology Set YMR110x YMR110x.Win
open scoped BigOperators ENNReal

/-! ### The ordered product along a line -/

/-- The ordered product `h 0 * h 1 * ⋯ * h (w-1)`. -/
def hol : ℕ → (ℕ → SU2) → SU2
  | 0, _ => 1
  | w+1, h => hol w h * h w

theorem hol_succ (w : ℕ) (h : ℕ → SU2) : hol (w+1) h = hol w h * h w := rfl

theorem hol_cons (w : ℕ) (h : ℕ → SU2) : hol (w+1) h = h 0 * hol w fun i => h (i+1) := by
  induction w with
  | zero => change 1 * h 0 = h 0 * 1; rw [one_mul, mul_one]
  | succ w ih => rw [hol_succ, ih, hol_succ w fun i => h (i+1), mul_assoc]

theorem hol_congr (w : ℕ) {h h' : ℕ → SU2} (e : ∀ i, i < w → h i = h' i) : hol w h = hol w h' := by
  induction w with
  | zero => rfl
  | succ w ih => rw [hol_succ, hol_succ, ih fun i hi => e i (by omega), e w (by omega)]

theorem hol_meas {X : Type*} [MeasurableSpace X] (w : ℕ) {h : X → ℕ → SU2} (H : ∀ i, Measurable fun x => h x i) :
    Measurable fun x => hol w (h x) := by
  induction w with
  | zero => exact measurable_const
  | succ w ih => exact ih.mul (H w)

/-! ### The uniform measure on the indices -/

/-- The uniform probability measure on the 8 indices. -/
def un : Measure Idx := (8⁻¹ : ℝ≥0∞) • Measure.count

instance : IsProbabilityMeasure un := ⟨by
  have h : (Measure.count : Measure Idx) univ = 8 := by
    rw [Measure.count_apply MeasurableSet.univ]; simp
  unfold un
  rw [Measure.smul_apply, h, smul_eq_mul]
  exact ENNReal.inv_mul_cancel (by norm_num) (by norm_num)⟩

theorem int_un (f : Idx → ℝ) : ∫ i, f i ∂un = (∑ i, f i) / 8 := by
  unfold un
  rw [integral_smul_measure, integral_count, ENNReal.toReal_inv, smul_eq_mul]
  norm_num
  ring

/-! ### Finite sums in the paths -/

section Sums
variable {X : Type} [MeasurableSpace X] {ν : Measure X} {K : X → X → ℝ} {C : ℝ}

theorem BM_sum {Y ι : Type} [MeasurableSpace Y] (s : Finset ι) (c : ι → ℝ) {Φ : ι → Y → ℝ} (hΦ : ∀ k, BM (Φ k)) :
    BM fun V => ∑ k ∈ s, c k * Φ k V := by
  classical
  induction s using Finset.induction_on with
  | empty => exact ⟨by simpa using stronglyMeasurable_const, 0, fun _ => by simp⟩
  | insert a s ha ih =>
    have h := lin_BM (hΦ a) ih (c a) 1
    simpa only [Finset.sum_insert ha, one_mul] using h

variable [IsProbabilityMeasure ν]

theorem J_sum (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) (m : ℕ) {ι : Type} (s : Finset ι) (c : ι → ℝ)
    {Φ : ι → (ℕ → X) → ℝ} (hΦ : ∀ k, BM (Φ k)) (u : X) :
    J ν K m (fun V => ∑ k ∈ s, c k * Φ k V) u = ∑ k ∈ s, c k * J ν K m (Φ k) u := by
  classical
  induction s using Finset.induction_on with
  | empty =>
    have h := J_smul (ν := ν) (K := K) m (fun _ => (0:ℝ)) 0 u
    simp only [zero_mul] at h
    simp only [Finset.sum_empty]
    exact h
  | insert a s ha ih =>
    have h := J_lin (ν := ν) hK hC m (hΦ a) (BM_sum s c hΦ) (c a) 1 u
    simp only [Finset.sum_insert ha]
    rw [one_mul, ih] at h
    rw [← h]
    exact congrArg (fun Ψ => J ν K m Ψ u) (funext fun V => by rw [one_mul])
end Sums

/-! ### The kernel with charges -/

variable {Ω Γ : Type} [MeasurableSpace Ω] [MeasurableSpace Γ] {μ : Measure Ω} {γ : Measure Γ} {κ : Ω × Γ → Ω → ℝ} {C : ℝ} {e₀ e₁ : Γ → SU2}

/-- The kernel with a pair of static charges.  The factor 8 belongs to the uniform measure on the indices. -/
def qker (γ : Measure Γ) (κ : Ω × Γ → Ω → ℝ) (e₀ e₁ : Γ → SU2) (p q : Ω × Idx) : ℝ :=
  8 * ∫ g, κ (p.1, g) q.1 * D (e₀ g) (e₁ g) p.2 q.2 ∂γ

/-- The transport of the charges along the first `w` steps of a path. -/
def tr (e₀ e₁ : Γ → SU2) (w : ℕ) (V : ℕ → Ω × Γ) (i j : Idx) : ℝ :=
  D (hol w fun t => e₀ (V t).2) (hol w fun t => e₁ (V t).2) i j

omit [MeasurableSpace Ω] [MeasurableSpace Γ] in
theorem tr_zero (V : ℕ → Ω × Γ) (i j : Idx) : tr e₀ e₁ 0 V i j = if i = j then 1 else 0 := D_one i j

omit [MeasurableSpace Ω] [MeasurableSpace Γ] in
theorem tr_cons (w : ℕ) (p : Ω × Γ) (V : ℕ → Ω × Γ) (i j : Idx) :
    tr e₀ e₁ (w+1) (ncons p V) i j = ∑ k, D (e₀ p.2) (e₁ p.2) i k * tr e₀ e₁ w V k j := by
  unfold tr
  rw [hol_cons, hol_cons, D_mul]
  rfl

omit [MeasurableSpace Ω] [MeasurableSpace Γ] in
theorem tr_succ (w : ℕ) (V : ℕ → Ω × Γ) (i j : Idx) :
    tr e₀ e₁ (w+1) V i j = ∑ k, tr e₀ e₁ w V i k * D (e₀ (V w).2) (e₁ (V w).2) k j := by
  unfold tr
  rw [D_mul, hol_succ, hol_succ]

omit [MeasurableSpace Ω] [MeasurableSpace Γ] in
theorem tr_dep (w : ℕ) (i j : Idx) : Dep w fun V : ℕ → Ω × Γ => tr e₀ e₁ w V i j := by
  intro V V' h1 _
  change D _ _ i j = D _ _ i j
  rw [hol_congr w (h := fun t => e₀ (V t).2) (h' := fun t => e₀ (V' t).2) fun t ht => by rw [h1 t ht],
    hol_congr w (h := fun t => e₁ (V t).2) (h' := fun t => e₁ (V' t).2) fun t ht => by rw [h1 t ht]]

theorem D_sm {X : Type*} [MeasurableSpace X] {a b : X → SU2} (ha : Measurable a) (hb : Measurable b) (i j : Idx) :
    StronglyMeasurable fun x => D (a x) (b x) i j :=
  (D_cont i j).stronglyMeasurable.comp_measurable (ha.prodMk hb)

theorem hol_path (m₀ : Measurable e₀) (w : ℕ) : Measurable fun V : ℕ → Ω × Γ => hol w fun t => e₀ (V t).2 :=
  hol_meas w fun t => m₀.comp (measurable_snd.comp (measurable_pi_apply t))

theorem tr_BM (m₀ : Measurable e₀) (m₁ : Measurable e₁) (w : ℕ) (i j : Idx) : BM fun V : ℕ → Ω × Γ => tr e₀ e₁ w V i j :=
  ⟨D_sm (hol_path m₀ w) (hol_path m₁ w) i j, 1, fun _ => D_le _ _ _ _⟩

section Kernel
variable [IsProbabilityMeasure γ]

theorem qker_meas (h : StepKernel κ C) (m₀ : Measurable e₀) (m₁ : Measurable e₁) :
    StronglyMeasurable (Function.uncurry (qker γ κ e₀ e₁)) := by
  have h1 : StronglyMeasurable (Function.uncurry fun (p : (Ω × Idx) × (Ω × Idx)) (g : Γ) =>
      κ (p.1.1, g) p.2.1 * D (e₀ g) (e₁ g) p.1.2 p.2.2) := by
    refine StronglyMeasurable.mul ?_ ?_
    · exact h.meas.comp_measurable (((measurable_fst.comp (measurable_fst.comp measurable_fst)).prodMk measurable_snd).prodMk
        (measurable_fst.comp (measurable_snd.comp measurable_fst)))
    · -- finitely many indices
      have h2 : Measurable fun r : (Idx × Idx) × Γ => D (e₀ r.2) (e₁ r.2) r.1.1 r.1.2 :=
        measurable_from_prod_countable_right fun ij => (D_sm m₀ m₁ ij.1 ij.2).measurable
      exact (h2.comp (((measurable_snd.comp (measurable_fst.comp measurable_fst)).prodMk
        (measurable_snd.comp (measurable_snd.comp measurable_fst))).prodMk measurable_snd)).stronglyMeasurable
  exact (h1.integral_prod_right (ν := γ)).const_mul 8

omit [MeasurableSpace Ω] in
theorem qker_bound (hb : ∀ p v, |κ p v| ≤ C) (p q : Ω × Idx) : |qker γ κ e₀ e₁ p q| ≤ 8 * C := by
  unfold qker
  rw [abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 8)]
  refine mul_le_mul_of_nonneg_left (abs_integral_le fun g => ?_) (by norm_num)
  rw [abs_mul]
  have h1 := hb (p.1, g) q.1
  calc |κ (p.1, g) q.1| * |D (e₀ g) (e₁ g) p.2 q.2| ≤ C * 1 := mul_le_mul h1 (D_le _ _ _ _) (abs_nonneg _) ((abs_nonneg _).trans h1)
    _ = C := mul_one C

variable [IsProbabilityMeasure μ]

/-- The average over the first links of the paths is linear. -/
theorem avJ_sum (h : StepKernel κ C) (w : ℕ) {ι : Type} (s : Finset ι) (c : ι → ℝ) {Φ : ι → (ℕ → Ω × Γ) → ℝ} (hΦ : ∀ k, BM (Φ k)) (u : Ω) :
    av2 γ (J (μ.prod γ) (kp κ) w fun V => ∑ k ∈ s, c k * Φ k V) u = ∑ k ∈ s, c k * av2 γ (J (μ.prod γ) (kp κ) w (Φ k)) u := by
  have hb : ∀ p q : Ω × Γ, |kp κ p q| ≤ C := fun p q => h.bound p q.1
  have sl : Measurable fun g : Γ => (u, g) := measurable_const.prodMk measurable_id
  change ∫ g, J (μ.prod γ) (kp κ) w (fun V => ∑ k ∈ s, c k * Φ k V) (u, g) ∂γ = _
  simp only [J_sum (ν := μ.prod γ) (kp_meas h) hb w s c hΦ]
  rw [integral_finsetSum]
  · refine Finset.sum_congr rfl fun k _ => ?_
    rw [integral_const_mul]; rfl
  · intro k _
    have hj := J_BM (ν := μ.prod γ) (kp_meas h) hb w (hΦ k)
    exact (prob_integrable (hj.1.comp_measurable sl) fun g => hj.2.choose_spec _).const_mul _

theorem end_BM {F : Ω × Idx → ℝ} (hF : BM F) (w : ℕ) (j : Idx) : BM fun V : ℕ → Ω × Γ => F ((V w).1, j) :=
  ⟨hF.1.comp_measurable ((measurable_fst.comp (measurable_pi_apply w)).prodMk measurable_const), hF.2.choose, fun _ => hF.2.choose_spec _⟩

theorem path_BM (m₀ : Measurable e₀) (m₁ : Measurable e₁) {F : Ω × Idx → ℝ} (hF : BM F) (w w' : ℕ) (i : Idx) :
    BM fun V : ℕ → Ω × Γ => ∑ j, tr e₀ e₁ w V i j * F ((V w').1, j) := by
  have h := BM_sum (Finset.univ : Finset Idx) (fun _ => 1) (Φ := fun j (V : ℕ → Ω × Γ) => tr e₀ e₁ w V i j * F ((V w').1, j))
    fun j => (tr_BM m₀ m₁ w i j).mul (end_BM hF w' j)
  simpa only [one_mul] using h

/-- **The iterates of the kernel with charges are paths with the transport of the charges.** -/
theorem path_charge (h : StepKernel κ C) (m₀ : Measurable e₀) (m₁ : Measurable e₁) {F : Ω × Idx → ℝ} (hF : BM F) (w : ℕ) :
    ∀ (i : Idx) (u : Ω), av2 γ (J (μ.prod γ) (kp κ) w fun V => ∑ j, tr e₀ e₁ w V i j * F ((V w).1, j)) u =
      (op (μ.prod un) (qker γ κ e₀ e₁))^[w] F (u, i) := by
  have hb : ∀ p q : Ω × Γ, |kp κ p q| ≤ C := fun p q => h.bound p q.1
  have qm := qker_meas (γ := γ) h m₀ m₁
  have qb := qker_bound (γ := γ) (e₀ := e₀) (e₁ := e₁) h.bound
  induction w with
  | zero =>
    intro i u
    change ∫ g, ∑ j, tr e₀ e₁ 0 (fun _ => (u, g)) i j * F (u, j) ∂γ = F (u, i)
    have e : ∀ g : Γ, ∑ j, tr e₀ e₁ 0 (fun _ => (u, g)) i j * F (u, j) = F (u, i) := fun g => by
      simp only [tr_zero, ite_mul, one_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, if_true]
    simp only [e]
    simp
  | succ w ih =>
    intro i u
    obtain ⟨G, hGd⟩ : ∃ G, G = (op (μ.prod un) (qker γ κ e₀ e₁))^[w] F := ⟨_, rfl⟩
    have hG : BM G := by rw [hGd]; exact iter_BM' (ν := μ.prod un) qm qb hF w
    let Φ : Idx → (ℕ → Ω × Γ) → ℝ := fun k V => ∑ j, tr e₀ e₁ w V k j * F ((V w).1, j)
    have hΦ : ∀ k, BM (Φ k) := fun k => path_BM m₀ m₁ hF w w k
    have ih' : ∀ k v, ∫ g', J (μ.prod γ) (kp κ) w (Φ k) (v, g') ∂γ = G (v, k) := fun k v => by rw [hGd]; exact ih k v
    have hJ : ∀ k, BM (J (μ.prod γ) (kp κ) w (Φ k)) := fun k => J_BM (ν := μ.prod γ) (kp_meas h) hb w (hΦ k)
    -- the first step of the path
    have e1 : ∀ g, J (μ.prod γ) (kp κ) (w+1) (fun V => ∑ j, tr e₀ e₁ (w+1) V i j * F ((V (w+1)).1, j)) (u, g) =
        ∫ v, κ (u, g) v * ∑ k, D (e₀ g) (e₁ g) i k * G (v, k) ∂μ := by
      intro g
      have e2 : (fun V : ℕ → Ω × Γ => ∑ j, tr e₀ e₁ (w+1) (ncons (u, g) V) i j * F ((ncons (u, g) V (w+1)).1, j)) =
          fun V => ∑ k, D (e₀ g) (e₁ g) i k * Φ k V := by
        funext V
        change ∑ j, tr e₀ e₁ (w+1) (ncons (u, g) V) i j * F ((V w).1, j) = ∑ k, D (e₀ g) (e₁ g) i k * ∑ j, tr e₀ e₁ w V k j * F ((V w).1, j)
        simp only [tr_cons, Finset.sum_mul, Finset.mul_sum]
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun j _ => mul_assoc _ _ _
      rw [J_succ, e2]
      have e3 : ∀ q, J (μ.prod γ) (kp κ) w (fun V => ∑ k, D (e₀ g) (e₁ g) i k * Φ k V) q =
          ∑ k, D (e₀ g) (e₁ g) i k * J (μ.prod γ) (kp κ) w (Φ k) q := fun q =>
        J_sum (ν := μ.prod γ) (kp_meas h) hb w Finset.univ (fun k => D (e₀ g) (e₁ g) i k) hΦ q
      simp only [e3]
      rw [integral_prod _ (step_int (ν := μ.prod γ) (kp_meas h) hb (BM_sum Finset.univ (fun k => D (e₀ g) (e₁ g) i k) hJ) (u, g))]
      refine integral_congr_ae (Eventually.of_forall fun v => ?_)
      change ∫ g', κ (u, g) v * ∑ k, D (e₀ g) (e₁ g) i k * J (μ.prod γ) (kp κ) w (Φ k) (v, g') ∂γ = _
      rw [integral_const_mul, integral_finsetSum]
      · refine congrArg (fun z => κ (u, g) v * z) (Finset.sum_congr rfl fun k _ => ?_)
        rw [integral_const_mul, ih']
      · intro k _
        have sl : Measurable fun g' : Γ => (v, g') := measurable_const.prodMk measurable_id
        exact (prob_integrable ((hJ k).1.comp_measurable sl) fun g' => (hJ k).2.choose_spec _).const_mul _
    change ∫ g, J (μ.prod γ) (kp κ) (w+1) (fun V => ∑ j, tr e₀ e₁ (w+1) V i j * F ((V (w+1)).1, j)) (u, g) ∂γ = _
    simp only [e1]
    rw [Function.iterate_succ_apply', ← hGd]
    change _ = ∫ q, qker γ κ e₀ e₁ (u, i) q * G q ∂(μ.prod un)
    rw [integral_prod _ (step_int (ν := μ.prod un) qm qb hG (u, i))]
    simp only [int_un]
    -- the order of the two integrals
    have hD : ∀ k, StronglyMeasurable fun r : Γ × Ω => D (e₀ r.1) (e₁ r.1) i k * G (r.2, k) := fun k =>
      ((D_sm m₀ m₁ i k).comp_measurable measurable_fst).mul (hG.1.comp_measurable (measurable_snd.prodMk measurable_const))
    have hs : BM fun r : Γ × Ω => ∑ k, D (e₀ r.1) (e₁ r.1) i k * G (r.2, k) := by
      have h2 := BM_sum (Finset.univ : Finset Idx) (fun _ => 1) (Φ := fun k (r : Γ × Ω) => D (e₀ r.1) (e₁ r.1) i k * G (r.2, k))
        fun k => ⟨hD k, hG.2.choose, fun r => by
          rw [abs_mul]
          calc |D (e₀ r.1) (e₁ r.1) i k| * |G (r.2, k)| ≤ 1 * hG.2.choose :=
                mul_le_mul (D_le _ _ _ _) (hG.2.choose_spec _) (abs_nonneg _) zero_le_one
            _ = _ := one_mul _⟩
      simpa only [one_mul] using h2
    have hκ : BM fun r : Γ × Ω => κ (u, r.1) r.2 :=
      ⟨h.meas.comp_measurable ((measurable_const.prodMk measurable_fst).prodMk measurable_snd), C, fun _ => h.bound _ _⟩
    have hi : Integrable (Function.uncurry fun (g : Γ) (v : Ω) => κ (u, g) v * ∑ k, D (e₀ g) (e₁ g) i k * G (v, k)) (γ.prod μ) :=
      (hκ.mul hs).integrable
    rw [integral_integral_swap hi]
    refine integral_congr_ae (Eventually.of_forall fun v => ?_)
    change ∫ g, κ (u, g) v * ∑ k, D (e₀ g) (e₁ g) i k * G (v, k) ∂γ = (∑ k, qker γ κ e₀ e₁ (u, i) (v, k) * G (v, k)) / 8
    have e4 : ∀ g, κ (u, g) v * ∑ k, D (e₀ g) (e₁ g) i k * G (v, k) = ∑ k, κ (u, g) v * D (e₀ g) (e₁ g) i k * G (v, k) := fun g => by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun k _ => (mul_assoc _ _ _).symm
    simp only [e4]
    rw [integral_finsetSum]
    · rw [Finset.sum_div]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [integral_mul_const]
      unfold qker
      ring
    · intro k _
      have m2 : StronglyMeasurable fun g : Γ => κ (u, g) v * D (e₀ g) (e₁ g) i k :=
        (h.meas.comp_measurable ((measurable_const.prodMk measurable_id).prodMk measurable_const)).mul (D_sm m₀ m₁ i k)
      refine (prob_integrable m2 (c := C) fun g => ?_).mul_const _
      rw [abs_mul]
      have h1 := h.bound (u, g) v
      calc |κ (u, g) v| * |D (e₀ g) (e₁ g) i k| ≤ C * 1 := mul_le_mul h1 (D_le _ _ _ _) (abs_nonneg _) ((abs_nonneg _).trans h1)
        _ = C := mul_one C
end Kernel
end YMR110x.Loop
#print axioms YMR110x.Loop.path_charge
