import LoopChain
import WinState
/-!
# YM-R110yc: closed paths with charges, and the quadratic form of a loop

General measure theory, no lattice.

* `BM_idx`, `int_prod_un`: functions on `Ω × Idx` as families of functions on `Ω`;
* **`closed_charge`**: the trace of the powers of the kernel with charges is the integral over closed chains with
  `8 * a0 (hol of e₀) * a0 (hol of e₁)`;
* `lp`: the loop of two lines in the time and of a line `B` in the first and in the last slice;  **`form_lp_le`**: its quadratic form is at
  most `q ^ w` times the square of the norm, if `q` bounds the traces of the even part of the kernel with charges;
* `pp`: the product of a function of the first and of the last slice;  **`form_pp_le`**: for an odd function `p`, `|p| ≤ 1`, the same with the
  odd part of the kernel;
* **`two_class`**: an insertion with such a bound `c`, between two halves of a closed chain, is at most `c` times a trace.
-/
set_option autoImplicit false
set_option maxHeartbeats 1600000
noncomputable section
namespace YMR110x.Loop
open MeasureTheory Filter Topology Set YMR110x YMR110x.Win
open scoped BigOperators ENNReal InnerProductSpace

/-! ### Functions with an index -/

section Idx
variable {Ω : Type} [MeasurableSpace Ω]

theorem BM_idx {f : Ω × Idx → ℝ} (h : ∀ i, BM fun u => f (u, i)) : BM f := by
  refine ⟨(measurable_from_prod_countable_left fun i => (h i).1.measurable).stronglyMeasurable, ∑ i, (h i).2.choose, fun p => ?_⟩
  have h0 : ∀ i, 0 ≤ (h i).2.choose := fun i => (abs_nonneg _).trans ((h i).2.choose_spec p.1)
  exact ((h p.2).2.choose_spec p.1).trans (Finset.single_le_sum (f := fun i => (h i).2.choose) (fun i _ => h0 i) (Finset.mem_univ p.2))

theorem BM.sect {f : Ω × Idx → ℝ} (h : BM f) (i : Idx) : BM fun u => f (u, i) :=
  ⟨h.1.comp_measurable (measurable_id.prodMk measurable_const), h.2.choose, fun _ => h.2.choose_spec _⟩

variable {μ : Measure Ω} [IsProbabilityMeasure μ]

theorem int_prod_un {f : Ω × Idx → ℝ} (h : BM f) : ∫ p, f p ∂(μ.prod un) = ∫ u, (∑ i, f (u, i)) / 8 ∂μ := by
  rw [integral_prod _ h.integrable]
  exact integral_congr_ae (Eventually.of_forall fun u => int_un fun i => f (u, i))

theorem sq_BM {f : Ω → ℝ} (h : BM f) : BM fun u => f u ^ 2 := by
  have e : (fun u => f u ^ 2) = fun u => f u * f u := funext fun u => sq (f u)
  rw [e]; exact h.mul h
end Idx

/-! ### Closed paths -/

section Closed
variable {Ω Γ : Type} [MeasurableSpace Ω] [MeasurableSpace Γ] {μ : Measure Ω} {γ : Measure Γ} [IsProbabilityMeasure μ]
  [IsProbabilityMeasure γ] {κ : Ω × Γ → Ω → ℝ} {C : ℝ} {e₀ e₁ : Γ → SU2}

/-- The two lines of the charges after `n` steps. -/
def clo (e₀ e₁ : Γ → SU2) (n : ℕ) (V : ℕ → Ω × Γ) : ℝ :=
  a0 (hol n fun t => e₀ (V t).2) * a0 (hol n fun t => e₁ (V t).2)

omit [MeasurableSpace Ω] [MeasurableSpace Γ] in
theorem tr_sum (n : ℕ) (V : ℕ → Ω × Γ) : ∑ i, tr e₀ e₁ n V i i = 8 * clo e₀ e₁ n V := by
  unfold tr clo; rw [D_trace, mul_assoc]

theorem clo_BM (m₀ : Measurable e₀) (m₁ : Measurable e₁) (n : ℕ) : BM fun V : ℕ → Ω × Γ => clo e₀ e₁ n V := by
  refine ⟨((continuous_a0.stronglyMeasurable.comp_measurable (hol_path m₀ n)).mul
    (continuous_a0.stronglyMeasurable.comp_measurable (hol_path m₁ n))), 1, fun V => ?_⟩
  unfold clo
  rw [abs_mul]
  calc _ ≤ 1 * 1 := mul_le_mul (abs_a0_le _) (abs_a0_le _) (abs_nonneg _) zero_le_one
    _ = 1 := one_mul 1

/-- The weight of a last step to a fixed slice. -/
theorem last_BM (h : StepKernel κ C) (u : Ω) : BM fun p : Ω × Γ => κ p u :=
  ⟨h.meas.comp_measurable (measurable_id.prodMk measurable_const), C, fun p => h.bound p u⟩

theorem const_BM {Y : Type} [MeasurableSpace Y] {f : Y → ℝ} (hf : BM f) (c : ℝ) : BM fun V => c * f V :=
  ⟨hf.1.const_mul c, |c| * hf.2.choose, fun V => by
    rw [abs_mul]; exact mul_le_mul_of_nonneg_left (hf.2.choose_spec V) (abs_nonneg c)⟩

/-- A power of the kernel with charges, from a point to a point. -/
theorem iter_closed (h : StepKernel κ C) (m₀ : Measurable e₀) (m₁ : Measurable e₁) (m : ℕ) (u u' : Ω) (i : Idx) :
    (op (μ.prod un) (qker γ κ e₀ e₁))^[m+1] (fun p => qker γ κ e₀ e₁ p (u', i)) (u, i) =
      av2 γ (J (μ.prod γ) (kp κ) (m+1) fun V => 8 * κ (V (m+1)) u' * tr e₀ e₁ (m+2) V i i) u := by
  have qm := qker_meas (γ := γ) h m₀ m₁
  have qb := qker_bound (γ := γ) (e₀ := e₀) (e₁ := e₁) h.bound
  let F : Ω × Idx → ℝ := fun p => qker γ κ e₀ e₁ p (u', i)
  have hF : BM F := ⟨qm.comp_measurable (measurable_id.prodMk measurable_const), 8 * C, fun p => qb p (u', i)⟩
  let H : Idx → Ω × Γ → ℝ := fun j p => 8 * (κ p u' * D (e₀ p.2) (e₁ p.2) j i)
  have hH : ∀ j, BM (H j) := fun j =>
    const_BM ((last_BM h u').mul ⟨(D_sm m₀ m₁ j i).comp_measurable measurable_snd, 1, fun _ => D_le _ _ _ _⟩) 8
  have hav : ∀ j v, av2 γ (H j) v = F (v, j) := fun j v => by
    change ∫ g, 8 * (κ (v, g) u' * D (e₀ g) (e₁ g) j i) ∂γ = 8 * ∫ g, κ (v, g) u' * D (e₀ g) (e₁ g) j i ∂γ
    rw [integral_const_mul]
  have s1 := avJ_sum (μ := μ) (γ := γ) h (m+1) Finset.univ (fun _ => 1)
    (Φ := fun j (V : ℕ → Ω × Γ) => tr e₀ e₁ (m+1) V i j * F ((V (m+1)).1, j))
    (fun j => (tr_BM m₀ m₁ (m+1) i j).mul (end_BM hF (m+1) j)) u
  have s2 := avJ_sum (μ := μ) (γ := γ) h (m+1) Finset.univ (fun _ => 1)
    (Φ := fun j (V : ℕ → Ω × Γ) => tr e₀ e₁ (m+1) V i j * H j (V (m+1)))
    (fun j => (tr_BM m₀ m₁ (m+1) i j).mul (at_BM (hH j) (m+1))) u
  simp only [one_mul] at s1 s2
  have s3 : ∀ j, av2 γ (J (μ.prod γ) (kp κ) (m+1) fun V => tr e₀ e₁ (m+1) V i j * F ((V (m+1)).1, j)) u =
      av2 γ (J (μ.prod γ) (kp κ) (m+1) fun V => tr e₀ e₁ (m+1) V i j * H j (V (m+1))) u := fun j => by
    have h1 := J_avg (μ := μ) (γ := γ) h (hH j) (m+1) (tr_BM m₀ m₁ (m+1) i j) (tr_dep (m+1) i j) u
    simp only [hav] at h1
    exact h1.symm
  rw [show (op (μ.prod un) (qker γ κ e₀ e₁))^[m+1] (fun p => qker γ κ e₀ e₁ p (u', i)) (u, i) = _ from
    (path_charge (μ := μ) (γ := γ) h m₀ m₁ hF (m+1) i u).symm, s1, Finset.sum_congr rfl fun j _ => s3 j, ← s2]
  refine congrArg (fun Ψ => av2 γ (J (μ.prod γ) (kp κ) (m+1) Ψ) u) (funext fun V => ?_)
  change ∑ j, tr e₀ e₁ (m+1) V i j * (8 * (κ (V (m+1)) u' * D (e₀ (V (m+1)).2) (e₁ (V (m+1)).2) j i)) = _
  rw [tr_succ, Finset.mul_sum]
  exact Finset.sum_congr rfl fun j _ => by ring

/-- **The trace of the powers of the kernel with charges**, with a map `φ` of the slice in the last step. -/
theorem closed_charge (h : StepKernel κ C) (m₀ : Measurable e₀) (m₁ : Measurable e₁) {φ : Ω → Ω} (hφ : Measurable φ) (m : ℕ) :
    ∫ r, (op (μ.prod un) (qker γ κ e₀ e₁))^[m+1] (fun p => qker γ κ e₀ e₁ p (φ r.1, r.2)) r ∂(μ.prod un) =
      ∫ V : Fin (m+2) → Ω × Γ, (∏ s : Fin (m+1), κ (V s.castSucc) (V s.succ).1) *
        (κ (V (Fin.last (m+1))) (φ (V 0).1) * (8 * clo e₀ e₁ (m+2) (extF V))) ∂(Measure.pi fun _ => μ.prod γ) := by
  have hb : ∀ p q : Ω × Γ, |kp κ p q| ≤ C := fun p q => h.bound p q.1
  have hpm : Measurable fun V : ℕ → Ω × Γ => (V (m+1), φ (V 0).1) :=
    (measurable_pi_apply (m+1)).prodMk (hφ.comp (measurable_fst.comp (measurable_pi_apply 0)))
  have hkm : StronglyMeasurable fun V : ℕ → Ω × Γ => κ (V (m+1)) (φ (V 0).1) := h.meas.comp_measurable hpm
  have hκ : BM fun V : ℕ → Ω × Γ => κ (V (m+1)) (φ (V 0).1) := ⟨hkm, C, fun _ => h.bound _ _⟩
  let Φ : Idx → (ℕ → Ω × Γ) → ℝ := fun i V => κ (V (m+1)) (φ (V 0).1) * tr e₀ e₁ (m+2) V i i
  have hΦ : ∀ i, BM (Φ i) := fun i => hκ.mul (tr_BM m₀ m₁ (m+2) i i)
  let Ψ : (ℕ → Ω × Γ) → ℝ := fun V => κ (V (m+1)) (φ (V 0).1) * (8 * clo e₀ e₁ (m+2) V)
  have hΨ : BM Ψ := hκ.mul (const_BM (clo_BM m₀ m₁ (m+2)) 8)
  -- the integrand on the left side
  have e1 : ∀ r : Ω × Idx, (op (μ.prod un) (qker γ κ e₀ e₁))^[m+1] (fun p => qker γ κ e₀ e₁ p (φ r.1, r.2)) r =
      8 * av2 γ (J (μ.prod γ) (kp κ) (m+1) (Φ r.2)) r.1 := by
    rintro ⟨u, i⟩
    refine (iter_closed (μ := μ) (γ := γ) h m₀ m₁ m u (φ u) i).trans ?_
    change ∫ g, J (μ.prod γ) (kp κ) (m+1) (fun V => 8 * κ (V (m+1)) (φ u) * tr e₀ e₁ (m+2) V i i) (u, g) ∂γ =
      8 * ∫ g, J (μ.prod γ) (kp κ) (m+1) (Φ i) (u, g) ∂γ
    rw [← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun g => ?_)
    change _ = 8 * J (μ.prod γ) (kp κ) (m+1) (Φ i) (u, g)
    rw [← J_smul]
    refine J_congr (m+1) fun V hV => ?_
    change 8 * κ (V (m+1)) (φ u) * tr e₀ e₁ (m+2) V i i = 8 * (κ (V (m+1)) (φ (V 0).1) * tr e₀ e₁ (m+2) V i i)
    rw [hV, mul_assoc]
  have b1 : BM fun r : Ω × Idx => 8 * av2 γ (J (μ.prod γ) (kp κ) (m+1) (Φ r.2)) r.1 := BM_idx fun i =>
    const_BM (av2_BM (J_BM (ν := μ.prod γ) (kp_meas h) hb (m+1) (hΦ i))) 8
  rw [integral_congr_ae (Eventually.of_forall e1), int_prod_un b1]
  -- the right side
  have h3 := chain_J (ν := μ.prod γ) (kp_meas h) hb (m+1) _ hΨ
  have e0 : ∀ V : Fin (m+2) → Ω × Γ, extF V 0 = V 0 := fun V => extF_apply V (Nat.succ_pos _)
  have eN : ∀ V : Fin (m+2) → Ω × Γ, extF V (m+1) = V (Fin.last (m+1)) := fun V => extF_apply V (Nat.lt_succ_self _)
  have h4 : ∀ V : Fin (m+2) → Ω × Γ, Ψ (extF V) = κ (V (Fin.last (m+1))) (φ (V 0).1) * (8 * clo e₀ e₁ (m+2) (extF V)) := fun V => by
    change κ (extF V (m+1)) (φ (extF V 0).1) * _ = _
    rw [e0, eN]
  simp only [h4] at h3
  refine Eq.trans ?_ h3.symm
  rw [integral_prod _ (J_BM (ν := μ.prod γ) (kp_meas h) hb (m+1) hΨ).integrable]
  refine integral_congr_ae (Eventually.of_forall fun u => ?_)
  change (∑ i, 8 * av2 γ (J (μ.prod γ) (kp κ) (m+1) (Φ i)) u) / 8 = av2 γ (J (μ.prod γ) (kp κ) (m+1) Ψ) u
  rw [← Finset.mul_sum, mul_div_cancel_left₀ _ (by norm_num : (8:ℝ) ≠ 0)]
  have s := avJ_sum (μ := μ) (γ := γ) h (m+1) Finset.univ (fun _ => 1) hΦ u
  simp only [one_mul] at s
  rw [← s]
  refine congrArg (fun Ψ' => av2 γ (J (μ.prod γ) (kp κ) (m+1) Ψ') u) (funext fun V => ?_)
  change ∑ i, κ (V (m+1)) (φ (V 0).1) * tr e₀ e₁ (m+2) V i i = κ (V (m+1)) (φ (V 0).1) * (8 * clo e₀ e₁ (m+2) V)
  rw [← Finset.mul_sum, tr_sum]
end Closed

/-! ### The quadratic form of a loop -/

theorem a0_one' : a0 (1 : SU2) = 1 := by
  rw [a0_diag]
  change ((1 : Matrix (Fin 2) (Fin 2) ℂ) 0 0).re = 1
  simp

section Form
variable {Ω Γ : Type} [MeasurableSpace Ω] [MeasurableSpace Γ] {μ : Measure Ω} {γ : Measure Γ} [IsProbabilityMeasure μ]
  [IsProbabilityMeasure γ] {κ : Ω × Γ → Ω → ℝ} {C C' q : ℝ} {e₀ e₁ : Γ → SU2} {B : Ω → SU2} {φ : Ω → ℝ} {τ : Ω → Ω}

/-- The loop: two lines of `w` links in the time, closed by the line `B` of the last and of the first slice. -/
def lp (e₀ e₁ : Γ → SU2) (B : Ω → SU2) (w : ℕ) (V : ℕ → Ω × Γ) : ℝ :=
  a0 (hol w (fun t => e₀ (V t).2) * B (V w).1 * (hol w fun t => e₁ (V t).2)⁻¹ * (B (V 0).1)⁻¹)

omit [MeasurableSpace Ω] [MeasurableSpace Γ] in
theorem lp_eq (w : ℕ) (V : ℕ → Ω × Γ) :
    lp e₀ e₁ B w V = ∑ i, co (B (V 0).1) i / 2 * ∑ j, tr e₀ e₁ w V i j * co (B (V w).1) j := by
  unfold lp tr
  have h := co_inner (hol w (fun t => e₀ (V t).2) * B (V w).1 * (hol w fun t => e₁ (V t).2)⁻¹) (B (V 0).1)
  simp only [D_co]
  have e : ∑ i, co (B (V 0).1) i / 2 * co (hol w (fun t => e₀ (V t).2) * B (V w).1 * (hol w fun t => e₁ (V t).2)⁻¹) i =
      (∑ i, co (hol w (fun t => e₀ (V t).2) * B (V w).1 * (hol w fun t => e₁ (V t).2)⁻¹) i * co (B (V 0).1) i) / 2 := by
    rw [Finset.sum_div]; exact Finset.sum_congr rfl fun i _ => by ring
  rw [e, h]; ring

theorem lp_BM (m₀ : Measurable e₀) (m₁ : Measurable e₁) (mB : Measurable B) (w : ℕ) : BM fun V : ℕ → Ω × Γ => lp e₀ e₁ B w V := by
  refine ⟨continuous_a0.stronglyMeasurable.comp_measurable ?_, 1, fun _ => abs_a0_le _⟩
  exact (((hol_path m₀ w).mul (mB.comp (measurable_fst.comp (measurable_pi_apply w)))).mul (hol_path m₁ w).inv).mul
    (mB.comp (measurable_fst.comp (measurable_pi_apply 0))).inv

omit [MeasurableSpace Ω] [MeasurableSpace Γ] in
theorem lp_dep (w : ℕ) : Dep w fun V : ℕ → Ω × Γ => lp e₀ e₁ B w V := by
  intro V V' h1 h2
  have h0 : (V 0).1 = (V' 0).1 := by
    rcases Nat.eq_zero_or_pos w with h | h
    · rw [← h]; exact h2
    · rw [h1 0 h]
  change lp e₀ e₁ B w V = lp e₀ e₁ B w V'
  unfold lp
  rw [hol_congr w (h := fun t => e₀ (V t).2) (h' := fun t => e₀ (V' t).2) fun t ht => by rw [h1 t ht],
    hol_congr w (h := fun t => e₁ (V t).2) (h' := fun t => e₁ (V' t).2) fun t ht => by rw [h1 t ht], h2, h0]

/-- The function with values in the space of the charges that the line `B` and the function `φ` give. -/
def chf (B : Ω → SU2) (φ : Ω → ℝ) (p : Ω × Idx) : ℝ := co (B p.1) p.2 * φ p.1

theorem chf_BM (mB : Measurable B) (hφ : BM φ) : BM (chf B φ) := BM_idx fun i =>
  BM.mul (f := fun u => co (B u) i) ⟨(co_cont i).stronglyMeasurable.comp_measurable mB, 1, fun _ => co_le _ _⟩ hφ

theorem chf_norm (mB : Measurable B) (hφ : BM φ) : ∫ p, chf B φ p ^ 2 ∂(μ.prod un) = 1/4 * ∫ u, φ u ^ 2 ∂μ := by
  rw [int_prod_un (sq_BM (chf_BM mB hφ)), ← integral_const_mul]
  refine integral_congr_ae (Eventually.of_forall fun u => ?_)
  change (∑ i, (co (B u) i * φ u) ^ 2) / 8 = 1/4 * φ u ^ 2
  have h := co_inner (B u) (B u)
  rw [mul_inv_cancel, a0_one'] at h
  have e : ∑ i, (co (B u) i * φ u) ^ 2 = (∑ i, co (B u) i * co (B u) i) * φ u ^ 2 := by
    rw [Finset.sum_mul]; exact Finset.sum_congr rfl fun i _ => by ring
  rw [e, h]; ring

/-- The operator that a loop inserts. -/
theorem ins_lp (h : StepKernel κ C) (m₀ : Measurable e₀) (m₁ : Measurable e₁) (mB : Measurable B) (hφ : BM φ) (w : ℕ) (u : Ω) :
    insA μ γ κ (lp e₀ e₁ B w) w φ u =
      ∑ i, co (B u) i / 2 * (op (μ.prod un) (qker γ κ e₀ e₁))^[w] (chf B φ) (u, i) := by
  have hF := chf_BM (φ := φ) mB hφ
  let Φ : Idx → (ℕ → Ω × Γ) → ℝ := fun i V => ∑ j, tr e₀ e₁ w V i j * chf B φ ((V w).1, j)
  have hΦ : ∀ i, BM (Φ i) := fun i => path_BM m₀ m₁ hF w w i
  have h1 : ∀ g, J (μ.prod γ) (kp κ) w (fun V => lp e₀ e₁ B w V * φ (V w).1) (u, g) =
      J (μ.prod γ) (kp κ) w (fun V => ∑ i, co (B u) i / 2 * Φ i V) (u, g) := fun g =>
    J_congr w fun V hV => by
      rw [lp_eq, hV, Finset.sum_mul]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [mul_assoc, Finset.sum_mul]
      refine congrArg (fun z => co (B u) i / 2 * z) (Finset.sum_congr rfl fun j _ => ?_)
      change _ = tr e₀ e₁ w V i j * (co (B (V w).1) j * φ (V w).1)
      ring
  change ∫ g, J (μ.prod γ) (kp κ) w (fun V => lp e₀ e₁ B w V * φ (V w).1) (u, g) ∂γ = _
  simp only [h1]
  refine (avJ_sum (μ := μ) (γ := γ) h w Finset.univ (fun i => co (B u) i / 2) hΦ u).trans ?_
  exact Finset.sum_congr rfl fun i _ => congrArg (fun z => co (B u) i / 2 * z) (path_charge (μ := μ) (γ := γ) h m₀ m₁ hF w i u)

/-- The quadratic form of a loop is a quadratic form of a power of the kernel with charges. -/
theorem form_lp (h : StepKernel κ C) (m₀ : Measurable e₀) (m₁ : Measurable e₁) (mB : Measurable B) (hφ : BM φ) (w : ℕ) :
    ∫ u, φ u * insA μ γ κ (lp e₀ e₁ B w) w φ u ∂μ =
      4 * ∫ p, chf B φ p * (op (μ.prod un) (qker γ κ e₀ e₁))^[w] (chf B φ) p ∂(μ.prod un) := by
  have hF := chf_BM (φ := φ) mB hφ
  have hG := iter_BM' (ν := μ.prod un) (qker_meas (γ := γ) h m₀ m₁) (qker_bound (γ := γ) (e₀ := e₀) (e₁ := e₁) h.bound) hF w
  rw [int_prod_un (hF.mul hG), ← integral_const_mul]
  refine integral_congr_ae (Eventually.of_forall fun u => ?_)
  change φ u * insA μ γ κ (lp e₀ e₁ B w) w φ u = 4 * ((∑ i, chf B φ (u, i) * (op (μ.prod un) (qker γ κ e₀ e₁))^[w] (chf B φ) (u, i)) / 8)
  rw [ins_lp h m₀ m₁ mB hφ, Finset.mul_sum, Finset.sum_div, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  change φ u * (co (B u) i / 2 * _) = 4 * (co (B u) i * φ u * _ / 8)
  ring

/-- **The quadratic form of a loop.**  `q` bounds the traces of the powers of the even part of the kernel with charges. -/
theorem form_lp_le [MeasurableSpace.CountablyGenerated (Ω × Idx)] (h : StepKernel κ C) (m₀ : Measurable e₀) (m₁ : Measurable e₁)
    (mB : Measurable B) (hQ : GoodKernel (μ.prod un) (qker γ κ e₀ e₁) C') {τ' : Ω × Idx → Ω × Idx}
    (hτ : MeasurePreserving τ' (μ.prod un) (μ.prod un)) (h2 : ∀ p, τ' (τ' p) = p)
    (hK : ∀ p p', qker γ κ e₀ e₁ (τ' p) (τ' p') = qker γ κ e₀ e₁ p p') (hq : 0 ≤ q)
    (hT : TraceLe (μ.prod un) (half (qker γ κ e₀ e₁) τ' 1) q) (hφ : BM φ) (he : ∀ p, chf B φ (τ' p) = chf B φ p) (w : ℕ) :
    |∫ u, φ u * insA μ γ κ (lp e₀ e₁ B w) w φ u ∂μ| ≤ q^w * ∫ u, φ u ^ 2 ∂μ := by
  have hF := chf_BM (φ := φ) mB hφ
  have h1 := form_le (half_good hQ hτ h2 hK (Or.inl rfl)) hq hT hF w
  rw [(iter_even hQ hτ h2 hK hF he w).1, chf_norm mB hφ] at h1
  rw [form_lp h m₀ m₁ mB hφ, abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 4)]
  calc _ ≤ 4 * (q^w * (1/4 * ∫ u, φ u ^ 2 ∂μ)) := mul_le_mul_of_nonneg_left h1 (by norm_num)
    _ = q^w * ∫ u, φ u ^ 2 ∂μ := by ring
end Form

/-! ### A function of the first and of the last slice -/

section Pair
variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {K : Ω → Ω → ℝ} {C q s : ℝ} {τ : Ω → Ω}

/-- On functions with the sign `s` the half of the kernel is the kernel. -/
theorem op_sign (h : GoodKernel μ K C) (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u) (hK : ∀ u v, K (τ u) (τ v) = K u v)
    (hs : s = 1 ∨ s = -1) {f : Ω → ℝ} (hf : BM f) (hfs : ∀ u, f (τ u) = s * f u) :
    op μ (half K τ s) f = op μ K f ∧ ∀ u, op μ K f (τ u) = s * op μ K f u := by
  have hK' : ∀ u v, K (τ u) v = K u (τ v) := fun u v => by rw [← hK u (τ v), h2]
  have hs2 : s * s = 1 := by rcases hs with rfl | rfl <;> norm_num
  have i1 := fun u => h.section_int (hf.integrable (μ := μ)) u
  have e1 : ∀ u, ∫ v, K u (τ v) * f v ∂μ = s * op μ K f u := by
    intro u
    unfold op
    rw [← int_flip hτ h2 fun v => K u (τ v) * f v, ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun v => ?_)
    change K u (τ (τ v)) * f (τ v) = s * (K u v * f v)
    rw [h2, hfs]; ring
  have i2 : ∀ u, Integrable (fun v => K u (τ v) * f v) μ := by
    intro u
    have h5 := (hτ.integrable_comp_of_integrable (i1 u)).const_mul s
    refine h5.congr (Eventually.of_forall fun v => ?_)
    change s * (K u (τ v) * f (τ v)) = K u (τ v) * f v
    rw [hfs]; linear_combination K u (τ v) * f v * hs2
  constructor
  · funext u
    have e2 : op μ (half K τ s) f u = ∫ v, ((1/2) * (K u v * f v) + (s/2) * (K u (τ v) * f v)) ∂μ := by
      unfold op
      refine integral_congr_ae (Eventually.of_forall fun v => ?_)
      change (K u v + s * K u (τ v)) / 2 * f v = _
      ring
    rw [e2, integral_add ((i1 u).const_mul _) ((i2 u).const_mul _), integral_const_mul, integral_const_mul, e1]
    change 1/2 * op μ K f u + s/2 * (s * op μ K f u) = _
    linear_combination (1/2) * op μ K f u * hs2
  · intro u
    rw [← e1 u]
    unfold op
    exact integral_congr_ae (Eventually.of_forall fun v => by change K (τ u) v * f v = K u (τ v) * f v; rw [hK'])

theorem iter_sign (h : GoodKernel μ K C) (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u) (hK : ∀ u v, K (τ u) (τ v) = K u v)
    (hs : s = 1 ∨ s = -1) (m : ℕ) : ∀ {f : Ω → ℝ}, BM f → (∀ u, f (τ u) = s * f u) → (op μ (half K τ s))^[m] f = (op μ K)^[m] f := by
  induction m with
  | zero => intro f _ _; rfl
  | succ m ih =>
    intro f hf hfs
    obtain ⟨h3, h4⟩ := op_sign h hτ h2 hK hs hf hfs
    rw [Function.iterate_succ_apply, Function.iterate_succ_apply, h3]
    exact ih (h.op_BM hf) h4

variable {Γ : Type} [MeasurableSpace Γ] {γ : Measure Γ} [IsProbabilityMeasure γ] {κ : Ω × Γ → Ω → ℝ} {p φ : Ω → ℝ}

/-- The product of a function of the first and of the last slice. -/
def pp {Ω Γ : Type} (p : Ω → ℝ) (w : ℕ) (V : ℕ → Ω × Γ) : ℝ := p (V 0).1 * p (V w).1

theorem pp_BM (hp : BM p) (w : ℕ) : BM fun V : ℕ → Ω × Γ => pp p w V := (at_BM (fst_BM hp) 0).mul (at_BM (fst_BM hp) w)

omit [MeasurableSpace Ω] [MeasurableSpace Γ] in
theorem pp_dep (w : ℕ) : Dep w fun V : ℕ → Ω × Γ => pp p w V := by
  intro V V' h1 h2
  have h0 : (V 0).1 = (V' 0).1 := by
    rcases Nat.eq_zero_or_pos w with h | h
    · rw [← h]; exact h2
    · rw [h1 0 h]
  change p (V 0).1 * p (V w).1 = p (V' 0).1 * p (V' w).1
  rw [h0, h2]

theorem ins_pp (h : StepKernel κ C) (hp : BM p) (hφ : BM φ) (w : ℕ) (u : Ω) :
    insA μ γ κ (pp p w) w φ u = p u * (op μ (kr γ κ))^[w] (fun v => p v * φ v) u := by
  have h1 : ∀ g, J (μ.prod γ) (kp κ) w (fun V => pp p w V * φ (V w).1) (u, g) =
      p u * (op (μ.prod γ) (kp κ))^[w] (fun q : Ω × Γ => p q.1 * φ q.1) (u, g) := fun g => by
    rw [← J_point w (fun q : Ω × Γ => p q.1 * φ q.1) (u, g), ← J_smul]
    refine J_congr w fun V hV => ?_
    change p (V 0).1 * p (V w).1 * φ (V w).1 = p u * (p (V w).1 * φ (V w).1)
    rw [hV, mul_assoc]
  change ∫ g, J (μ.prod γ) (kp κ) w (fun V => pp p w V * φ (V w).1) (u, g) ∂γ = _
  simp only [h1]
  rw [integral_const_mul]
  have e2 := congrFun (av2_iter (μ := μ) (γ := γ) h (fst_BM (Γ := Γ) (hp.mul hφ)) w) u
  have e3 : av2 γ (fun q : Ω × Γ => p q.1 * φ q.1) = fun v => p v * φ v := av2_fst fun v => p v * φ v
  rw [e3] at e2
  exact congrArg (fun z => p u * z) e2

/-- **The quadratic form of a pair of odd functions.** -/
theorem form_pp_le [MeasurableSpace.CountablyGenerated Ω] (h : StepKernel κ C) {C₁ : ℝ} (hk : kr γ κ = K) (hK1 : GoodKernel μ K C₁)
    (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u) (hK : ∀ u v, K (τ u) (τ v) = K u v) (hq : 0 ≤ q)
    (hT : TraceLe μ (half K τ (-1)) q) (hp : BM p) (hp1 : ∀ u, |p u| ≤ 1) (ho : ∀ u, p (τ u) = -p u) (hφ : BM φ)
    (he : ∀ u, φ (τ u) = φ u) (w : ℕ) : |∫ u, φ u * insA μ γ κ (pp p w) w φ u ∂μ| ≤ q^w * ∫ u, φ u ^ 2 ∂μ := by
  have hf := hp.mul hφ
  have h1 := form_le (half_good hK1 hτ h2 hK (Or.inr rfl)) hq hT hf w
  rw [iter_sign hK1 hτ h2 hK (Or.inr rfl) w hf fun u => by rw [ho, he]; ring] at h1
  have e : ∫ u, φ u * insA μ γ κ (pp p w) w φ u ∂μ = ∫ u, p u * φ u * (op μ K)^[w] (fun v => p v * φ v) u ∂μ :=
    integral_congr_ae (Eventually.of_forall fun u => by
      change φ u * insA μ γ κ (pp p w) w φ u = _
      rw [ins_pp h hp hφ, hk]; ring)
  rw [e]
  refine h1.trans (mul_le_mul_of_nonneg_left ?_ (pow_nonneg hq w))
  refine integral_mono (sq_BM hf).integrable (sq_BM hφ).integrable fun u => ?_
  change (p u * φ u) ^ 2 ≤ φ u ^ 2
  rw [mul_pow]
  have h3 : p u ^ 2 ≤ 1 := by rw [← sq_abs]; exact pow_le_one₀ (abs_nonneg _) (hp1 u)
  exact mul_le_of_le_one_left (sq_nonneg _) h3
end Pair

/-! ### An insertion between two halves of a closed chain -/

section Trace
variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {k K : Ω → Ω → ℝ} {C : ℝ} {τ : Ω → Ω}

theorem op_adj (h : GoodKernel μ k C) {φ ψ : Ω → ℝ} (hφ : BM φ) (hψ : BM ψ) :
    ∫ v, φ v * op μ k ψ v ∂μ = ∫ v, op μ k φ v * ψ v ∂μ := by
  rw [int_toL hφ (h.op_BM hψ), int_toL (h.op_BM hφ) hψ, h.op_class hψ, h.op_class hφ]
  exact (h.opL_symm (toL μ φ) (toL μ ψ)).symm

/-- A power of the kernel, by its columns. -/
theorem iter_row (h : GoodKernel μ k C) (u : Ω) (n : ℕ) : ∀ {f : Ω → ℝ}, BM f →
    (op μ k)^[n+1] f u = ∫ v, (op μ k)^[n] (fun w => k w u) v * f v ∂μ := by
  induction n with
  | zero =>
    intro f _
    change ∫ v, k u v * f v ∂μ = ∫ v, k v u * f v ∂μ
    exact integral_congr_ae (Eventually.of_forall fun v => by change k u v * f v = k v u * f v; rw [h.symm])
  | succ n ih =>
    intro f hf
    rw [Function.iterate_succ_apply, ih (h.op_BM hf), op_adj h (h.iter_BM (h.col_BM u) n) hf]
    simp only [Function.iterate_succ_apply']

/-- **An insertion between two halves of a closed chain.** -/
theorem two_class (h : GoodKernel μ k C) (hkτ : ∀ u v, k (τ u) v = k u v) {w : ℕ} {a c : ℝ} {S : (Ω → ℝ) → Ω → ℝ}
    (hS : Insertion μ k τ w a S)
    (hc : ∀ φ : Ω → ℝ, BM φ → (∀ u, φ (τ u) = φ u) → |∫ u, φ u * S φ u ∂μ| ≤ c * ∫ u, φ u ^ 2 ∂μ) (n : ℕ) :
    |∫ u, (op μ k)^[n+1] (S ((op μ k)^[n] fun v => k v u)) u ∂μ| ≤ c * loop μ k (2*n) := by
  have hψ : ∀ u, BM ((op μ k)^[n] fun v => k v u) := fun u => h.iter_BM (h.col_BM u) n
  have hψe : ∀ u v, ((op μ k)^[n] fun v => k v u) (τ v) = ((op μ k)^[n] fun v => k v u) v := fun u v => by
    cases n with
    | zero => exact hkτ v u
    | succ n => exact iter_tau hkτ n _ v
  have hd : ∀ u, (op μ k)^[2*n+1] (fun v => k v u) u = ∫ v, ((op μ k)^[n] fun v => k v u) v ^ 2 ∂μ := fun u => by
    rw [show 2*n+1 = (n+1)+n by ring, Function.iterate_add_apply, iter_row h u n (hψ u)]
    exact integral_congr_ae (Eventually.of_forall fun v => (sq _).symm)
  have hp : ∀ u, |(op μ k)^[n+1] (S ((op μ k)^[n] fun v => k v u)) u| ≤ c * (op μ k)^[2*n+1] (fun v => k v u) u := fun u => by
    rw [iter_row h u n (hS.bm (hψ u)), hd]
    exact hc _ (hψ u) (hψe u)
  obtain ⟨m1, m2⟩ := iterate_kernel h (2*n+1)
  have i1 : Integrable (fun u => (op μ k)^[2*n+1] (fun v => k v u) u) μ :=
    prob_integrable (m1.comp_measurable (measurable_id.prodMk measurable_id)) fun u => m2 u u
  have i2 : Integrable (fun u => (op μ k)^[n+1] (S ((op μ k)^[n] fun v => k v u)) u) μ := by
    obtain ⟨p1, b1⟩ := h.iter_param n (fun u v => k v u) C (h.meas.comp_measurable measurable_swap) (fun u v => h.bound _ _)
    obtain ⟨p2, c2, b2⟩ := hS.par _ _ p1 b1
    obtain ⟨p3, b3⟩ := h.iter_param (n+1) _ c2 p2 b2
    exact prob_integrable (p3.comp_measurable (measurable_id.prodMk measurable_id)) fun u => b3 u u
  calc _ ≤ ∫ u, |(op μ k)^[n+1] (S ((op μ k)^[n] fun v => k v u)) u| ∂μ := abs_integral_le_integral_abs
    _ ≤ ∫ u, c * (op μ k)^[2*n+1] (fun v => k v u) u ∂μ := integral_mono i2.abs (i1.const_mul c) hp
    _ = c * loop μ k (2*n) := by rw [integral_const_mul]; rfl
end Trace
end YMR110x.Loop
#print axioms YMR110x.Loop.closed_charge
#print axioms YMR110x.Loop.form_lp_le
#print axioms YMR110x.Loop.form_pp_le
#print axioms YMR110x.Loop.two_class
