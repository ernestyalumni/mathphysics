import WinGap
/-!
# YM-R110xw: bounded kernels, squares and traces (no lattice)

`μ` is a probability measure on `Ω`, `S` a bounded measurable kernel (`BK`), not symmetric.

* `cs`: the inequality of Cauchy and Schwarz for bounded functions.
* `sqK μ S u v = ∫ c, S u c * S v c`: the kernel of `S Sᵀ`;  `hs μ S = ∫∫ S²`, its trace.  `sqK_good`: it is a good kernel.
* `quad_le_loop`: if `∫ φ² = 1`, then `(∫∫ φ S φ)^(2(n+2))` is at most the trace of the power `n+2` of `S Sᵀ`.
* `loop_le_hs`: the trace of an even power of `S Sᵀ` is at most that power of the trace of `S Sᵀ`.
* `pair_le`: `(∫∫ D(u,v) R(v,u))² ≤ hs D * hs R`.
* `root_limit`: if `a ^ (n+1) ≤ C * b ^ (n+1)` for all `n`, then `a ≤ b`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x.Det
open MeasureTheory Filter Topology Set YMR110x.Win
open scoped InnerProductSpace ENNReal BigOperators

theorem root_limit {a b C : ℝ} (hb : 0 ≤ b) (h : ∀ n : ℕ, a ^ (n+1) ≤ C * b ^ (n+1)) : a ≤ b := by
  by_contra hc
  rw [not_le] at hc
  have ha0 : 0 < a := hb.trans_lt hc
  rcases hb.eq_or_lt with hb0 | hb0
  · have h1 := h 0
    rw [← hb0] at h1
    simp at h1
    linarith
  have hr : 0 < a / b - 1 := by rw [sub_pos, lt_div_iff₀ hb0, one_mul]; exact hc
  obtain ⟨n, hn⟩ := exists_nat_gt (C / (a / b - 1))
  rw [div_lt_iff₀ hr] at hn
  have h2 := one_add_mul_le_pow (show (-2 : ℝ) ≤ a / b - 1 by linarith) (n+1)
  rw [add_sub_cancel] at h2
  have h3 : (a / b) ^ (n+1) ≤ C := by rw [div_pow, div_le_iff₀ (pow_pos hb0 _)]; exact h n
  push_cast at h2
  nlinarith

variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω}

/-- A bounded measurable kernel. -/
structure BK (S : Ω → Ω → ℝ) : Prop where
  meas : StronglyMeasurable (Function.uncurry S)
  bd : ∃ c, ∀ u v, |S u v| ≤ c

theorem BK.bm {S : Ω → Ω → ℝ} (h : BK S) : BM (Function.uncurry S) := ⟨h.meas, h.bd.choose, fun p => h.bd.choose_spec p.1 p.2⟩
theorem BK.row {S : Ω → Ω → ℝ} (h : BK S) (u : Ω) : BM (S u) :=
  ⟨h.meas.comp_measurable measurable_prodMk_left, h.bd.choose, fun v => h.bd.choose_spec u v⟩
theorem BK.col {S : Ω → Ω → ℝ} (h : BK S) (v : Ω) : BM fun u => S u v :=
  ⟨h.meas.comp_measurable measurable_prodMk_right, h.bd.choose, fun u => h.bd.choose_spec u v⟩
theorem BK.swap {S : Ω → Ω → ℝ} (h : BK S) : BK fun u v => S v u :=
  ⟨h.meas.comp_measurable measurable_swap, h.bd.choose, fun u v => h.bd.choose_spec v u⟩

/-- The kernel of `S Sᵀ`. -/
def sqK (μ : Measure Ω) (S : Ω → Ω → ℝ) (u v : Ω) : ℝ := ∫ c, S u c * S v c ∂μ

/-- The trace of `S Sᵀ`. -/
def hs (μ : Measure Ω) (S : Ω → Ω → ℝ) : ℝ := ∫ u, ∫ c, S u c ^ 2 ∂μ ∂μ

variable [IsProbabilityMeasure μ]

theorem BM.sq {φ : Ω → ℝ} (h : BM φ) : BM fun v => φ v ^ 2 := by
  have := BM.mul h h
  simpa only [← _root_.sq] using this

theorem int_sq {φ : Ω → ℝ} (h : BM φ) : ∫ v, φ v ^ 2 ∂μ = ‖toL μ φ‖^2 := by
  rw [← real_inner_self_eq_norm_sq, ← int_toL h h]
  simp only [_root_.sq]

theorem cs {φ ψ : Ω → ℝ} (hφ : BM φ) (hψ : BM ψ) :
    (∫ v, φ v * ψ v ∂μ)^2 ≤ (∫ v, φ v ^ 2 ∂μ) * ∫ v, ψ v ^ 2 ∂μ := by
  rw [int_toL hφ hψ, int_sq hφ, int_sq hψ, ← mul_pow, sq_le_sq, abs_of_nonneg (mul_nonneg (norm_nonneg _) (norm_nonneg _))]
  exact abs_real_inner_le_norm _ _

variable {S : Ω → Ω → ℝ}

omit [IsProbabilityMeasure μ] in
theorem sqK_diag (u : Ω) : sqK μ S u u = ∫ c, S u c ^ 2 ∂μ := by unfold sqK; simp only [_root_.sq]

omit [IsProbabilityMeasure μ] in
theorem hs_eq : ∫ u, sqK μ S u u ∂μ = hs μ S := by unfold hs; simp only [sqK_diag]

omit [IsProbabilityMeasure μ] in
theorem hs_nonneg : 0 ≤ hs μ S := integral_nonneg fun _ => integral_nonneg fun _ => sq_nonneg _

theorem sqK_good (hS : BK S) : ∃ C, GoodKernel μ (sqK μ S) C := by
  obtain ⟨c, hc⟩ := hS.bd
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  have hc0 : 0 ≤ c := (abs_nonneg _).trans (hc (Classical.arbitrary Ω) (Classical.arbitrary Ω))
  refine ⟨c * c, ⟨?_, fun u v => ?_, fun u v => ?_, fun f hf => ?_⟩⟩
  · have h1 : StronglyMeasurable (Function.uncurry fun (p : Ω × Ω) (z : Ω) => S p.1 z * S p.2 z) :=
      (hS.meas.comp_measurable ((measurable_fst.comp measurable_fst).prodMk measurable_snd)).mul
        (hS.meas.comp_measurable ((measurable_snd.comp measurable_fst).prodMk measurable_snd))
    exact h1.integral_prod_right (ν := μ)
  · exact abs_integral_le fun z => by
      rw [abs_mul]; exact mul_le_mul (hc _ _) (hc _ _) (abs_nonneg _) hc0
  · unfold sqK; exact integral_congr_ae (Eventually.of_forall fun z => mul_comm _ _)
  · -- positivity
    set ψ : Ω → ℝ := fun z => ∫ v, S v z * f v ∂μ with hψ
    have hfm : AEStronglyMeasurable (fun p : Ω × Ω => f p.1) (μ.prod μ) := hf.aestronglyMeasurable.comp_fst
    have hSf : ∀ z, Integrable (fun v => S v z * f v) μ := fun z =>
      Integrable.mono' (hf.norm.const_mul c) ((hS.col z).1.aestronglyMeasurable.mul hf.aestronglyMeasurable)
        (Eventually.of_forall fun v => by rw [norm_mul]; exact mul_le_mul_of_nonneg_right (hc v z) (norm_nonneg _))
    have hψb : ∀ z, |ψ z| ≤ c * ∫ v, ‖f v‖ ∂μ := fun z => by
      rw [← integral_const_mul]
      refine (norm_integral_le_integral_norm _).trans (integral_mono (hSf z).norm (hf.norm.const_mul c) fun v => ?_)
      change ‖S v z * f v‖ ≤ c * ‖f v‖
      rw [norm_mul]; exact mul_le_mul_of_nonneg_right (hc v z) (norm_nonneg _)
    have hψm : AEStronglyMeasurable ψ μ := by
      have h1 : AEStronglyMeasurable (fun p : Ω × Ω => S p.2 p.1 * f p.2) (μ.prod μ) :=
        (hS.meas.comp_measurable measurable_swap).aestronglyMeasurable.mul hf.aestronglyMeasurable.comp_snd
      exact h1.integral_prod_right'
    -- the inner double integral
    have e1 : ∀ u, ∫ v, f u * sqK μ S u v * f v ∂μ = ∫ z, f u * S u z * ψ z ∂μ := by
      intro u
      have h2 : ∀ v, f u * sqK μ S u v * f v = ∫ z, f u * S u z * (S v z * f v) ∂μ := fun v => by
        unfold sqK
        rw [← integral_const_mul, ← integral_mul_const]
        exact integral_congr_ae (Eventually.of_forall fun z => by ring)
      simp only [h2]
      rw [integral_integral_swap]
      · refine integral_congr_ae (Eventually.of_forall fun z => ?_)
        change ∫ v, f u * S u z * (S v z * f v) ∂μ = f u * S u z * ψ z
        rw [integral_const_mul]
      · refine Integrable.mono' (g := fun p : Ω × Ω => |f u| * c * (c * ‖f p.1‖))
          (((hf.norm.comp_fst μ).const_mul c).const_mul _) ?_ (Eventually.of_forall fun p => ?_)
        · exact (((hS.row u).1.comp_measurable measurable_snd).const_mul (f u)).aestronglyMeasurable.mul
            (hS.meas.aestronglyMeasurable.mul hfm)
        · change ‖f u * S u p.2 * (S p.1 p.2 * f p.1)‖ ≤ _
          rw [norm_mul, norm_mul, norm_mul]
          exact mul_le_mul (mul_le_mul_of_nonneg_left (hc _ _) (abs_nonneg _))
            (mul_le_mul_of_nonneg_right (hc _ _) (norm_nonneg _)) (by positivity) (by positivity)
    simp only [e1]
    rw [integral_integral_swap]
    · refine integral_nonneg fun z => ?_
      change 0 ≤ ∫ u, f u * S u z * ψ z ∂μ
      rw [integral_mul_const]
      have h3 : ∫ u, f u * S u z ∂μ = ψ z := integral_congr_ae (Eventually.of_forall fun v => mul_comm _ _)
      rw [h3]; exact mul_self_nonneg _
    · refine Integrable.mono' (g := fun p : Ω × Ω => ‖f p.1‖ * (c * (c * ∫ v, ‖f v‖ ∂μ))) ((hf.norm.comp_fst μ).mul_const _) ?_
        (Eventually.of_forall fun p => ?_)
      · exact (hfm.mul hS.meas.aestronglyMeasurable).mul hψm.comp_snd
      · change ‖f p.1 * S p.1 p.2 * ψ p.2‖ ≤ _
        rw [norm_mul, norm_mul, mul_assoc]
        exact mul_le_mul_of_nonneg_left (mul_le_mul (hc _ _) (hψb _) (abs_nonneg _) hc0) (norm_nonneg _)

theorem sqK_sq_le (hS : BK S) (u v : Ω) : sqK μ S u v ^ 2 ≤ sqK μ S u u * sqK μ S v v := by
  rw [sqK_diag, sqK_diag]; exact cs (hS.row u) (hS.row v)

theorem loop_zero_le (hS : BK S) : loop μ (sqK μ S) 0 ≤ hs μ S ^ 2 := by
  obtain ⟨C, h⟩ := sqK_good (μ := μ) hS
  have hd : BM fun u => sqK μ S u u :=
    ⟨h.meas.comp_measurable (measurable_id.prodMk measurable_id), C, fun u => h.bound u u⟩
  have hK : BK (sqK μ S) := ⟨h.meas, C, h.bound⟩
  have e : loop μ (sqK μ S) 0 = ∫ u, ∫ w, sqK μ S u w ^ 2 ∂μ ∂μ := by
    unfold loop op
    refine integral_congr_ae (Eventually.of_forall fun u => ?_)
    change ∫ w, sqK μ S u w * sqK μ S w u ∂μ = _
    exact integral_congr_ae (Eventually.of_forall fun w => by
      change sqK μ S u w * sqK μ S w u = sqK μ S u w ^ 2
      rw [h.symm w u, _root_.sq])
  rw [e, ← hs_eq (μ := μ) (S := S), _root_.sq, ← integral_mul_const]
  refine integral_mono ?_ ((hd.integrable).mul_const _) fun u => ?_
  · have h1 : StronglyMeasurable (Function.uncurry fun (u w : Ω) => sqK μ S u w ^ 2) := h.meas.pow 2
    exact prob_integrable (h1.integral_prod_right (ν := μ)) (c := C^2) fun u => abs_integral_le fun w => by
      rw [abs_pow]; exact pow_le_pow_left₀ (abs_nonneg _) (h.bound u w) 2
  · change ∫ w, sqK μ S u w ^ 2 ∂μ ≤ sqK μ S u u * ∫ w, sqK μ S w w ∂μ
    rw [← integral_const_mul]
    exact integral_mono (BM.sq (hK.row u)).integrable (hd.integrable.const_mul _) fun w => sqK_sq_le hS u w

/-- The trace of an even power is at most the power of the trace. -/
theorem loop_le_hs [MeasurableSpace.CountablyGenerated Ω] (hS : BK S) (m : ℕ) :
    loop μ (sqK μ S) (2*m) ≤ hs μ S ^ (2*(m+1)) := by
  obtain ⟨C, h⟩ := sqK_good (μ := μ) hS
  obtain ⟨ι, b, lam, hb, hpos, hs2, htr⟩ := h.eigen
  have h0 := htr 0
  have h2 : loop μ (sqK μ S) 0 ≤ hs μ S ^ 2 := loop_zero_le hS
  have hle : ∀ j, lam j ^ 2 ≤ loop μ (sqK μ S) 0 := fun j => le_hasSum h0 j fun i _ => pow_nonneg (hpos i) _
  have h00 : 0 ≤ loop μ (sqK μ S) 0 := h0.nonneg fun j => pow_nonneg (hpos j) _
  have h3 : loop μ (sqK μ S) (2*m) ≤ loop μ (sqK μ S) 0 ^ m * loop μ (sqK μ S) 0 := by
    refine hasSum_le (fun j => ?_) (htr (2*m)) (h0.mul_left _)
    calc lam j ^ (2*m+2) = (lam j ^ 2) ^ m * lam j ^ (0+2) := by rw [← pow_mul, ← pow_add]
      _ ≤ loop μ (sqK μ S) 0 ^ m * lam j ^ (0+2) :=
          mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (sq_nonneg _) (hle j) m) (pow_nonneg (hpos j) _)
  calc loop μ (sqK μ S) (2*m) ≤ loop μ (sqK μ S) 0 ^ (m+1) := by rw [pow_succ]; exact h3
    _ ≤ (hs μ S ^ 2) ^ (m+1) := pow_le_pow_left₀ h00 h2 _
    _ = hs μ S ^ (2*(m+1)) := by rw [← pow_mul]

/-- A quadratic form of `S` against the traces of the powers of `S Sᵀ`. -/
theorem quad_le_loop [MeasurableSpace.CountablyGenerated Ω] (hS : BK S) {φ : Ω → ℝ} (hφ : BM φ) (h1 : ∫ v, φ v ^ 2 ∂μ = 1)
    (n : ℕ) : (∫ u, ∫ v, φ u * S u v * φ v ∂μ ∂μ) ^ (2*(n+2)) ≤ loop μ (sqK μ S) n := by
  obtain ⟨c, hc⟩ := hS.bd
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  have hc0 : 0 ≤ c := (abs_nonneg _).trans (hc (Classical.arbitrary Ω) (Classical.arbitrary Ω))
  obtain ⟨C, h⟩ := sqK_good (μ := μ) hS
  obtain ⟨d, hd⟩ := hφ.2
  have hd0 : 0 ≤ d := (abs_nonneg _).trans (hd (Classical.arbitrary Ω))
  set x := ∫ u, ∫ v, φ u * S u v * φ v ∂μ ∂μ with hx
  -- the function `Sᵀ φ`
  set ψ : Ω → ℝ := fun z => ∫ u, φ u * S u z ∂μ with hψ
  have hψm : StronglyMeasurable ψ := by
    have h2 : StronglyMeasurable (Function.uncurry fun (z u : Ω) => φ u * S u z) :=
      (hφ.1.comp_measurable measurable_snd).mul (hS.meas.comp_measurable measurable_swap)
    exact h2.integral_prod_right (ν := μ)
  have hψb : ∀ z, |ψ z| ≤ d * c := fun z => abs_integral_le fun u => by
    rw [abs_mul]; exact mul_le_mul (hd u) (hc u z) (abs_nonneg _) hd0
  have hψB : BM ψ := ⟨hψm, d * c, hψb⟩
  have m3 : StronglyMeasurable (Function.uncurry fun (u v : Ω) => φ u * S u v * φ v) :=
    ((hφ.1.comp_measurable measurable_fst).mul hS.meas).mul (hφ.1.comp_measurable measurable_snd)
  have b3 : ∀ u v, |φ u * S u v * φ v| ≤ d * c * d := fun u v => by
    rw [abs_mul, abs_mul]
    exact mul_le_mul (mul_le_mul (hd u) (hc u v) (abs_nonneg _) hd0) (hd v) (abs_nonneg _) (mul_nonneg hd0 hc0)
  have e1 : x = ∫ z, ψ z * φ z ∂μ := by
    rw [hx, integral_integral_swap (prob_integrable (μ := μ.prod μ) m3 fun p => b3 p.1 p.2)]
    exact integral_congr_ae (Eventually.of_forall fun z => integral_mul_const _ _)
  have h4 : x^2 ≤ ∫ z, ψ z ^ 2 ∂μ := by
    have h5 := cs (μ := μ) hψB hφ
    rw [h1, mul_one, ← e1] at h5; exact h5
  -- `∫ ψ² = ⟪φ, S Sᵀ φ⟫`
  have e2 : ∫ z, ψ z ^ 2 ∂μ = ∫ u, φ u * op μ (sqK μ S) φ u ∂μ := by
    have m6 : StronglyMeasurable (Function.uncurry fun (z u : Ω) => φ u * S u z * ψ z) :=
      ((hφ.1.comp_measurable measurable_snd).mul (hS.meas.comp_measurable measurable_swap)).mul
        (hψm.comp_measurable measurable_fst)
    have b6 : ∀ z u, |φ u * S u z * ψ z| ≤ d * c * (d * c) := fun z u => by
      rw [abs_mul, abs_mul]
      exact mul_le_mul (mul_le_mul (hd u) (hc u z) (abs_nonneg _) hd0) (hψb z) (abs_nonneg _) (mul_nonneg hd0 hc0)
    calc ∫ z, ψ z ^ 2 ∂μ = ∫ z, ∫ u, φ u * S u z * ψ z ∂μ ∂μ :=
          integral_congr_ae (Eventually.of_forall fun z => by
            change ψ z ^ 2 = ∫ u, φ u * S u z * ψ z ∂μ
            rw [integral_mul_const, _root_.sq])
      _ = ∫ u, ∫ z, φ u * S u z * ψ z ∂μ ∂μ :=
          integral_integral_swap (prob_integrable (μ := μ.prod μ) m6 fun p => b6 p.1 p.2)
      _ = ∫ u, φ u * op μ (sqK μ S) φ u ∂μ := by
          refine integral_congr_ae (Eventually.of_forall fun u => ?_)
          change ∫ z, φ u * S u z * ψ z ∂μ = φ u * ∫ v, sqK μ S u v * φ v ∂μ
          rw [← integral_const_mul]
          have m7 : StronglyMeasurable (Function.uncurry fun (v z : Ω) => φ u * (S u z * S v z) * φ v) :=
            ((((hS.row u).1.comp_measurable measurable_snd).mul hS.meas).const_mul _).mul (hφ.1.comp_measurable measurable_fst)
          have b7 : ∀ v z, |φ u * (S u z * S v z) * φ v| ≤ d * (c * c) * d := fun v z => by
            rw [abs_mul, abs_mul, abs_mul]
            exact mul_le_mul (mul_le_mul (hd u) (mul_le_mul (hc _ _) (hc _ _) (abs_nonneg _) hc0) (by positivity) hd0)
              (hd v) (abs_nonneg _) (by positivity)
          calc ∫ z, φ u * S u z * ψ z ∂μ = ∫ z, ∫ v, φ u * (S u z * S v z) * φ v ∂μ ∂μ :=
                integral_congr_ae (Eventually.of_forall fun z => by
                  change φ u * S u z * (∫ v, φ v * S v z ∂μ) = _
                  rw [← integral_const_mul]
                  exact integral_congr_ae (Eventually.of_forall fun v => by ring))
            _ = ∫ v, ∫ z, φ u * (S u z * S v z) * φ v ∂μ ∂μ :=
                (integral_integral_swap (prob_integrable (μ := μ.prod μ) m7 fun p => b7 p.1 p.2)).symm
            _ = ∫ v, φ u * (sqK μ S u v * φ v) ∂μ := integral_congr_ae (Eventually.of_forall fun v => by
                  change ∫ z, φ u * (S u z * S v z) * φ v ∂μ = φ u * (sqK μ S u v * φ v)
                  rw [integral_mul_const, integral_const_mul]; unfold sqK; ring)
  -- the largest eigenvalue
  obtain ⟨ι, b, lam, hb, hpos, hs2, htr⟩ := h.eigen
  have hn : ‖toL μ φ‖ = 1 := by
    have h6 := int_sq (μ := μ) hφ
    rw [h1] at h6
    exact (pow_eq_one_iff_of_nonneg (norm_nonneg _) two_ne_zero).1 h6.symm
  have hι : Nonempty ι := by
    by_contra hE
    rw [not_nonempty_iff] at hE
    have h7 := b.hasSum_inner_mul_inner (toL μ φ) (toL μ φ)
    rw [real_inner_self_eq_norm_sq, hn] at h7
    have h8 := h7.unique (hasSum_empty)
    norm_num at h8
  obtain ⟨top, htop⟩ : ∃ top, ∀ j, lam j ≤ lam top := by
    by_cases hj : ∃ j, lam j ≠ 0
    · obtain ⟨j0, hj0⟩ := hj
      obtain ⟨top, hsp⟩ := top_exists' hpos hs2 hj0
      exact ⟨top, hsp.le_top⟩
    · push Not at hj
      exact ⟨Classical.choice hι, fun j => by rw [hj, hj]⟩
  have h9 : ∫ u, φ u * op μ (sqK μ S) φ u ∂μ ≤ lam top := by
    rw [int_toL hφ (h.op_BM hφ), h.op_class hφ]
    have h10 := norm_le_top b h.opL lam hb h.opL_symm hpos top htop (toL μ φ)
    calc ⟪toL μ φ, h.opL (toL μ φ)⟫_ℝ ≤ ‖toL μ φ‖ * ‖h.opL (toL μ φ)‖ := real_inner_le_norm _ _
      _ ≤ 1 * (lam top * 1) := by rw [hn] at h10 ⊢; exact mul_le_mul_of_nonneg_left h10 zero_le_one
      _ = lam top := by ring
  have h11 : x^2 ≤ lam top := h4.trans (by rw [e2]; exact h9)
  calc x ^ (2*(n+2)) = (x^2)^(n+2) := pow_mul _ _ _
    _ ≤ lam top ^ (n+2) := pow_le_pow_left₀ (sq_nonneg _) h11 _
    _ ≤ loop μ (sqK μ S) n := le_hasSum (htr n) top fun i _ => pow_nonneg (hpos i) _

/-- The inequality of Cauchy and Schwarz for the trace of a product of two kernels. -/
theorem pair_le {D R : Ω → Ω → ℝ} (hD : BK D) (hR : BK R) :
    (∫ u, ∫ v, D u v * R v u ∂μ ∂μ) ^ 2 ≤ hs μ D * hs μ R := by
  have hR' := hR.swap
  have e : ∀ {F : Ω → Ω → ℝ}, BK F → ∫ u, ∫ v, F u v ∂μ ∂μ = ∫ p, Function.uncurry F p ∂(μ.prod μ) := fun {F} hF =>
    (integral_prod (Function.uncurry F) hF.bm.integrable).symm
  have hM : BK fun u v => D u v * R v u := ⟨hD.meas.mul hR'.meas, by
    obtain ⟨c, hc⟩ := hD.bd
    obtain ⟨d, hd⟩ := hR.bd
    exact ⟨c * d, fun u v => by
      rw [abs_mul]; exact mul_le_mul (hc _ _) (hd _ _) (abs_nonneg _) ((abs_nonneg _).trans (hc u v))⟩⟩
  have h1 := cs (μ := μ.prod μ) hD.bm hR'.bm
  have e1 : hs μ D = ∫ p, Function.uncurry D p ^ 2 ∂(μ.prod μ) := by
    unfold hs
    exact e (F := fun u v => D u v ^ 2) ⟨hD.meas.pow 2, (BM.sq hD.bm).2.imp fun c hc u v => hc (u, v)⟩
  have e2 : hs μ R = ∫ p, Function.uncurry (fun u v => R v u) p ^ 2 ∂(μ.prod μ) := by
    have h3 : BK fun u v => R v u ^ 2 := ⟨hR'.meas.pow 2, (BM.sq hR'.bm).2.imp fun c hc u v => hc (u, v)⟩
    refine Eq.trans ?_ (e (F := fun u v => R v u ^ 2) h3)
    exact integral_integral_swap (f := fun u c => R u c ^ 2) (h3.swap.bm.integrable (μ := μ.prod μ))
  rw [e hM, e1, e2]
  exact h1
end YMR110x.Det
#print axioms YMR110x.Det.root_limit
#print axioms YMR110x.Det.loop_le_hs
#print axioms YMR110x.Det.quad_le_loop
#print axioms YMR110x.Det.pair_le
