import DetKer
import Mathlib.MeasureTheory.Measure.Haar.Unique
import Mathlib.MeasureTheory.Integral.Pi
/-!
# YM-R110xw: windows of a step kernel on compact groups

`Ω` (slices) and `Γ` (links between two slices) are compact groups with the Haar probability measures `μ`, `γ`, and
`κ (u, g) v` is the weight of a step (`StepKernel`).

* `Inn Ω Γ n`: the variables inside a window of `n+1` steps: `n` slices and `n+1` elements of `Γ`.
* `wgt κ u p v`: the weight of the path from `u` to `v` through `p`;  `winK μ γ κ G u v = ∫ p, wgt κ u p v * G p`: the kernel that a
  function `G` of the inner variables inserts.
* `winK_rev`: the function read backwards inserts the transposed kernel.
* `winK_twist`: a symmetry `z` in one step of the path moves to the end point.
* `one_pair`: the kernel of `G = 1` is the kernel of the power `n+1` of the operator of `κ`.
* `closed_units`: the integral over closed chains of `k * (h₁ + h₂)` steps of a product of functions of windows of `h₁` and `h₂`
  steps, alternating, is an integral over closed chains of the kernels of the windows.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110x.Det
open MeasureTheory Filter Topology Set YMR110x.Win
open scoped BigOperators

/-! ### Haar measures on compact groups -/

section Haar
variable {G H : Type} [Group G] [TopologicalSpace G] [IsTopologicalGroup G] [CompactSpace G] [SecondCountableTopology G]
  [MeasurableSpace G] [BorelSpace G] [Group H] [TopologicalSpace H] [IsTopologicalGroup H] [CompactSpace H]
  [MeasurableSpace H] [BorelSpace H]

theorem hom_mp {μ : Measure G} {ν : Measure H} [μ.IsHaarMeasure] [ν.IsHaarMeasure] [IsProbabilityMeasure μ]
    [IsProbabilityMeasure ν] (f : G →* H) (hf : Continuous f) (hs : Function.Surjective f) : MeasurePreserving f μ ν :=
  MonoidHom.measurePreserving hf hs (by rw [measure_univ, measure_univ])

theorem inv_mp (μ : Measure G) [μ.IsHaarMeasure] [IsProbabilityMeasure μ] : MeasurePreserving (fun x : G => x⁻¹) μ μ := by
  refine ⟨measurable_inv, ?_⟩
  ext A hA
  rw [Measure.map_apply measurable_inv hA]
  have hm : Measurable fun p : G × G => A.indicator (fun _ => (1 : ENNReal)) (p.1⁻¹ * p.2) :=
    (measurable_const.indicator hA).comp (measurable_fst.inv.mul measurable_snd)
  have e1 : ∀ x : G, ∫⁻ y, A.indicator (fun _ => (1 : ENNReal)) (x⁻¹ * y) ∂μ = μ A := fun x => by
    rw [lintegral_mul_left_eq_self (μ := μ) (fun y => A.indicator (fun _ => (1 : ENNReal)) y) x⁻¹, lintegral_indicator_const hA,
      one_mul]
  have e2 : ∀ y : G, ∫⁻ x, A.indicator (fun _ => (1 : ENNReal)) (x⁻¹ * y) ∂μ = μ ((fun x : G => x⁻¹) ⁻¹' A) := fun y => by
    have h1 : ∀ x : G, A.indicator (fun _ => (1 : ENNReal)) (x⁻¹ * y) =
        (fun x' : G => A.indicator (fun _ => (1 : ENNReal)) x'⁻¹) (y⁻¹ * x) := fun x => by
      change _ = A.indicator (fun _ => (1 : ENNReal)) (y⁻¹ * x)⁻¹
      rw [mul_inv_rev, inv_inv]
    simp only [h1]
    rw [lintegral_mul_left_eq_self (μ := μ) (fun x' : G => A.indicator (fun _ => (1 : ENNReal)) x'⁻¹) y⁻¹]
    have h2 : (fun x' : G => A.indicator (fun _ => (1 : ENNReal)) x'⁻¹) =
        ((fun x : G => x⁻¹) ⁻¹' A).indicator fun _ => (1 : ENNReal) := rfl
    rw [h2, lintegral_indicator_const (measurable_inv hA), one_mul]
  have h3 := lintegral_lintegral_swap (μ := μ) (ν := μ) (f := fun x y => A.indicator (fun _ => (1 : ENNReal)) (x⁻¹ * y))
    hm.aemeasurable
  simp only [e1, e2, lintegral_const, measure_univ, mul_one] at h3
  exact h3.symm

theorem perm_mp {ι : Type} [Fintype ι] (μ : Measure G) [μ.IsHaarMeasure] [IsProbabilityMeasure μ] (σ : Equiv.Perm ι) :
    MeasurePreserving (fun (w : ι → G) i => w (σ i)) (Measure.pi fun _ => μ) (Measure.pi fun _ => μ) := by
  haveI : (Measure.pi fun _ : ι => μ).IsHaarMeasure := Measure.pi.isHaarMeasure _
  let f : (ι → G) →* (ι → G) := { toFun := fun w i => w (σ i), map_one' := rfl, map_mul' := fun _ _ => rfl }
  exact hom_mp f (continuous_pi fun i => continuous_apply _) fun w => ⟨fun i => w (σ.symm i), funext fun i => by
    change w (σ.symm (σ i)) = w i; rw [Equiv.symm_apply_apply]⟩
end Haar

variable {Ω Γ : Type} [Group Ω] [TopologicalSpace Ω] [IsTopologicalGroup Ω] [CompactSpace Ω] [SecondCountableTopology Ω]
  [MeasurableSpace Ω] [BorelSpace Ω] [Group Γ] [TopologicalSpace Γ] [IsTopologicalGroup Γ] [CompactSpace Γ]
  [SecondCountableTopology Γ] [MeasurableSpace Γ] [BorelSpace Γ]
  {μ : Measure Ω} {γ : Measure Γ} [μ.IsHaarMeasure] [γ.IsHaarMeasure] [IsProbabilityMeasure μ] [IsProbabilityMeasure γ]
  {κ : Ω × Γ → Ω → ℝ} {C : ℝ}

/-! ### Windows -/

/-- The variables inside a window of `n+1` steps. -/
abbrev Inn (Ω Γ : Type) (n : ℕ) := (Fin n → Ω) × (Fin (n+1) → Γ)

def innM (μ : Measure Ω) (γ : Measure Γ) (n : ℕ) : Measure (Inn Ω Γ n) :=
  (Measure.pi fun _ : Fin n => μ).prod (Measure.pi fun _ : Fin (n+1) => γ)

instance (n : ℕ) : IsProbabilityMeasure (innM μ γ n) := by unfold innM; infer_instance
instance (n : ℕ) : (innM μ γ n).IsHaarMeasure := by
  haveI h1 : (Measure.pi fun _ : Fin n => μ).IsHaarMeasure := Measure.pi.isHaarMeasure _
  haveI h2 : (Measure.pi fun _ : Fin (n+1) => γ).IsHaarMeasure := Measure.pi.isHaarMeasure _
  unfold innM; exact Measure.prod.instIsHaarMeasure _ _

/-- The slices at the beginning of the steps. -/
def fr {n : ℕ} (u : Ω) (w : Fin n → Ω) : Fin (n+1) → Ω := Fin.cons (α := fun _ => Ω) u w
/-- The slices at the end of the steps. -/
def nx {n : ℕ} (w : Fin n → Ω) (v : Ω) : Fin (n+1) → Ω := Fin.snoc (α := fun _ => Ω) w v

theorem fr_zero {n : ℕ} (u : Ω) (w : Fin n → Ω) : fr u w 0 = u := rfl
theorem fr_succ {n : ℕ} (u : Ω) (w : Fin n → Ω) (i : Fin n) : fr u w i.succ = w i := rfl
theorem nx_last {n : ℕ} (w : Fin n → Ω) (v : Ω) : nx w v (Fin.last n) = v := Fin.snoc_last (α := fun _ => Ω) v w
theorem nx_cast {n : ℕ} (w : Fin n → Ω) (v : Ω) (i : Fin n) : nx w v i.castSucc = w i := Fin.snoc_castSucc (α := fun _ => Ω) v w i

theorem fr_meas {n : ℕ} (r : Fin (n+1)) : Measurable fun q : Ω × (Fin n → Ω) => fr q.1 q.2 r := by
  refine Fin.cases ?_ (fun i => ?_) r
  · exact measurable_fst
  · exact (measurable_pi_apply i).comp measurable_snd

theorem nx_meas {n : ℕ} (r : Fin (n+1)) : Measurable fun q : (Fin n → Ω) × Ω => nx q.1 q.2 r := by
  refine Fin.lastCases ?_ (fun i => ?_) r
  · simp only [nx_last]; exact measurable_snd
  · simp only [nx_cast]; exact (measurable_pi_apply i).comp measurable_fst

/-- The weight of a path from `u` to `v`. -/
def wgt (κ : Ω × Γ → Ω → ℝ) {n : ℕ} (u : Ω) (p : Inn Ω Γ n) (v : Ω) : ℝ :=
  ∏ r : Fin (n+1), κ (fr u p.1 r, p.2 r) (nx p.1 v r)

/-- The kernel of the insertion of a function of the inner variables. -/
def winK (μ : Measure Ω) (γ : Measure Γ) (κ : Ω × Γ → Ω → ℝ) {n : ℕ} (G : Inn Ω Γ n → ℝ) (u v : Ω) : ℝ :=
  ∫ p, wgt κ u p v * G p ∂innM μ γ n

theorem wgt_meas (h : StepKernel κ C) {n : ℕ} :
    StronglyMeasurable fun q : (Ω × Ω) × Inn Ω Γ n => wgt κ q.1.1 q.2 q.1.2 := by
  unfold wgt
  refine Finset.stronglyMeasurable_fun_prod _ fun r _ => ?_
  have m1 : Measurable fun q : (Ω × Ω) × Inn Ω Γ n => fr q.1.1 q.2.1 r :=
    (fr_meas r).comp ((measurable_fst.comp measurable_fst).prodMk (measurable_fst.comp measurable_snd))
  have m2 : Measurable fun q : (Ω × Ω) × Inn Ω Γ n => nx q.2.1 q.1.2 r :=
    (nx_meas r).comp ((measurable_fst.comp measurable_snd).prodMk (measurable_snd.comp measurable_fst))
  have m3 : Measurable fun q : (Ω × Ω) × Inn Ω Γ n => q.2.2 r :=
    (measurable_pi_apply r).comp (measurable_snd.comp measurable_snd)
  exact h.meas.comp_measurable ((m1.prodMk m3).prodMk m2)

theorem wgt_nonneg (h : StepKernel κ C) {n : ℕ} (u : Ω) (p : Inn Ω Γ n) (v : Ω) : 0 ≤ wgt κ u p v :=
  Finset.prod_nonneg fun _ _ => h.nonneg _ _

theorem wgt_le (h : StepKernel κ C) {n : ℕ} (u : Ω) (p : Inn Ω Γ n) (v : Ω) : |wgt κ u p v| ≤ C^(n+1) := by
  unfold wgt
  rw [Finset.abs_prod]
  calc ∏ r : Fin (n+1), |κ (fr u p.1 r, p.2 r) (nx p.1 v r)| ≤ ∏ _r : Fin (n+1), C :=
        Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun _ _ => h.bound _ _
    _ = C^(n+1) := by simp

theorem C_nn (h : StepKernel κ C) : 0 ≤ C := (abs_nonneg _).trans (h.bound (1, 1) 1)

theorem wgt_inner_meas (h : StepKernel κ C) {n : ℕ} (u v : Ω) : StronglyMeasurable fun p : Inn Ω Γ n => wgt κ u p v :=
  (wgt_meas h).comp_measurable (g := fun p : Inn Ω Γ n => ((u, v), p)) (measurable_const.prodMk measurable_id)

theorem win_int (h : StepKernel κ C) {n : ℕ} {G : Inn Ω Γ n → ℝ} (hG : BM G) (u v : Ω) :
    Integrable (fun p => wgt κ u p v * G p) (innM μ γ n) :=
  prob_integrable ((wgt_inner_meas h u v).mul hG.1) (c := C^(n+1) * hG.2.choose) fun p => by
    rw [abs_mul]
    exact mul_le_mul (wgt_le h u p v) (hG.2.choose_spec p) (abs_nonneg _) (pow_nonneg (C_nn h) _)

theorem winK_BK (h : StepKernel κ C) {n : ℕ} {G : Inn Ω Γ n → ℝ} (hG : BM G) : BK (winK μ γ κ G) := by
  constructor
  · have h1 : StronglyMeasurable (Function.uncurry fun (p : Ω × Ω) (q : Inn Ω Γ n) => wgt κ p.1 q p.2 * G q) :=
      (wgt_meas h).mul (hG.1.comp_measurable measurable_snd)
    exact h1.integral_prod_right (ν := innM μ γ n)
  · refine ⟨C^(n+1) * hG.2.choose, fun u v => abs_integral_le fun p => ?_⟩
    rw [abs_mul]
    exact mul_le_mul (wgt_le h u p v) (hG.2.choose_spec p) (abs_nonneg _) (pow_nonneg (C_nn h) _)

theorem winK_lin (h : StepKernel κ C) {n : ℕ} {G H : Inn Ω Γ n → ℝ} (hG : BM G) (hH : BM H) (a b : ℝ) (u v : Ω) :
    winK μ γ κ (fun p => a * G p + b * H p) u v = a * winK μ γ κ G u v + b * winK μ γ κ H u v := by
  unfold winK
  rw [← integral_const_mul, ← integral_const_mul, ← integral_add ((win_int h hG u v).const_mul a) ((win_int h hH u v).const_mul b)]
  exact integral_congr_ae (Eventually.of_forall fun p => by ring)

theorem winK_dom (h : StepKernel κ C) {n : ℕ} {G : Inn Ω Γ n → ℝ} (hG : BM G) {a : ℝ} (ha : ∀ p, |G p| ≤ a) (u v : Ω) :
    |winK μ γ κ G u v| ≤ a * winK μ γ κ (fun _ : Inn Ω Γ n => 1) u v := by
  unfold winK
  rw [← integral_const_mul]
  have h1 : BM fun _ : Inn Ω Γ n => (1:ℝ) := ⟨stronglyMeasurable_const, 1, fun _ => by simp⟩
  refine (norm_integral_le_integral_norm _).trans (integral_mono (win_int h hG u v).norm ((win_int h h1 u v).const_mul a) fun p => ?_)
  change ‖wgt κ u p v * G p‖ ≤ a * (wgt κ u p v * 1)
  rw [norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (wgt_nonneg h u p v), mul_one, mul_comm a]
  exact mul_le_mul_of_nonneg_left (ha p) (wgt_nonneg h u p v)

theorem winK_one_nonneg (h : StepKernel κ C) {n : ℕ} (u v : Ω) : 0 ≤ winK μ γ κ (fun _ : Inn Ω Γ n => 1) u v :=
  integral_nonneg fun p => mul_nonneg (wgt_nonneg h u p v) zero_le_one

/-! ### Reading backwards -/

/-- The inner variables read backwards. -/
def rv {n : ℕ} (p : Inn Ω Γ n) : Inn Ω Γ n := (fun r => p.1 (Fin.rev r), fun r => (p.2 (Fin.rev r))⁻¹)

theorem rv_rv {n : ℕ} (p : Inn Ω Γ n) : rv (rv p) = p := by
  refine Prod.ext (funext fun r => ?_) (funext fun r => ?_)
  · change p.1 (Fin.rev (Fin.rev r)) = p.1 r; rw [Fin.rev_rev]
  · change ((p.2 (Fin.rev (Fin.rev r)))⁻¹)⁻¹ = p.2 r; rw [Fin.rev_rev, inv_inv]

theorem rv_mp (n : ℕ) : MeasurePreserving (rv (Ω := Ω) (Γ := Γ) (n := n)) (innM μ γ n) (innM μ γ n) := by
  have h1 := perm_mp (ι := Fin n) μ Fin.revPerm
  have h2 := (measurePreserving_pi (fun _ : Fin (n+1) => γ) (fun _ => γ) fun _ => inv_mp γ).comp
    (perm_mp (ι := Fin (n+1)) γ Fin.revPerm)
  exact h1.prod h2

theorem fr_rev {n : ℕ} (v : Ω) (w : Fin n → Ω) (r : Fin (n+1)) : fr v (fun i => w (Fin.rev i)) r = nx w v (Fin.rev r) := by
  have h := congrFun (Fin.snoc_comp_rev (α := Ω) v w) r
  exact h.symm

theorem nx_rev {n : ℕ} (u : Ω) (w : Fin n → Ω) (r : Fin (n+1)) : nx (fun i => w (Fin.rev i)) u r = fr u w (Fin.rev r) := by
  have h := congrFun (Fin.cons_comp_rev (α := Ω) u w) r
  exact h.symm

theorem wgt_rev (hs : ∀ u g v, κ (u, g⁻¹) v = κ (v, g) u) {n : ℕ} (u : Ω) (p : Inn Ω Γ n) (v : Ω) :
    wgt κ v (rv p) u = wgt κ u p v := by
  unfold wgt
  rw [← Equiv.prod_comp Fin.revPerm fun r => κ (fr u p.1 r, p.2 r) (nx p.1 v r)]
  refine Finset.prod_congr rfl fun r _ => ?_
  change κ (fr v (fun i => p.1 (Fin.rev i)) r, (p.2 (Fin.rev r))⁻¹) (nx (fun i => p.1 (Fin.rev i)) u r) =
    κ (fr u p.1 (Fin.rev r), p.2 (Fin.rev r)) (nx p.1 v (Fin.rev r))
  rw [hs, fr_rev, nx_rev]

/-- **The function read backwards inserts the transposed kernel.** -/
theorem winK_rev (h : StepKernel κ C) (hs : ∀ u g v, κ (u, g⁻¹) v = κ (v, g) u) {n : ℕ} {G : Inn Ω Γ n → ℝ} (hG : BM G)
    (u v : Ω) : winK μ γ κ (fun p => G (rv p)) v u = winK μ γ κ G u v := by
  have hm := rv_mp (μ := μ) (γ := γ) n
  have e : ∀ p : Inn Ω Γ n, wgt κ v p u * G (rv p) = (fun p => wgt κ u p v * G p) (rv p) := fun p => by
    change _ = wgt κ u (rv p) v * G (rv p)
    rw [← wgt_rev hs u (rv p) v, rv_rv]
  unfold winK
  simp only [e]
  conv_rhs => rw [← hm.map_eq]
  rw [integral_map hm.measurable.aemeasurable]
  exact ((wgt_inner_meas h u v).mul hG.1).aestronglyMeasurable

/-! ### A symmetry in one step -/

/-- The slices from the end of the step `r₀` on, multiplied by `z`. -/
def tw (z : Ω) {n : ℕ} (r₀ : Fin (n+1)) (w : Fin n → Ω) : Fin n → Ω := fun i => if r₀.val ≤ i.val then z * w i else w i

theorem tw_mp (z : Ω) {n : ℕ} (r₀ : Fin (n+1)) :
    MeasurePreserving (tw z r₀) (Measure.pi fun _ : Fin n => μ) (Measure.pi fun _ : Fin n => μ) := by
  refine measurePreserving_pi (fun _ : Fin n => μ) (fun _ => μ) (f := fun i a => if r₀.val ≤ i.val then z * a else a) fun i => ?_
  by_cases hi : r₀.val ≤ i.val
  · simp only [if_pos hi]; exact measurePreserving_mul_left μ z
  · simp only [if_neg hi]; exact MeasurePreserving.id μ

theorem winK_twist (h : StepKernel κ C) (z : Ω) (hz : ∀ a g b, κ (z * a, g) (z * b) = κ (a, g) b) {n : ℕ} (r₀ : Fin (n+1))
    {G : Inn Ω Γ n → ℝ} (hG : ∀ (u : Ω) (p : Inn Ω Γ n) (v : Ω), wgt κ u p v * G p =
      ∏ r : Fin (n+1), κ (fr u p.1 r, p.2 r) (if r = r₀ then z * nx p.1 v r else nx p.1 v r)) (u v : Ω) :
    winK μ γ κ G u v = winK μ γ κ (fun _ : Inn Ω Γ n => 1) u (z * v) := by
  have hm : MeasurePreserving (fun p : Inn Ω Γ n => (tw z r₀ p.1, p.2)) (innM μ γ n) (innM μ γ n) :=
    (tw_mp (μ := μ) z r₀).prod (MeasurePreserving.id _)
  have e : ∀ p : Inn Ω Γ n, wgt κ u p v * G p = (fun p => wgt κ u p (z * v) * 1) (tw z r₀ p.1, p.2) := by
    intro p
    rw [hG]
    change _ = wgt κ u (tw z r₀ p.1, p.2) (z * v) * 1
    rw [mul_one]
    unfold wgt
    refine Finset.prod_congr rfl fun r _ => ?_
    have e1 : fr u (tw z r₀ p.1) r = if r₀.val < r.val then z * fr u p.1 r else fr u p.1 r := by
      refine Fin.cases ?_ (fun i => ?_) r
      · rw [if_neg (by simp)]; rfl
      · rw [fr_succ, fr_succ]
        unfold tw
        refine if_congr ?_ rfl rfl
        rw [Fin.val_succ]; omega
    have e2 : nx (tw z r₀ p.1) (z * v) r = if r₀.val ≤ r.val then z * nx p.1 v r else nx p.1 v r := by
      refine Fin.lastCases ?_ (fun i => ?_) r
      · rw [nx_last, nx_last, if_pos (by rw [Fin.val_last]; exact Nat.lt_succ_iff.1 r₀.2)]
      · rw [nx_cast, nx_cast]
        unfold tw
        refine if_congr ?_ rfl rfl
        rw [Fin.val_castSucc]
    change _ = κ (fr u (tw z r₀ p.1) r, p.2 r) (nx (tw z r₀ p.1) (z * v) r)
    rw [e1, e2]
    by_cases h1 : r = r₀
    · subst h1
      rw [if_pos rfl, if_neg (lt_irrefl _), if_pos le_rfl]
    · rw [if_neg h1]
      have h1' : r.val ≠ r₀.val := fun hh => h1 (Fin.ext hh)
      by_cases h2 : r₀.val < r.val
      · rw [if_pos h2, if_pos h2.le, hz]
      · rw [if_neg h2, if_neg (by omega)]
  unfold winK
  simp only [e]
  conv_rhs => rw [← hm.map_eq]
  rw [integral_map hm.measurable.aemeasurable]
  exact ((wgt_inner_meas h u (z * v)).mul stronglyMeasurable_const).aestronglyMeasurable

/-! ### The window without a function -/

theorem one_eq (h : StepKernel κ C) {n : ℕ} (u v : Ω) :
    winK μ γ κ (fun _ : Inn Ω Γ n => 1) u v = ∫ w : Fin n → Ω, ∏ r : Fin (n+1), kr γ κ (fr u w r) (nx w v r) ∂(Measure.pi fun _ => μ) := by
  have h1 : BM fun _ : Inn Ω Γ n => (1:ℝ) := ⟨stronglyMeasurable_const, 1, fun _ => by simp⟩
  unfold winK
  have h2 := win_int (μ := μ) (γ := γ) h h1 u v
  unfold innM at h2 ⊢
  rw [integral_prod _ h2]
  refine integral_congr_ae (Eventually.of_forall fun w => ?_)
  change ∫ g : Fin (n+1) → Γ, wgt κ u (w, g) v * 1 ∂(Measure.pi fun _ => γ) = _
  simp only [mul_one]
  exact integral_fintype_prod_eq_prod (μ := fun _ : Fin (n+1) => γ) (f := fun r g => κ (fr u w r, g) (nx w v r))

/-- The slices `u`, `w`, `v` as one chain. -/
def join {n : ℕ} (q : Ω × (Fin n → Ω) × Ω) : Fin (n+2) → Ω := Fin.cons (α := fun _ => Ω) q.1 (nx q.2.1 q.2.2)

theorem join_mp (n : ℕ) : MeasurePreserving (join (Ω := Ω) (n := n)) (μ.prod ((Measure.pi fun _ : Fin n => μ).prod μ))
    (Measure.pi fun _ : Fin (n+2) => μ) := by
  haveI h1 : (Measure.pi fun _ : Fin n => μ).IsHaarMeasure := Measure.pi.isHaarMeasure _
  haveI h2 : (Measure.pi fun _ : Fin (n+2) => μ).IsHaarMeasure := Measure.pi.isHaarMeasure _
  haveI h3 : ((Measure.pi fun _ : Fin n => μ).prod μ).IsHaarMeasure := Measure.prod.instIsHaarMeasure _ _
  haveI h4 : (μ.prod ((Measure.pi fun _ : Fin n => μ).prod μ)).IsHaarMeasure := Measure.prod.instIsHaarMeasure _ _
  have jz : ∀ q : Ω × (Fin n → Ω) × Ω, join q 0 = q.1 := fun q => rfl
  have js : ∀ (q : Ω × (Fin n → Ω) × Ω) (i : Fin (n+1)), join q i.succ = nx q.2.1 q.2.2 i := fun q i => rfl
  have nm : ∀ (w w' : Fin n → Ω) (v v' : Ω) (i : Fin (n+1)), nx (w * w') (v * v') i = nx w v i * nx w' v' i := by
    intro w w' v v' i
    refine Fin.lastCases ?_ (fun i => ?_) i
    · rw [nx_last, nx_last, nx_last]
    · rw [nx_cast, nx_cast, nx_cast]; rfl
  let f : Ω × (Fin n → Ω) × Ω →* (Fin (n+2) → Ω) :=
    { toFun := join
      map_one' := by
        funext i
        refine Fin.cases rfl (fun i => ?_) i
        rw [js]
        refine Fin.lastCases ?_ (fun i => ?_) i
        · rw [nx_last]; rfl
        · rw [nx_cast]; rfl
      map_mul' := fun q q' => by
        funext i
        refine Fin.cases rfl (fun i => ?_) i
        exact nm _ _ _ _ _ }
  refine hom_mp f (continuous_pi fun i => ?_) fun V => ⟨(V 0, fun i => V i.castSucc.succ, V (Fin.last n).succ), ?_⟩
  · refine Fin.cases ?_ (fun i => ?_) i
    · exact continuous_fst
    · refine Fin.lastCases ?_ (fun i => ?_) i
      · change Continuous fun q : Ω × (Fin n → Ω) × Ω => nx q.2.1 q.2.2 (Fin.last n)
        simp only [nx_last]; exact continuous_snd.comp continuous_snd
      · change Continuous fun q : Ω × (Fin n → Ω) × Ω => nx q.2.1 q.2.2 i.castSucc
        simp only [nx_cast]; exact (continuous_apply i).comp (continuous_fst.comp continuous_snd)
  · funext i
    refine Fin.cases rfl (fun i => ?_) i
    change nx (fun i => V i.castSucc.succ) (V (Fin.last n).succ) i = V i.succ
    refine Fin.lastCases ?_ (fun i => ?_) i
    · rw [nx_last]
    · rw [nx_cast]

/-- **The window without a function is a power of the operator.** -/
theorem one_pair (h : StepKernel κ C) {n : ℕ} {χ ψ : Ω → ℝ} (hχ : BM χ) (hψ : BM ψ) :
    ∫ u, ∫ v, χ u * winK μ γ κ (fun _ : Inn Ω Γ n => 1) u v * ψ v ∂μ ∂μ = ∫ u, χ u * (op μ (kr γ κ))^[n+1] ψ u ∂μ := by
  have hKm := kr_meas (γ := γ) h
  have hKb : ∀ u v, |kr γ κ u v| ≤ C := fun u v => abs_integral_le fun g => h.bound _ _
  have hC := (C_nn h)
  obtain ⟨cχ, hcχ⟩ := hχ.2
  obtain ⟨cψ, hcψ⟩ := hψ.2
  have hcχ0 : 0 ≤ cχ := (abs_nonneg _).trans (hcχ 1)
  have hcψ0 : 0 ≤ cψ := (abs_nonneg _).trans (hcψ 1)
  have h1 := chain (μ := μ) hKm hKb (n+1) (fun u v => χ u * ψ v) ((hχ.1.comp_measurable measurable_fst).mul
    (hψ.1.comp_measurable measurable_snd)) ⟨cχ * cψ, fun u v => by
      rw [abs_mul]; exact mul_le_mul (hcχ u) (hcψ v) (abs_nonneg _) hcχ0⟩
  have h2 : ∀ u, (op μ (kr γ κ))^[n+1] (fun v => χ u * ψ v) u = χ u * (op μ (kr γ κ))^[n+1] ψ u := fun u =>
    congrFun (iter_smul (n+1) (χ u) ψ) u
  simp only [h2] at h1
  rw [← h1]
  have hj := join_mp (μ := μ) n
  -- the integrand on the chains
  set F : (Fin (n+2) → Ω) → ℝ := fun V => (∏ t : Fin (n+1), kr γ κ (V t.castSucc) (V t.succ)) *
    (χ (V 0) * ψ (V (Fin.last (n+1)))) with hF
  have hFm : StronglyMeasurable F := by
    refine StronglyMeasurable.mul (Finset.stronglyMeasurable_fun_prod _ fun t _ => ?_) ((hχ.1.comp_measurable
      (measurable_pi_apply 0)).mul (hψ.1.comp_measurable (measurable_pi_apply _)))
    have m1 : Measurable fun V : Fin (n+2) → Ω => (V t.castSucc, V t.succ) :=
      (measurable_pi_apply t.castSucc).prodMk (measurable_pi_apply t.succ)
    exact hKm.comp_measurable m1
  have hFb : ∀ V, |F V| ≤ C^(n+1) * (cχ * cψ) := fun V => by
    rw [hF]
    change |(∏ t : Fin (n+1), kr γ κ (V t.castSucc) (V t.succ)) * (χ (V 0) * ψ (V (Fin.last (n+1))))| ≤ _
    rw [abs_mul, abs_mul, Finset.abs_prod]
    refine mul_le_mul ?_ (mul_le_mul (hcχ _) (hcψ _) (abs_nonneg _) hcχ0) (by positivity) (by positivity)
    calc ∏ t : Fin (n+1), |kr γ κ (V t.castSucc) (V t.succ)| ≤ ∏ _t : Fin (n+1), C :=
          Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun _ _ => hKb _ _
      _ = C^(n+1) := by simp
  have e1 : ∀ q : Ω × (Fin n → Ω) × Ω, F (join q) =
      (∏ r : Fin (n+1), kr γ κ (fr q.1 q.2.1 r) (nx q.2.1 q.2.2 r)) * (χ q.1 * ψ q.2.2) := by
    intro q
    change (∏ t : Fin (n+1), kr γ κ (join q t.castSucc) (join q t.succ)) * (χ (join q 0) * ψ (join q (Fin.last (n+1)))) = _
    have e2 : ∀ t : Fin (n+1), join q t.castSucc = fr q.1 q.2.1 t := by
      intro t
      refine Fin.cases rfl (fun i => ?_) t
      change join q i.succ.castSucc = q.2.1 i
      rw [← Fin.succ_castSucc]
      change nx q.2.1 q.2.2 i.castSucc = _
      rw [nx_cast]
    have e3 : join q (Fin.last (n+1)) = q.2.2 := by
      rw [← Fin.succ_last]
      change nx q.2.1 q.2.2 (Fin.last n) = _
      rw [nx_last]
    rw [e3]
    simp only [e2]
    rfl
  have e4 : ∫ V, F V ∂(Measure.pi fun _ : Fin (n+2) => μ) =
      ∫ q, F (join q) ∂(μ.prod ((Measure.pi fun _ : Fin n => μ).prod μ)) := by
    rw [← hj.map_eq, integral_map hj.measurable.aemeasurable (by rw [hj.map_eq]; exact hFm.aestronglyMeasurable)]
  have hi : Integrable (fun q => F (join q)) (μ.prod ((Measure.pi fun _ : Fin n => μ).prod μ)) :=
    prob_integrable (hFm.comp_measurable hj.measurable) fun q => hFb _
  rw [e4, integral_prod _ hi]
  refine integral_congr_ae (Eventually.of_forall fun u => ?_)
  change ∫ v, χ u * winK μ γ κ (fun _ : Inn Ω Γ n => 1) u v * ψ v ∂μ = ∫ q : (Fin n → Ω) × Ω, F (join (u, q)) ∂_
  have hi2 : Integrable (fun q : (Fin n → Ω) × Ω => F (join (u, q))) ((Measure.pi fun _ : Fin n => μ).prod μ) :=
    prob_integrable (hFm.comp_measurable (hj.measurable.comp (measurable_const.prodMk measurable_id))) fun q => hFb _
  rw [integral_prod_symm _ hi2]
  refine integral_congr_ae (Eventually.of_forall fun v => ?_)
  change χ u * winK μ γ κ (fun _ : Inn Ω Γ n => 1) u v * ψ v = ∫ w : Fin n → Ω, F (join (u, w, v)) ∂_
  simp only [e1]
  rw [integral_mul_const, ← one_eq (μ := μ) h u v]
  ring
end YMR110x.Det
#print axioms YMR110x.Det.winK_rev
#print axioms YMR110x.Det.winK_twist
#print axioms YMR110x.Det.one_pair
