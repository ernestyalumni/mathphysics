import DetUnit
import WinState
/-!
# YM-R110xw: `K` copies of the lattice gauge field

* `SK K M`, `TK K M`: slices and links of time of `K` copies;  `muK`, `gaK` their measures;  `stepK β` the weight of a step, the
  product over the copies of `Win.stepw β`.
* `FK K L`: `K` fields on the box with the sides `L`;  `FI β L Φ`: the integral of `Φ` with the Wilson weights of the class
  `false` (no twist of the plane of the two long directions).
* `box_units`: a box with `x = k * (h₁ + h₂)` time slices and a function that is a product of functions of windows.
* `op_prod`, `iter_prod`: the operator of the step kernel on products of functions of the single copies.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option synthInstance.maxHeartbeats 200000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110x.Det
open MeasureTheory Filter Topology Set YMR110x.Win
open scoped BigOperators

variable {K : ℕ} {M : Fin 3 → ℕ} [∀ i, NeZero (M i)] {β : ℝ}

/-- The slices of `K` copies. -/
abbrev SK (K : ℕ) (M : Fin 3 → ℕ) := Fin K → Space M
/-- The links between two slices of `K` copies. -/
abbrev TK (K : ℕ) (M : Fin 3 → ℕ) := Fin K → Tim M

def muK (K : ℕ) (M : Fin 3 → ℕ) [∀ i, NeZero (M i)] : Measure (SK K M) := Measure.pi fun _ => spm M
def gaK (K : ℕ) (M : Fin 3 → ℕ) [∀ i, NeZero (M i)] : Measure (TK K M) := Measure.pi fun _ => tmm M

instance : IsProbabilityMeasure (muK K M) := by unfold muK; infer_instance
instance : IsProbabilityMeasure (gaK K M) := by unfold gaK; infer_instance
instance : (muK K M).IsHaarMeasure := by unfold muK; exact Measure.pi.isHaarMeasure _
instance : (gaK K M).IsHaarMeasure := by unfold gaK; exact Measure.pi.isHaarMeasure _

instance skBorel : BorelSpace (SK K M) := Pi.borelSpace
instance tkBorel : BorelSpace (TK K M) := Pi.borelSpace
instance sktkBorel : BorelSpace (SK K M × TK K M) := Prod.borelSpace
instance sktkSC : SecondCountableTopology (SK K M × TK K M) := inferInstance
instance sktkMul : MeasurableMul (SK K M × TK K M) := inferInstance
instance chainBorel {n : ℕ} [NeZero n] : BorelSpace (ZMod n → SK K M × TK K M) := Pi.borelSpace

/-- The product over `K` copies of a step kernel is a step kernel. -/
theorem prodStep_good {Ω Γ : Type} [MeasurableSpace Ω] [MeasurableSpace Γ] {κ : Ω × Γ → Ω → ℝ} (h : StepKernel κ 1) (K : ℕ) :
    StepKernel (fun (p : (Fin K → Ω) × (Fin K → Γ)) (W : Fin K → Ω) => ∏ k, κ (p.1 k, p.2 k) (W k)) 1 where
  meas := by
    have e : ∀ k : Fin K, StronglyMeasurable fun r : ((Fin K → Ω) × (Fin K → Γ)) × (Fin K → Ω) =>
        Function.uncurry κ ((r.1.1 k, r.1.2 k), r.2 k) := by
      intro k
      have m : Measurable fun r : ((Fin K → Ω) × (Fin K → Γ)) × (Fin K → Ω) => ((r.1.1 k, r.1.2 k), r.2 k) := by fun_prop
      exact h.meas.comp_measurable m
    exact Finset.stronglyMeasurable_fun_prod _ fun k _ => e k
  bound p W := by
    rw [Finset.abs_prod]
    exact Finset.prod_le_one (fun _ _ => abs_nonneg _) fun k _ => h.bound _ _
  nonneg p W := Finset.prod_nonneg fun k _ => h.nonneg _ _

/-- The weight of a step of `K` copies. -/
def stepK (β : ℝ) (p : SK K M × TK K M) (W : SK K M) : ℝ := ∏ k, stepw β (p.1 k, p.2 k) (W k)

theorem stepK_good (hβ : 0 ≤ β) : StepKernel (stepK (K := K) (M := M) β) 1 := prodStep_good (stepw_good (M := M) hβ) K

theorem stepw_symm (V : Space M) (g : Tim M) (W : Space M) : stepw β (V, g⁻¹) W = stepw β (W, g) V := by
  change wt β V * wt β W * Real.exp (-β * dis V (gact g⁻¹ W)) = wt β W * wt β V * Real.exp (-β * dis W (gact g V))
  have h1 : gact g (gact g⁻¹ W) = W := by
    rw [gact_mul, mul_inv_cancel]
    funext p; unfold gact; simp
  rw [← dis_gact g V, h1, dis_symm, mul_comm (wt β V)]

theorem stepK_symm (u : SK K M) (g : TK K M) (v : SK K M) : stepK β (u, g⁻¹) v = stepK β (v, g) u :=
  Finset.prod_congr rfl fun k _ => stepw_symm (u k) (g k) (v k)

theorem krK (u v : SK K M) : kr (gaK K M) (stepK β) u v = ∏ k, ker β (u k) (v k) := by
  unfold kr gaK stepK
  rw [integral_fintype_prod_eq_prod (μ := fun _ : Fin K => tmm M) (f := fun k g => stepw β (u k, g) (v k))]
  exact Finset.prod_congr rfl fun k _ => congrFun (congrFun (kr_stepw (M := M) (β := β)) (u k)) (v k)

/-- The operator of the step kernel on a product of functions of the copies. -/
theorem op_prod (φ : Fin K → Space M → ℝ) :
    op (muK K M) (kr (gaK K M) (stepK β)) (fun v => ∏ k, φ k (v k)) = fun u => ∏ k, op (spm M) (ker β) (φ k) (u k) := by
  funext u
  change ∫ v, kr (gaK K M) (stepK β) u v * ∏ k, φ k (v k) ∂muK K M = ∏ k, ∫ w, ker β (u k) w * φ k w ∂spm M
  simp only [krK, ← Finset.prod_mul_distrib]
  exact integral_fintype_prod_eq_prod (μ := fun _ : Fin K => spm M) (f := fun k w => ker β (u k) w * φ k w)

theorem iter_prod (n : ℕ) (φ : Fin K → Space M → ℝ) :
    (op (muK K M) (kr (gaK K M) (stepK β)))^[n] (fun v => ∏ k, φ k (v k)) =
      fun u => ∏ k, (op (spm M) (ker β))^[n] (φ k) (u k) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', ih, op_prod]
    funext u
    exact Finset.prod_congr rfl fun k _ => by rw [Function.iterate_succ_apply']

theorem int_prod (χ ψ : Fin K → Space M → ℝ) :
    ∫ u, (∏ k, χ k (u k)) * ∏ k, ψ k (u k) ∂muK K M = ∏ k, ∫ u, χ k u * ψ k u ∂spm M := by
  simp only [← Finset.prod_mul_distrib]
  exact integral_fintype_prod_eq_prod (μ := fun _ : Fin K => spm M) (f := fun k u => χ k u * ψ k u)

theorem prod_BM {φ : Fin K → Space M → ℝ} (h : ∀ k, BM (φ k)) : BM fun v : SK K M => ∏ k, φ k (v k) := by
  constructor
  · exact Finset.stronglyMeasurable_fun_prod _ fun k _ => (h k).1.comp_measurable (measurable_pi_apply k)
  · refine ⟨∏ k, (h k).2.choose, fun v => ?_⟩
    rw [Finset.abs_prod]
    exact Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun k _ => (h k).2.choose_spec _

/-! ### Boxes -/

/-- `K` fields on a box. -/
abbrev FK (K : ℕ) (L : Fin 4 → ℕ) := Fin K → Field L

/-- The integral of a function of `K` fields with the Wilson weights, class `false`. -/
def FI (β : ℝ) (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Φ : FK K L → ℝ) : ℝ :=
  ∫ U, Φ U * ∏ k, Real.exp (-β * action false (U k)) ∂(Measure.pi fun _ : Fin K => links L)

variable {n : ℕ} [NeZero n]

/-- The fields of a chain of slices and links of time. -/
def glueK (ω : ZMod n → SK K M × TK K M) : FK K (sd n M) := fun k => glueP fun t => ((ω t).1 k, (ω t).2 k)

theorem glueK_mp : MeasurePreserving (glueK (K := K) (n := n) (M := M)) (Measure.pi fun _ : ZMod n => (muK K M).prod (gaK K M))
    (Measure.pi fun _ : Fin K => links (sd n M)) := by
  haveI h0 : (links (sd n M)).IsHaarMeasure := by unfold links; exact Measure.pi.isHaarMeasure _
  haveI h1 : ((muK K M).prod (gaK K M)).IsHaarMeasure := Measure.prod.instIsHaarMeasure _ _
  haveI h2 : (Measure.pi fun _ : ZMod n => (muK K M).prod (gaK K M)).IsHaarMeasure := Measure.pi.isHaarMeasure _
  haveI h3 : (Measure.pi fun _ : Fin K => links (sd n M)).IsHaarMeasure := Measure.pi.isHaarMeasure _
  let f : (ZMod n → SK K M × TK K M) →* FK K (sd n M) :=
    { toFun := glueK
      map_one' := funext fun k => glueHom.map_one
      map_mul' := fun ω ω' => funext fun k =>
        glueHom.map_mul (fun t => (ω t).1 k, fun t => (ω t).2 k) (fun t => (ω' t).1 k, fun t => (ω' t).2 k) }
  have hc : Continuous (glueK (K := K) (n := n) (M := M)) :=
    continuous_pi fun k => glueP_cont.comp (continuous_pi fun t =>
      ((continuous_apply k).comp (continuous_fst.comp (continuous_apply t))).prodMk
        ((continuous_apply k).comp (continuous_snd.comp (continuous_apply t))))
  have hs : Function.Surjective (glueK (K := K) (n := n) (M := M)) := by
    intro U
    choose p hp using fun k => glue_surj (n := n) (M := M) (U k)
    exact ⟨fun t => (fun k => (p k).1 t, fun k => (p k).2 t), funext fun k => hp k⟩
  exact hom_mp f hc hs

theorem weightK (ω : ZMod n → SK K M × TK K M) :
    ∏ k, Real.exp (-β * action false (glueK ω k)) = ∏ t, stepK β (ω t) (ω (t+1)).1 := by
  have h1 : ∀ k, Real.exp (-β * action false (glueK ω k)) = ∏ t, stepw β ((ω t).1 k, (ω t).2 k) ((ω (t+1)).1 k) := by
    intro k
    have h2 := weight_split (β := β) (n := n) (M := M) false fun t => ((ω t).1 k, (ω t).2 k)
    refine h2.trans (Finset.prod_congr rfl fun t _ => ?_)
    unfold nxt
    rw [if_neg (by simp)]
  simp only [h1]
  rw [Finset.prod_comm]
  rfl

theorem box_chain {Φ : FK K (sd n M) → ℝ} (hΦ : Measurable Φ) : FI β (sd n M) Φ =
    ∫ ω, (∏ t, stepK β (ω t) (ω (t+1)).1) * Φ (glueK ω) ∂(Measure.pi fun _ : ZMod n => (muK K M).prod (gaK K M)) := by
  unfold FI
  have hm := glueK_mp (K := K) (n := n) (M := M)
  have hw : Measurable fun U : FK K (sd n M) => ∏ k, Real.exp (-β * action false (U k)) :=
    Finset.measurable_fun_prod _ fun k _ =>
      (Real.continuous_exp.comp (continuous_const.mul (continuous_action false))).measurable.comp (measurable_pi_apply k)
  have hF : Measurable fun U : FK K (sd n M) => Φ U * ∏ k, Real.exp (-β * action false (U k)) := hΦ.mul hw
  rw [← hm.map_eq, integral_map hm.measurable.aemeasurable hF.aestronglyMeasurable]
  exact integral_congr_ae (Eventually.of_forall fun ω => by
    change Φ (glueK ω) * ∏ k, Real.exp (-β * action false (glueK ω k)) = _
    rw [weightK, mul_comm])

/-- **A box cut into windows.** -/
theorem box_units (hβ : 0 ≤ β) {k n₁ n₂ : ℕ} [NeZero k] (hx : n = k * ((n₁+1)+(n₂+1))) {G₁ : Inn (SK K M) (TK K M) n₁ → ℝ}
    {G₂ : Inn (SK K M) (TK K M) n₂ → ℝ} (h₁ : BM G₁) (h₂ : BM G₂) {Φ : FK K (sd n M) → ℝ} (hΦm : Measurable Φ)
    (hΦ : ∀ q : Fin k → Unt (SK K M) (TK K M) n₁ n₂, Φ (glueK (path hx q)) = ∏ s, G₁ (q s).2.2.1 * G₂ (q s).2.2.2) :
    FI β (sd n M) Φ = ∫ u : Fin k → SK K M, ∏ s, ∫ c, winK (muK K M) (gaK K M) (stepK β) G₁ (u s) c *
      winK (muK K M) (gaK K M) (stepK β) G₂ c (u (s+1)) ∂muK K M ∂(Measure.pi fun _ => muK K M) := by
  rw [box_chain hΦm]
  exact closed_units hx (stepK_good hβ) h₁ h₂ (hΦm.comp glueK_mp.measurable) hΦ

variable {m : ℕ} {G : Inn (SK K M) (TK K M) m → ℝ}

/-- The kernel of a function and of the same function read backwards. -/
theorem rev_pair (hβ : 0 ≤ β) (hG : BM G) (u v : SK K M) :
    ∫ c, winK (muK K M) (gaK K M) (stepK β) G u c * winK (muK K M) (gaK K M) (stepK β) (fun p => G (rv p)) c v ∂muK K M =
      sqK (muK K M) (winK (muK K M) (gaK K M) (stepK β) G) u v := by
  unfold sqK
  exact integral_congr_ae (Eventually.of_forall fun c => by
    change _ * winK (muK K M) (gaK K M) (stepK β) (fun p => G (rv p)) c v = _
    rw [winK_rev (stepK_good hβ) stepK_symm hG v c])

theorem box_one (hβ : 0 ≤ β) (hx : n = 1 * ((m+1)+(m+1))) (hG : BM G) {Φ : FK K (sd n M) → ℝ} (hΦm : Measurable Φ)
    (hΦ : ∀ q : Fin 1 → Unt (SK K M) (TK K M) m m, Φ (glueK (path hx q)) = ∏ s, G (q s).2.2.1 * G (rv (q s).2.2.2)) :
    FI β (sd n M) Φ = hs (muK K M) (winK (muK K M) (gaK K M) (stepK β) G) := by
  have hG' : BM fun p => G (rv p) := ⟨hG.1.comp_measurable (rv_mp (μ := muK K M) (γ := gaK K M) m).measurable, hG.2.imp fun _ h p => h _⟩
  rw [box_units hβ hx hG hG' hΦm hΦ]
  simp only [rev_pair hβ hG]
  rw [units_one, hs_eq]

theorem box_loop (hβ : 0 ≤ β) {j : ℕ} (hx : n = (j+2) * ((m+1)+(m+1))) (hG : BM G) {Φ : FK K (sd n M) → ℝ} (hΦm : Measurable Φ)
    (hΦ : ∀ q : Fin (j+2) → Unt (SK K M) (TK K M) m m, Φ (glueK (path hx q)) = ∏ s, G (q s).2.2.1 * G (rv (q s).2.2.2)) :
    FI β (sd n M) Φ = loop (muK K M) (sqK (muK K M) (winK (muK K M) (gaK K M) (stepK β) G)) j := by
  have hG' : BM fun p => G (rv p) := ⟨hG.1.comp_measurable (rv_mp (μ := muK K M) (γ := gaK K M) m).measurable, hG.2.imp fun _ h p => h _⟩
  rw [box_units hβ hx hG hG' hΦm hΦ]
  simp only [rev_pair hβ hG]
  obtain ⟨c, hc⟩ := sqK_good (μ := muK K M) (winK_BK (μ := muK K M) (γ := gaK K M) (stepK_good hβ) hG)
  exact units_loop hc.meas hc.bound j

/-- Two windows of different lengths, the second one without a function. -/
theorem box_pair (hβ : 0 ≤ β) {n₂ : ℕ} (hx : n = 1 * ((m+1)+(n₂+1))) (hG : BM G) {Φ : FK K (sd n M) → ℝ} (hΦm : Measurable Φ)
    (hΦ : ∀ q : Fin 1 → Unt (SK K M) (TK K M) m n₂, Φ (glueK (path hx q)) = ∏ s, G (q s).2.2.1 * 1) :
    FI β (sd n M) Φ ^ 2 ≤ hs (muK K M) (winK (muK K M) (gaK K M) (stepK β) G) *
      hs (muK K M) (winK (muK K M) (gaK K M) (stepK β) fun _ : Inn (SK K M) (TK K M) n₂ => 1) := by
  have h1 : BM fun _ : Inn (SK K M) (TK K M) n₂ => (1:ℝ) := ⟨stronglyMeasurable_const, 1, fun _ => by simp⟩
  rw [box_units hβ hx hG h1 hΦm hΦ]
  rw [units_one (K := fun u v => ∫ c, winK (muK K M) (gaK K M) (stepK β) G u c *
    winK (muK K M) (gaK K M) (stepK β) (fun _ : Inn (SK K M) (TK K M) n₂ => 1) c v ∂muK K M)]
  exact pair_le (winK_BK (stepK_good hβ) hG) (winK_BK (stepK_good hβ) h1)
end YMR110x.Det
#print axioms YMR110x.Det.box_units
#print axioms YMR110x.Det.box_loop
#print axioms YMR110x.Det.box_pair
#print axioms YMR110x.Det.iter_prod
