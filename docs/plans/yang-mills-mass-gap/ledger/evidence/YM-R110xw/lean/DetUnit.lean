import DetWin
import Slices
/-!
# YM-R110xw: closed chains cut into windows

`closed_units`: let `x = k * (h₁ + h₂)`, `h₁ = n₁ + 1`, `h₂ = n₂ + 1`.  The integral over closed chains of `x` steps of a product of
functions `G₁` of the windows `[s (h₁ + h₂), s (h₁ + h₂) + h₁]` and `G₂` of the windows of `h₂` steps between them is the integral over
closed chains of the kernels `∫ c, winK G₁ u c * winK G₂ c v`.

* `units_one` (`k = 1`): this is `∫∫ winK G₁ u c * winK G₂ c u`.
* `units_loop` (`k = m + 2`, `G₂` = `G₁` read backwards): this is `loop μ (sqK μ (winK G₁)) m`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option synthInstance.maxHeartbeats 200000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110x.Det
open MeasureTheory Filter Topology Set YMR110x.Win
open scoped BigOperators

/-! ### Times as pairs (window, step) -/

/-- The time `r + H s`. -/
def cE {k H x : ℕ} [NeZero x] (hx : x = k * H) : Fin k × Fin H ≃ ZMod x where
  toFun p := ((p.2.val + H * p.1.val : ℕ) : ZMod x)
  invFun t := (⟨t.val / H, Nat.div_lt_of_lt_mul (by rw [Nat.mul_comm]; exact lt_of_lt_of_eq (ZMod.val_lt t) hx)⟩,
    ⟨t.val % H, Nat.mod_lt _ (Nat.pos_of_ne_zero fun h => NeZero.ne x (by rw [hx, h, Nat.mul_zero]))⟩)
  left_inv p := by
    obtain ⟨s, r⟩ := p
    have hlt : r.val + H * s.val < x := by
      rw [hx]
      calc r.val + H * s.val < H + H * s.val := Nat.add_lt_add_right r.2 _
        _ = H * (s.val + 1) := by ring
        _ ≤ H * k := Nat.mul_le_mul_left _ s.2
        _ = k * H := Nat.mul_comm _ _
    have hv : ((r.val + H * s.val : ℕ) : ZMod x).val = r.val + H * s.val := ZMod.val_cast_of_lt hlt
    have hH : 0 < H := lt_of_le_of_lt (Nat.zero_le _) r.2
    refine Prod.ext (Fin.ext ?_) (Fin.ext ?_)
    · change ((r.val + H * s.val : ℕ) : ZMod x).val / H = s.val
      rw [hv, Nat.add_mul_div_left _ _ hH, Nat.div_eq_of_lt r.2, Nat.zero_add]
    · change ((r.val + H * s.val : ℕ) : ZMod x).val % H = r.val
      rw [hv, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt r.2]
  right_inv t := by
    change ((t.val % H + H * (t.val / H) : ℕ) : ZMod x) = t
    rw [Nat.mod_add_div, ZMod.natCast_zmod_val]

theorem cE_apply {k H x : ℕ} [NeZero x] (hx : x = k * H) (s : Fin k) (r : Fin H) :
    cE hx (s, r) = ((r.val + H * s.val : ℕ) : ZMod x) := rfl

theorem cE_succ {k H x : ℕ} [NeZero x] (hx : x = k * H) (s : Fin k) (r r' : Fin H) (h : r'.val = r.val + 1) :
    cE hx (s, r) + 1 = cE hx (s, r') := by
  rw [cE_apply, cE_apply, h]; push_cast; ring

theorem cE_wrap {k H x : ℕ} [NeZero x] [NeZero k] (hx : x = k * H) (s : Fin k) (r r' : Fin H) (h : r.val + 1 = H) (h' : r'.val = 0) :
    cE hx (s, r) + 1 = cE hx (s + 1, r') := by
  rw [cE_apply, cE_apply, h', Nat.zero_add]
  have e1 : ((r.val + H * s.val : ℕ) : ZMod x) + 1 = ((H * (s.val + 1) : ℕ) : ZMod x) := by
    have : H * (s.val + 1) = r.val + H * s.val + 1 := by nlinarith
    rw [this]; push_cast; ring
  rw [e1, Fin.val_add, Fin.val_one', Nat.add_mod_mod, ← ZMod.natCast_mod (H * (s.val + 1)), ← ZMod.natCast_mod (H * _)]
  congr 1
  rw [hx, Nat.mul_comm k H, Nat.mul_mod_mul_left, Nat.mul_mod_mul_left, Nat.mod_mod]

variable {Ω Γ : Type} [Group Ω] [TopologicalSpace Ω] [IsTopologicalGroup Ω] [CompactSpace Ω] [SecondCountableTopology Ω]
  [MeasurableSpace Ω] [BorelSpace Ω] [Group Γ] [TopologicalSpace Γ] [IsTopologicalGroup Γ] [CompactSpace Γ]
  [SecondCountableTopology Γ] [MeasurableSpace Γ] [BorelSpace Γ]
  {μ : Measure Ω} {γ : Measure Γ} [μ.IsHaarMeasure] [γ.IsHaarMeasure] [IsProbabilityMeasure μ] [IsProbabilityMeasure γ]
  {κ : Ω × Γ → Ω → ℝ} {C : ℝ} {n₁ n₂ : ℕ}

/-! ### Units of two windows -/

/-- A slice, the next slice at the border of the two windows, and the inner variables of both windows. -/
abbrev Unt (Ω Γ : Type) (n₁ n₂ : ℕ) := Ω × (Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂))

def rsM (μ : Measure Ω) (γ : Measure Γ) (n₁ n₂ : ℕ) : Measure (Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂)) :=
  μ.prod ((innM μ γ n₁).prod (innM μ γ n₂))

instance : IsProbabilityMeasure (rsM μ γ n₁ n₂) := by unfold rsM; infer_instance
instance : (rsM μ γ n₁ n₂).IsHaarMeasure := by
  haveI h1 : ((innM μ γ n₁).prod (innM μ γ n₂)).IsHaarMeasure := Measure.prod.instIsHaarMeasure _ _
  unfold rsM; exact Measure.prod.instIsHaarMeasure _ _

instance innBorel (n : ℕ) : BorelSpace (Inn Ω Γ n) := Prod.borelSpace
instance innSC (n : ℕ) : SecondCountableTopology (Inn Ω Γ n) := inferInstanceAs (SecondCountableTopology ((Fin n → Ω) × (Fin (n+1) → Γ)))
instance pairBorel : BorelSpace (Inn Ω Γ n₁ × Inn Ω Γ n₂) := Prod.borelSpace
instance restBorel : BorelSpace (Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂)) := Prod.borelSpace
instance untBorel : BorelSpace (Unt Ω Γ n₁ n₂) := Prod.borelSpace
instance untSC : SecondCountableTopology (Unt Ω Γ n₁ n₂) :=
  inferInstanceAs (SecondCountableTopology (Ω × (Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂))))

/-- The pairs (slice, links to the next slice) of a unit. -/
def unit (q : Unt Ω Γ n₁ n₂) : Fin ((n₁+1)+(n₂+1)) → Ω × Γ :=
  Fin.addCases (motive := fun _ => Ω × Γ) (fun i => (fr q.1 q.2.2.1.1 i, q.2.2.1.2 i)) fun j => (fr q.2.1 q.2.2.2.1 j, q.2.2.2.2 j)

theorem unit_left (q : Unt Ω Γ n₁ n₂) (i : Fin (n₁+1)) : unit q (Fin.castAdd (n₂+1) i) = (fr q.1 q.2.2.1.1 i, q.2.2.1.2 i) :=
  Fin.addCases_left (motive := fun _ => Ω × Γ) i
theorem unit_right (q : Unt Ω Γ n₁ n₂) (j : Fin (n₂+1)) : unit q (Fin.natAdd (n₁+1) j) = (fr q.2.1 q.2.2.2.1 j, q.2.2.2.2 j) :=
  Fin.addCases_right (motive := fun _ => Ω × Γ) j

variable {k x : ℕ} [NeZero x] (hx : x = k * ((n₁+1)+(n₂+1)))

/-- The closed chain of the units. -/
def path (q : Fin k → Unt Ω Γ n₁ n₂) (t : ZMod x) : Ω × Γ := unit (q ((cE hx).symm t).1) ((cE hx).symm t).2

theorem path_at (q : Fin k → Unt Ω Γ n₁ n₂) (s : Fin k) (r : Fin ((n₁+1)+(n₂+1))) : path hx q (cE hx (s, r)) = unit (q s) r := by
  unfold path; rw [Equiv.symm_apply_apply]

theorem fr_mul {n : ℕ} (u u' : Ω) (w w' : Fin n → Ω) (i : Fin (n+1)) : fr (u * u') (w * w') i = fr u w i * fr u' w' i := by
  refine Fin.cases rfl (fun i => rfl) i

theorem unit_mul (q q' : Unt Ω Γ n₁ n₂) (r : Fin ((n₁+1)+(n₂+1))) : unit (q * q') r = unit q r * unit q' r := by
  refine Fin.addCases (fun i => ?_) (fun j => ?_) r
  · rw [unit_left, unit_left, unit_left]
    exact Prod.ext (fr_mul _ _ _ _ i) rfl
  · rw [unit_right, unit_right, unit_right]
    exact Prod.ext (fr_mul _ _ _ _ j) rfl

theorem fr_cont {n : ℕ} {X : Type} [TopologicalSpace X] {a : X → Ω} {w : X → Fin n → Ω} (ha : Continuous a) (hw : Continuous w)
    (i : Fin (n+1)) : Continuous fun x => fr (a x) (w x) i := by
  refine Fin.cases ?_ (fun i => ?_) i
  · exact ha
  · exact (continuous_apply i).comp hw

theorem unit_cont (r : Fin ((n₁+1)+(n₂+1))) : Continuous fun q : Unt Ω Γ n₁ n₂ => unit q r := by
  refine Fin.addCases (fun i => ?_) (fun j => ?_) r
  · simp only [unit_left]
    exact (fr_cont continuous_fst (by fun_prop) i).prodMk (by fun_prop)
  · simp only [unit_right]
    exact (fr_cont (by fun_prop) (by fun_prop) j).prodMk (by fun_prop)

theorem path_surj : Function.Surjective (path (Ω := Ω) (Γ := Γ) (n₁ := n₁) (n₂ := n₂) hx) := by
  intro ω
  refine ⟨fun s => ((ω (cE hx (s, Fin.castAdd (n₂+1) 0))).1, ((ω (cE hx (s, Fin.natAdd (n₁+1) 0))).1,
    ((fun i => (ω (cE hx (s, Fin.castAdd (n₂+1) i.succ))).1, fun i => (ω (cE hx (s, Fin.castAdd (n₂+1) i))).2),
     (fun j => (ω (cE hx (s, Fin.natAdd (n₁+1) j.succ))).1, fun j => (ω (cE hx (s, Fin.natAdd (n₁+1) j))).2)))), ?_⟩
  funext t
  obtain ⟨⟨s, r⟩, rfl⟩ := (cE hx).surjective t
  rw [path_at]
  refine Fin.addCases (fun i => ?_) (fun j => ?_) r
  · rw [unit_left]
    refine Prod.ext ?_ rfl
    refine Fin.cases rfl (fun i => rfl) i
  · rw [unit_right]
    refine Prod.ext ?_ rfl
    refine Fin.cases rfl (fun j => rfl) j

theorem path_mp : MeasurePreserving (path (Ω := Ω) (Γ := Γ) hx) (Measure.pi fun _ : Fin k => μ.prod (rsM μ γ n₁ n₂))
    (Measure.pi fun _ : ZMod x => μ.prod γ) := by
  haveI b1 : BorelSpace (Fin k → Unt Ω Γ n₁ n₂) := Pi.borelSpace
  haveI b2 : BorelSpace (ZMod x → Ω × Γ) := Pi.borelSpace
  haveI h1 : (μ.prod (rsM μ γ n₁ n₂)).IsHaarMeasure := Measure.prod.instIsHaarMeasure _ _
  haveI h2 : (μ.prod γ).IsHaarMeasure := Measure.prod.instIsHaarMeasure _ _
  haveI h3 : (Measure.pi fun _ : Fin k => μ.prod (rsM μ γ n₁ n₂)).IsHaarMeasure := Measure.pi.isHaarMeasure _
  haveI h4 : (Measure.pi fun _ : ZMod x => μ.prod γ).IsHaarMeasure := Measure.pi.isHaarMeasure _
  have one : ∀ r : Fin ((n₁+1)+(n₂+1)), unit (1 : Unt Ω Γ n₁ n₂) r = 1 := by
    intro r
    have h := unit_mul (1 : Unt Ω Γ n₁ n₂) 1 r
    rw [mul_one] at h
    exact (mul_eq_left.1 h.symm)
  let f : (Fin k → Unt Ω Γ n₁ n₂) →* (ZMod x → Ω × Γ) :=
    { toFun := path hx, map_one' := funext fun t => one _, map_mul' := fun q q' => funext fun t => unit_mul _ _ _ }
  exact hom_mp f (continuous_pi fun t => (unit_cont _).comp (continuous_apply _)) (path_surj hx)

variable [NeZero k]

/-- The weight of the closed chain of the units. -/
theorem path_wgt (q : Fin k → Unt Ω Γ n₁ n₂) : ∏ t, κ (path hx q t) (path hx q (t+1)).1 =
    ∏ s, wgt κ (q s).1 (q s).2.2.1 (q s).2.1 * wgt κ (q s).2.1 (q s).2.2.2 (q (s+1)).1 := by
  rw [← (cE hx).prod_comp, Fintype.prod_prod_type]
  refine Finset.prod_congr rfl fun s _ => ?_
  rw [Fin.prod_univ_add]
  unfold wgt
  congr 1
  · refine Finset.prod_congr rfl fun i _ => ?_
    rw [path_at, unit_left]
    congr 1
    refine Fin.lastCases ?_ (fun i => ?_) i
    · rw [cE_succ hx s (Fin.castAdd (n₂+1) (Fin.last n₁)) (Fin.natAdd (n₁+1) 0) (by simp), path_at, unit_right, nx_last]; rfl
    · rw [cE_succ hx s (Fin.castAdd (n₂+1) i.castSucc) (Fin.castAdd (n₂+1) i.succ) (by simp), path_at, unit_left, nx_cast]; rfl
  · refine Finset.prod_congr rfl fun j _ => ?_
    rw [path_at, unit_right]
    congr 1
    refine Fin.lastCases ?_ (fun j => ?_) j
    · rw [cE_wrap hx s (Fin.natAdd (n₁+1) (Fin.last n₂)) (Fin.castAdd (n₂+1) 0) (by simp; omega) (by simp), path_at, unit_left,
        nx_last]; rfl
    · rw [cE_succ hx s (Fin.natAdd (n₁+1) j.castSucc) (Fin.natAdd (n₁+1) j.succ) (by simp; omega), path_at, unit_right, nx_cast]; rfl

/-- **Closed chains cut into windows.** -/
theorem closed_units (h : StepKernel κ C) {G₁ : Inn Ω Γ n₁ → ℝ} {G₂ : Inn Ω Γ n₂ → ℝ} (h₁ : BM G₁) (h₂ : BM G₂)
    {Φ : (ZMod x → Ω × Γ) → ℝ} (hΦm : Measurable Φ)
    (hΦ : ∀ q : Fin k → Unt Ω Γ n₁ n₂, Φ (path hx q) = ∏ s, G₁ (q s).2.2.1 * G₂ (q s).2.2.2) :
    ∫ ω, (∏ t, κ (ω t) (ω (t+1)).1) * Φ ω ∂(Measure.pi fun _ : ZMod x => μ.prod γ) =
      ∫ u : Fin k → Ω, ∏ s, ∫ c, winK μ γ κ G₁ (u s) c * winK μ γ κ G₂ c (u (s+1)) ∂μ ∂(Measure.pi fun _ => μ) := by
  have hm := path_mp (μ := μ) (γ := γ) hx
  have hκm : Measurable (Function.uncurry κ) := h.meas.measurable
  have hFm : Measurable fun ω : ZMod x → Ω × Γ => (∏ t, κ (ω t) (ω (t+1)).1) * Φ ω := by
    refine (Finset.measurable_fun_prod _ fun t _ => ?_).mul hΦm
    have m1 : Measurable fun ω : ZMod x → Ω × Γ => (ω t, (ω (t+1)).1) :=
      (measurable_pi_apply t).prodMk (measurable_fst.comp (measurable_pi_apply (t+1)))
    exact hκm.comp m1
  rw [← hm.map_eq, integral_map hm.measurable.aemeasurable hFm.aestronglyMeasurable]
  -- one unit
  let f (u : Ω) (r : Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂)) (v : Ω) : ℝ := (wgt κ u r.2.1 r.1 * G₁ r.2.1) * (wgt κ r.1 r.2.2 v * G₂ r.2.2)
  have e1 : ∀ q : Fin k → Unt Ω Γ n₁ n₂, (∏ t, κ (path hx q t) (path hx q (t+1)).1) * Φ (path hx q) =
      ∏ s, f (q s).1 (q s).2 (q (s+1)).1 := by
    intro q
    rw [path_wgt, hΦ, ← Finset.prod_mul_distrib]
    exact Finset.prod_congr rfl fun s _ => by ring
  simp only [e1]
  obtain ⟨c₁, hc₁⟩ := h₁.2
  obtain ⟨c₂, hc₂⟩ := h₂.2
  have hC := C_nn h
  have hc₁0 : 0 ≤ c₁ := (abs_nonneg _).trans (hc₁ 1)
  have hc₂0 : 0 ≤ c₂ := (abs_nonneg _).trans (hc₂ 1)
  have fm : Measurable fun p : (Ω × Ω) × (Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂)) => f p.1.1 p.2 p.1.2 := by
    have w1 : Measurable fun p : (Ω × Ω) × (Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂)) => wgt κ p.1.1 p.2.2.1 p.2.1 := by
      have m : Measurable fun p : (Ω × Ω) × (Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂)) => ((p.1.1, p.2.1), p.2.2.1) := by fun_prop
      exact (wgt_meas h).measurable.comp m
    have w2 : Measurable fun p : (Ω × Ω) × (Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂)) => wgt κ p.2.1 p.2.2.2 p.1.2 := by
      have m : Measurable fun p : (Ω × Ω) × (Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂)) => ((p.2.1, p.1.2), p.2.2.2) := by fun_prop
      exact (wgt_meas h).measurable.comp m
    have g1 : Measurable fun p : (Ω × Ω) × (Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂)) => G₁ p.2.2.1 :=
      h₁.1.measurable.comp (by fun_prop)
    have g2 : Measurable fun p : (Ω × Ω) × (Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂)) => G₂ p.2.2.2 :=
      h₂.1.measurable.comp (by fun_prop)
    exact (w1.mul g1).mul (w2.mul g2)
  set D := (C^(n₁+1) * c₁) * (C^(n₂+1) * c₂) with hD
  have hD0 : 0 ≤ D := by positivity
  have fb : ∀ u r v, |f u r v| ≤ D := fun u r v => by
    change |(wgt κ u r.2.1 r.1 * G₁ r.2.1) * (wgt κ r.1 r.2.2 v * G₂ r.2.2)| ≤ _
    rw [abs_mul, abs_mul, abs_mul]
    exact mul_le_mul (mul_le_mul (wgt_le h _ _ _) (hc₁ _) (abs_nonneg _) (by positivity))
      (mul_le_mul (wgt_le h _ _ _) (hc₂ _) (abs_nonneg _) (by positivity)) (by positivity) (by positivity)
  -- slices and inner variables apart
  have ha := measurePreserving_arrowProdEquivProdArrow Ω (Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂)) (Fin k) (fun _ => μ)
    fun _ => rsM μ γ n₁ n₂
  let F (p : (Fin k → Ω) × (Fin k → Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂))) : ℝ := ∏ s, f (p.1 s) (p.2 s) (p.1 (s+1))
  have hFmm : Measurable F := Finset.measurable_fun_prod _ fun s _ => by
    have m : Measurable fun p : (Fin k → Ω) × (Fin k → Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂)) => ((p.1 s, p.1 (s+1)), p.2 s) := by fun_prop
    exact fm.comp m
  have hFb : ∀ p, |F p| ≤ D^k := fun p => by
    change |∏ s, f (p.1 s) (p.2 s) (p.1 (s+1))| ≤ _
    rw [Finset.abs_prod]
    calc ∏ s : Fin k, |f (p.1 s) (p.2 s) (p.1 (s+1))| ≤ ∏ _s : Fin k, D :=
          Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun _ _ => fb _ _ _
      _ = D^k := by simp
  have e2 : ∫ q : Fin k → Unt Ω Γ n₁ n₂, ∏ s, f (q s).1 (q s).2 (q (s+1)).1 ∂(Measure.pi fun _ => μ.prod (rsM μ γ n₁ n₂)) =
      ∫ p, F p ∂((Measure.pi fun _ : Fin k => μ).prod (Measure.pi fun _ : Fin k => rsM μ γ n₁ n₂)) := ha.integral_comp' F
  rw [e2, integral_prod _ (prob_integrable hFmm.stronglyMeasurable hFb)]
  refine integral_congr_ae (Eventually.of_forall fun u => ?_)
  change ∫ r : Fin k → Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂), ∏ s, f (u s) (r s) (u (s+1)) ∂(Measure.pi fun _ => rsM μ γ n₁ n₂) = _
  rw [integral_fintype_prod_eq_prod (μ := fun _ : Fin k => rsM μ γ n₁ n₂) (f := fun s r => f (u s) r (u (s+1)))]
  refine Finset.prod_congr rfl fun s _ => ?_
  have hi : Integrable (fun r => f (u s) r (u (s+1))) (μ.prod ((innM μ γ n₁).prod (innM μ γ n₂))) := by
    have m : Measurable fun r : Ω × (Inn Ω Γ n₁ × Inn Ω Γ n₂) => ((u s, u (s+1)), r) := measurable_const.prodMk measurable_id
    exact prob_integrable (fm.comp m).stronglyMeasurable fun r => fb _ _ _
  unfold rsM
  rw [integral_prod _ hi]
  refine integral_congr_ae (Eventually.of_forall fun c => ?_)
  exact integral_prod_mul (μ := innM μ γ n₁) (ν := innM μ γ n₂) (fun p => wgt κ (u s) p c * G₁ p) fun p => wgt κ c p (u (s+1)) * G₂ p

/-- One unit. -/
theorem units_one {K : Ω → Ω → ℝ} : ∫ u : Fin 1 → Ω, ∏ s, K (u s) (u (s+1)) ∂(Measure.pi fun _ => μ) = ∫ u, K u u ∂μ := by
  have h := (measurePreserving_funUnique μ (Fin 1)).integral_comp' (fun u => K u u)
  refine Eq.trans ?_ h
  refine integral_congr_ae (Eventually.of_forall fun V => ?_)
  change ∏ s : Fin 1, K (V s) (V (s+1)) = K (V 0) (V 0)
  rw [Fin.prod_univ_one]; rfl

/-- `m + 2` units: a closed chain of a kernel. -/
theorem units_loop {K : Ω → Ω → ℝ} {c : ℝ} (hK : StronglyMeasurable (Function.uncurry K)) (hc : ∀ u v, |K u v| ≤ c) (m : ℕ) :
    ∫ u : Fin (m+2) → Ω, ∏ s, K (u s) (u (s+1)) ∂(Measure.pi fun _ => μ) = loop μ K m := by
  have h := cycle (μ := μ) hK hc (φ := id) measurable_id false m
  simp only [Bool.false_eq_true, false_and, if_false] at h
  exact h
end YMR110x.Det
#print axioms YMR110x.Det.path_mp
#print axioms YMR110x.Det.closed_units
#print axioms YMR110x.Det.units_loop
