import WinPaths
import Parity
/-!
# YM-R110x: paths of pairs, and the operator of a function of several steps

General measure theory, no lattice.  A step of the path is a pair `(V, g)`: the slice `V : Ω` and the links `g : Γ` from this
slice to the next one.  `κ (V, g) V'` is the weight of the step; `kr γ κ V V' = ∫ κ (V, g) V' dg` is the kernel after the
integration over the links.

* `av2 γ H`: the average of a function of a pair over the links.  `av2_iter`: the averages of the iterates of the kernel of
  pairs are the iterates of `kr` on the average.
* `Dep w A`: `A` depends on the pairs `0, …, w-1` and on the slice of the pair `w`.
* `insA μ γ κ A w h`: the paths of `w` steps with the function `A` and with `h` at the last slice, averaged over the first
  links.  This is the operator that the function `A` of the slices `0, …, w` and of the links between them inserts.
* `J_avg`: only the average of a function of the last pair counts.
* `closed_chain`: the closed chains with two such functions at the distance `j`, and with a map `φ` of the slice in the last
  step, are `∫ insA A₁ w₁ (K^j (insA A₂ w₂ (K^n₀ K(·, φ u)))) u du` with `K = kr γ κ`.
* `insA_BM`, `insA_lin`, `insA_dom`, `insA_even`, `insA_param`: boundedness, linearity, the domination
  `|insA A w h| ≤ a * K^w |h|`, invariance under a symmetry, measurability with a parameter.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x.Win
open MeasureTheory Filter Topology Set
open scoped BigOperators

section Flip
variable {X : Type} [MeasurableSpace X] {ν : Measure X} {K : X → X → ℝ} {σ : X → X}

/-- A symmetry of the kernel moves from the first point into the function. -/
theorem J_flip (hσ : MeasurePreserving σ ν ν) (h2 : ∀ u, σ (σ u) = u) (hK : ∀ u v, K (σ u) (σ v) = K u v) (m : ℕ) :
    ∀ (Φ : (ℕ → X) → ℝ) (u : X), J ν K m Φ (σ u) = J ν K m (fun V => Φ fun i => σ (V i)) u := by
  induction m with
  | zero => intro Φ u; rfl
  | succ m ih =>
    intro Φ u
    rw [J_succ, J_succ, ← int_flip hσ h2 fun v => K (σ u) v * J ν K m (fun V => Φ (ncons (σ u) V)) v]
    refine integral_congr_ae (Eventually.of_forall fun v => ?_)
    change K (σ u) (σ v) * J ν K m (fun V => Φ (ncons (σ u) V)) (σ v) =
      K u v * J ν K m (fun V => Φ fun i => σ (ncons u V i)) v
    rw [hK, ih]
    have e : (fun V : ℕ → X => Φ (ncons (σ u) fun i => σ (V i))) = fun V => Φ fun i => σ (ncons u V i) := by
      funext V
      refine congrArg Φ (funext fun i => ?_)
      cases i <;> rfl
    rw [e]

variable [IsProbabilityMeasure ν] {C : ℝ}

theorem op_BM' (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) {f : X → ℝ} (hf : BM f) :
    BM (op ν K f) := by
  constructor
  · have h1 : StronglyMeasurable (Function.uncurry fun (u v : X) => K u v * f v) :=
      hK.mul (hf.1.comp_measurable measurable_snd)
    exact h1.integral_prod_right (ν := ν)
  · refine ⟨C * hf.2.choose, fun u => abs_integral_le fun v => ?_⟩
    rw [abs_mul]
    exact mul_le_mul (hC u v) (hf.2.choose_spec v) (abs_nonneg _) ((abs_nonneg _).trans (hC u v))

theorem iter_BM' (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) {f : X → ℝ} (hf : BM f)
    (n : ℕ) : BM ((op ν K)^[n] f) := by
  induction n with
  | zero => exact hf
  | succ n ih => rw [Function.iterate_succ', Function.comp]; exact op_BM' hK hC ih
end Flip

variable {Ω Γ : Type} [MeasurableSpace Ω] [MeasurableSpace Γ] {μ : Measure Ω} {γ : Measure Γ} {κ : Ω × Γ → Ω → ℝ} {C : ℝ}

/-- The weight of a step as a kernel of pairs. -/
def kp (κ : Ω × Γ → Ω → ℝ) (p q : Ω × Γ) : ℝ := κ p q.1

/-- The kernel after the integration over the links. -/
def kr (γ : Measure Γ) (κ : Ω × Γ → Ω → ℝ) (u v : Ω) : ℝ := ∫ g, κ (u, g) v ∂γ

/-- The average over the links. -/
def av2 (γ : Measure Γ) (H : Ω × Γ → ℝ) (u : Ω) : ℝ := ∫ g, H (u, g) ∂γ

/-- A bounded measurable weight `κ ≥ 0`. -/
structure StepKernel (κ : Ω × Γ → Ω → ℝ) (C : ℝ) : Prop where
  meas : StronglyMeasurable (Function.uncurry κ)
  bound : ∀ p v, |κ p v| ≤ C
  nonneg : ∀ p v, 0 ≤ κ p v

/-- `A` depends on the pairs `0, …, w-1` and on the slice of the pair `w`. -/
def Dep (w : ℕ) (A : (ℕ → Ω × Γ) → ℝ) : Prop :=
  ∀ V V' : ℕ → Ω × Γ, (∀ i, i < w → V i = V' i) → (V w).1 = (V' w).1 → A V = A V'

omit [MeasurableSpace Ω] [MeasurableSpace Γ] in
theorem Dep.le {w : ℕ} {A : (ℕ → Ω × Γ) → ℝ} (h : Dep w A) (V V' : ℕ → Ω × Γ) (hV : ∀ i, i ≤ w → V i = V' i) :
    A V = A V' := h V V' (fun i hi => hV i hi.le) (by rw [hV w le_rfl])

omit [MeasurableSpace Ω] [MeasurableSpace Γ] in
theorem Dep.cons {w : ℕ} {A : (ℕ → Ω × Γ) → ℝ} (h : Dep (w+1) A) (u : Ω × Γ) : Dep w fun V => A (ncons u V) := by
  intro V V' h1 h2
  refine h _ _ (fun i hi => ?_) h2
  cases i with
  | zero => rfl
  | succ i => exact h1 i (Nat.lt_of_succ_lt_succ hi)

theorem kp_meas (h : StepKernel κ C) : StronglyMeasurable (Function.uncurry (kp κ)) :=
  h.meas.comp_measurable (measurable_fst.prodMk (measurable_fst.comp measurable_snd))

theorem at_BM {H : Ω × Γ → ℝ} (hH : BM H) (w : ℕ) : BM fun V : ℕ → Ω × Γ => H (V w) :=
  ⟨hH.1.comp_measurable (measurable_pi_apply w), hH.2.choose, fun _ => hH.2.choose_spec _⟩

theorem fst_BM {f : Ω → ℝ} (hf : BM f) : BM fun q : Ω × Γ => f q.1 :=
  ⟨hf.1.comp_measurable measurable_fst, hf.2.choose, fun _ => hf.2.choose_spec _⟩

theorem abs_BM {f : Ω → ℝ} (hf : BM f) : BM fun u => |f u| :=
  ⟨hf.1.norm, hf.2.choose, fun u => by rw [abs_abs]; exact hf.2.choose_spec u⟩

section Avg
variable [IsProbabilityMeasure γ]

theorem kr_meas (h : StepKernel κ C) : StronglyMeasurable (Function.uncurry (kr γ κ)) := by
  have h1 : StronglyMeasurable (Function.uncurry fun (p : Ω × Ω) (g : Γ) => κ (p.1, g) p.2) :=
    h.meas.comp_measurable (((measurable_fst.comp measurable_fst).prodMk measurable_snd).prodMk
      (measurable_snd.comp measurable_fst))
  exact h1.integral_prod_right (ν := γ)

theorem av2_BM {H : Ω × Γ → ℝ} (hH : BM H) : BM (av2 γ H) := by
  constructor
  · have h1 : StronglyMeasurable (Function.uncurry fun (u : Ω) (g : Γ) => H (u, g)) := hH.1
    exact h1.integral_prod_right (ν := γ)
  · exact ⟨hH.2.choose, fun u => abs_integral_le fun g => hH.2.choose_spec _⟩

omit [MeasurableSpace Ω] in
theorem av2_fst (f : Ω → ℝ) : av2 γ (fun q : Ω × Γ => f q.1) = f := by
  funext u
  change ∫ _g, f u ∂γ = f u
  simp

variable [IsProbabilityMeasure μ]

theorem av2_op (h : StepKernel κ C) {H : Ω × Γ → ℝ} (hH : BM H) :
    av2 γ (op (μ.prod γ) (kp κ) H) = op μ (kr γ κ) (av2 γ H) := by
  funext u
  have hv := av2_BM (γ := γ) hH
  have e1 : ∀ g, op (μ.prod γ) (kp κ) H (u, g) = ∫ v, κ (u, g) v * av2 γ H v ∂μ := by
    intro g
    change ∫ q, kp κ (u, g) q * H q ∂(μ.prod γ) = _
    rw [integral_prod _ (step_int (ν := μ.prod γ) (kp_meas h) (fun p q => h.bound p q.1) hH (u, g))]
    refine integral_congr_ae (Eventually.of_forall fun v => ?_)
    change ∫ g', κ (u, g) v * H (v, g') ∂γ = κ (u, g) v * ∫ g', H (v, g') ∂γ
    rw [integral_const_mul]
  change ∫ g, op (μ.prod γ) (kp κ) H (u, g) ∂γ = ∫ v, kr γ κ u v * av2 γ H v ∂μ
  simp only [e1]
  have hi : Integrable (Function.uncurry fun (g : Γ) (v : Ω) => κ (u, g) v * av2 γ H v) (γ.prod μ) := by
    refine prob_integrable ?_ (c := C * hv.2.choose) fun p => ?_
    · refine StronglyMeasurable.mul ?_ (hv.1.comp_measurable measurable_snd)
      exact h.meas.comp_measurable ((measurable_const.prodMk measurable_fst).prodMk measurable_snd)
    · change |κ (u, p.1) p.2 * av2 γ H p.2| ≤ _
      rw [abs_mul]
      exact mul_le_mul (h.bound _ _) (hv.2.choose_spec _) (abs_nonneg _) ((abs_nonneg _).trans (h.bound (u, p.1) p.2))
  rw [integral_integral_swap hi]
  refine integral_congr_ae (Eventually.of_forall fun v => ?_)
  change ∫ g, κ (u, g) v * av2 γ H v ∂γ = (∫ g, κ (u, g) v ∂γ) * av2 γ H v
  rw [integral_mul_const]

theorem av2_iter (h : StepKernel κ C) {H : Ω × Γ → ℝ} (hH : BM H) (n : ℕ) :
    av2 γ ((op (μ.prod γ) (kp κ))^[n] H) = (op μ (kr γ κ))^[n] (av2 γ H) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [Function.iterate_succ_apply', Function.iterate_succ_apply', ← ih]
    exact av2_op h (iter_BM' (ν := μ.prod γ) (kp_meas h) (fun p q => h.bound p q.1) hH n)

/-- Only the average of a function of the last pair counts. -/
theorem J_avg (h : StepKernel κ C) {H : Ω × Γ → ℝ} (hH : BM H) (w : ℕ) : ∀ {A : (ℕ → Ω × Γ) → ℝ}, BM A → Dep w A → ∀ u,
    av2 γ (J (μ.prod γ) (kp κ) w fun V => A V * H (V w)) u =
      av2 γ (J (μ.prod γ) (kp κ) w fun V => A V * av2 γ H (V w).1) u := by
  haveI : Nonempty Γ := nonempty_of_isProbabilityMeasure γ
  have hv := fst_BM (Γ := Γ) (av2_BM (γ := γ) hH)
  induction w with
  | zero =>
    intro A _ hD u
    change ∫ g, A (fun _ => (u, g)) * H (u, g) ∂γ = ∫ g, A (fun _ => (u, g)) * av2 γ H u ∂γ
    have e : ∀ g, A (fun _ => (u, g)) = A fun _ => (u, Classical.arbitrary Γ) := fun g =>
      hD _ _ (fun i hi => absurd hi (Nat.not_lt_zero i)) rfl
    simp only [e]
    rw [integral_const_mul, integral_const]
    simp [av2]
  | succ w ih =>
    intro A hA hD u
    refine integral_congr_ae (Eventually.of_forall fun g => ?_)
    have b1 : BM fun V : ℕ → Ω × Γ => A (ncons (u, g) V) * H (V w) := (cons_BM hA (u, g)).mul (at_BM hH w)
    have b2 : BM fun V : ℕ → Ω × Γ => A (ncons (u, g) V) * av2 γ H (V w).1 := (cons_BM hA (u, g)).mul (at_BM hv w)
    have hb : ∀ p q : Ω × Γ, |kp κ p q| ≤ C := fun p q => h.bound p q.1
    have i1 := step_int (ν := μ.prod γ) (kp_meas h) hb (J_BM (ν := μ.prod γ) (kp_meas h) hb w b1) (u, g)
    have i2 := step_int (ν := μ.prod γ) (kp_meas h) hb (J_BM (ν := μ.prod γ) (kp_meas h) hb w b2) (u, g)
    change ∫ q, kp κ (u, g) q * J (μ.prod γ) (kp κ) w (fun V => A (ncons (u, g) V) * H (V w)) q ∂(μ.prod γ) =
      ∫ q, kp κ (u, g) q * J (μ.prod γ) (kp κ) w (fun V => A (ncons (u, g) V) * av2 γ H (V w).1) q ∂(μ.prod γ)
    rw [integral_prod _ i1, integral_prod _ i2]
    refine integral_congr_ae (Eventually.of_forall fun v => ?_)
    change ∫ g', κ (u, g) v * J (μ.prod γ) (kp κ) w (fun V => A (ncons (u, g) V) * H (V w)) (v, g') ∂γ =
      ∫ g', κ (u, g) v * J (μ.prod γ) (kp κ) w (fun V => A (ncons (u, g) V) * av2 γ H (V w).1) (v, g') ∂γ
    rw [integral_const_mul, integral_const_mul]
    exact congrArg (fun z => κ (u, g) v * z) (ih (cons_BM hA (u, g)) (hD.cons (u, g)) v)
end Avg

/-! ### The operator of a function of several steps -/

/-- The operator that the function `A` of the slices `0, …, w` and of the links between them inserts. -/
def insA (μ : Measure Ω) (γ : Measure Γ) (κ : Ω × Γ → Ω → ℝ) (A : (ℕ → Ω × Γ) → ℝ) (w : ℕ) (h : Ω → ℝ) : Ω → ℝ :=
  av2 γ (J (μ.prod γ) (kp κ) w fun V => A V * h (V w).1)

section Ins
variable [IsProbabilityMeasure μ] [IsProbabilityMeasure γ] {A : (ℕ → Ω × Γ) → ℝ} {w : ℕ}

theorem insA_BM (h : StepKernel κ C) (hA : BM A) {φ : Ω → ℝ} (hφ : BM φ) : BM (insA μ γ κ A w φ) :=
  av2_BM (J_BM (ν := μ.prod γ) (kp_meas h) (fun p q => h.bound p q.1) w (hA.mul (at_BM (fst_BM hφ) w)))

theorem insA_lin (h : StepKernel κ C) (hA : BM A) {φ ψ : Ω → ℝ} (hφ : BM φ) (hψ : BM ψ) (c d : ℝ) :
    insA μ γ κ A w (fun v => c * φ v + d * ψ v) = fun u => c * insA μ γ κ A w φ u + d * insA μ γ κ A w ψ u := by
  funext u
  have hb : ∀ p q : Ω × Γ, |kp κ p q| ≤ C := fun p q => h.bound p q.1
  have b1 := hA.mul (at_BM (fst_BM (Γ := Γ) hφ) w)
  have b2 := hA.mul (at_BM (fst_BM (Γ := Γ) hψ) w)
  have j1 := J_BM (ν := μ.prod γ) (kp_meas h) hb w b1
  have j2 := J_BM (ν := μ.prod γ) (kp_meas h) hb w b2
  have e : ∀ g, J (μ.prod γ) (kp κ) w (fun V => A V * (c * φ (V w).1 + d * ψ (V w).1)) (u, g) =
      c * J (μ.prod γ) (kp κ) w (fun V => A V * φ (V w).1) (u, g) +
        d * J (μ.prod γ) (kp κ) w (fun V => A V * ψ (V w).1) (u, g) := by
    intro g
    rw [← J_lin (ν := μ.prod γ) (kp_meas h) hb w b1 b2 c d (u, g)]
    refine congrArg (fun Φ => J (μ.prod γ) (kp κ) w Φ (u, g)) (funext fun V => ?_)
    ring
  change ∫ g, J (μ.prod γ) (kp κ) w (fun V => A V * (c * φ (V w).1 + d * ψ (V w).1)) (u, g) ∂γ = _
  simp only [e]
  have sl : Measurable fun g : Γ => (u, g) := measurable_const.prodMk measurable_id
  have i1 : Integrable (fun g => J (μ.prod γ) (kp κ) w (fun V => A V * φ (V w).1) (u, g)) γ :=
    prob_integrable (j1.1.comp_measurable sl) fun g => j1.2.choose_spec _
  have i2 : Integrable (fun g => J (μ.prod γ) (kp κ) w (fun V => A V * ψ (V w).1) (u, g)) γ :=
    prob_integrable (j2.1.comp_measurable sl) fun g => j2.2.choose_spec _
  rw [integral_add (i1.const_mul c) (i2.const_mul d), integral_const_mul, integral_const_mul]
  rfl

/-- Domination by the iterate of the kernel. -/
theorem insA_dom (h : StepKernel κ C) (hA : BM A) {a : ℝ} (ha : ∀ V, |A V| ≤ a) (ha0 : 0 ≤ a) {φ : Ω → ℝ} (hφ : BM φ)
    (u : Ω) : |insA μ γ κ A w φ u| ≤ a * (op μ (kr γ κ))^[w] (fun v => |φ v|) u := by
  have hb : ∀ p q : Ω × Γ, |kp κ p q| ≤ C := fun p q => h.bound p q.1
  have hφ' := abs_BM hφ
  have b1 := hA.mul (at_BM (fst_BM (Γ := Γ) hφ) w)
  have b2 : BM fun V : ℕ → Ω × Γ => a * |φ (V w).1| :=
    ⟨(at_BM (fst_BM (Γ := Γ) hφ') w).1.const_mul a, a * hφ'.2.choose, fun V => by
      rw [abs_mul, abs_of_nonneg ha0]
      exact mul_le_mul_of_nonneg_left (hφ'.2.choose_spec _) ha0⟩
  have sl : Measurable fun g : Γ => (u, g) := measurable_const.prodMk measurable_id
  have j1 := J_BM (ν := μ.prod γ) (kp_meas h) hb w b1
  have j2 := J_BM (ν := μ.prod γ) (kp_meas h) hb w b2
  have i1 : Integrable (fun g => J (μ.prod γ) (kp κ) w (fun V => A V * φ (V w).1) (u, g)) γ :=
    prob_integrable (j1.1.comp_measurable sl) fun g => j1.2.choose_spec _
  have i2 : Integrable (fun g => J (μ.prod γ) (kp κ) w (fun V => a * |φ (V w).1|) (u, g)) γ :=
    prob_integrable (j2.1.comp_measurable sl) fun g => j2.2.choose_spec _
  have e : av2 γ (J (μ.prod γ) (kp κ) w fun V => a * |φ (V w).1|) u = a * (op μ (kr γ κ))^[w] (fun v => |φ v|) u := by
    have e1 : ∀ q, J (μ.prod γ) (kp κ) w (fun V => a * |φ (V w).1|) q =
        a * (op (μ.prod γ) (kp κ))^[w] (fun q : Ω × Γ => |φ q.1|) q := fun q => by
      rw [J_smul w (fun V => |φ (V w).1|) a q, ← J_point w (fun q : Ω × Γ => |φ q.1|) q]
    change ∫ g, J (μ.prod γ) (kp κ) w (fun V => a * |φ (V w).1|) (u, g) ∂γ = _
    simp only [e1]
    rw [integral_const_mul]
    have e2 := congrFun (av2_iter (μ := μ) (γ := γ) h (fst_BM (Γ := Γ) hφ') w) u
    have e3 : av2 γ (fun q : Ω × Γ => |φ q.1|) = fun v => |φ v| := av2_fst fun v => |φ v|
    rw [e3] at e2
    exact congrArg (fun z => a * z) e2
  rw [← e]
  refine (abs_integral_le_integral_abs).trans (integral_mono i1.abs i2 fun g => ?_)
  refine J_mono (ν := μ.prod γ) (kp_meas h) hb (fun p q => h.nonneg p q.1) w b1 b2 (fun V => ?_) (u, g)
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_right (ha V) (abs_nonneg _)

/-- Invariance under a symmetry `τ` of the slices. -/
theorem insA_even {τ : Ω → Ω} (hτ : MeasurePreserving τ μ μ) (h2 : ∀ u, τ (τ u) = u)
    (hκ : ∀ u g v, κ (τ u, g) (τ v) = κ (u, g) v) (hAτ : ∀ V, A (fun i => (τ (V i).1, (V i).2)) = A V) {φ : Ω → ℝ}
    (hφ : ∀ u, φ (τ u) = φ u) (u : Ω) : insA μ γ κ A w φ (τ u) = insA μ γ κ A w φ u := by
  have hσ : MeasurePreserving (Prod.map τ (id : Γ → Γ)) (μ.prod γ) (μ.prod γ) := hτ.prod (MeasurePreserving.id γ)
  refine integral_congr_ae (Eventually.of_forall fun g => ?_)
  have e := J_flip (K := kp κ) hσ (fun p => Prod.ext (h2 p.1) rfl) (fun p q => hκ p.1 p.2 q.1) w
    (fun V => A V * φ (V w).1) (u, g)
  change J (μ.prod γ) (kp κ) w (fun V => A V * φ (V w).1) (Prod.map τ id (u, g)) = _
  rw [e]
  refine congrArg (fun Φ => J (μ.prod γ) (kp κ) w Φ (u, g)) (funext fun V => ?_)
  change A (fun i => (τ (V i).1, (V i).2)) * φ (τ (V w).1) = A V * φ (V w).1
  rw [hAτ, hφ]

/-- Measurability with a parameter. -/
theorem insA_param (h : StepKernel κ C) (hA : BM A) {H : Ω → Ω → ℝ} {c : ℝ} (hH : StronglyMeasurable (Function.uncurry H))
    (hc : ∀ u v, |H u v| ≤ c) : StronglyMeasurable (Function.uncurry fun u v => insA μ γ κ A w (H u) v) ∧
      ∀ u v, |insA μ γ κ A w (H u) v| ≤ C^w * (hA.2.choose * c) := by
  have hb : ∀ p q : Ω × Γ, |kp κ p q| ≤ C := fun p q => h.bound p q.1
  have hm : StronglyMeasurable (Function.uncurry fun (u : Ω) (V : ℕ → Ω × Γ) => A V * H u (V w).1) :=
    (hA.1.comp_measurable measurable_snd).mul (hH.comp_measurable (measurable_fst.prodMk
      (measurable_fst.comp ((measurable_pi_apply w).comp measurable_snd))))
  obtain ⟨m1, m2⟩ := J_param (ν := μ.prod γ) (kp_meas h) hb w (fun (u : Ω) (V : ℕ → Ω × Γ) => A V * H u (V w).1)
    (hA.2.choose * c) hm fun u V => by
      rw [abs_mul]
      exact mul_le_mul (hA.2.choose_spec V) (hc _ _) (abs_nonneg _) ((abs_nonneg _).trans (hA.2.choose_spec V))
  constructor
  · have h1 : StronglyMeasurable (Function.uncurry fun (p : Ω × Ω) (g : Γ) =>
        J (μ.prod γ) (kp κ) w (fun V => A V * H p.1 (V w).1) (p.2, g)) :=
      m1.comp_measurable ((measurable_fst.comp measurable_fst).prodMk
        ((measurable_snd.comp measurable_fst).prodMk measurable_snd))
    exact h1.integral_prod_right (ν := γ)
  · exact fun u v => abs_integral_le fun g => m2 u (v, g)

omit [IsProbabilityMeasure μ] in
theorem insA_one (φ : Ω → ℝ) : insA μ γ κ (fun _ => 1) 0 φ = φ := by
  funext u
  change ∫ _g, 1 * φ u ∂γ = φ u
  simp
end Ins

/-! ### Closed chains -/

section Closed
variable {X : Type} [MeasurableSpace X] {ν : Measure X} {K : X → X → ℝ}

theorem J_shift (m : ℕ) (B : (ℕ → X) → ℝ) (j : ℕ) (u : X) :
    J ν K (m + j) (fun V => B fun i => V (i + j)) u = (op ν K)^[j] (J ν K m B) u := by
  have h := J_split (ν := ν) (K := K) m B j (fun _ => 1) (fun _ _ _ => rfl) u
  simp only [one_mul] at h
  rw [h, J_point j (J ν K m B) u]

variable [IsProbabilityMeasure μ] [IsProbabilityMeasure γ]

/-- **Closed chains with two functions of several steps.** -/
theorem closed_chain (h : StepKernel κ C) {A₁ A₂ : (ℕ → Ω × Γ) → ℝ} (h₁ : BM A₁) (h₂ : BM A₂) {w₁ w₂ : ℕ}
    (d₁ : Dep w₁ A₁) (d₂ : Dep w₂ A₂) {φ : Ω → Ω} (hφ : Measurable φ) (j n₀ : ℕ) {N : ℕ} (hN : N = n₀ + w₂ + j + w₁) :
    ∫ V : Fin (N+1) → Ω × Γ, (∏ s : Fin N, κ (V s.castSucc) (V s.succ).1) *
        (A₁ (extF V) * A₂ (fun i => extF V (i + j + w₁)) * κ (V (Fin.last N)) (φ (V 0).1))
        ∂(Measure.pi fun _ => μ.prod γ) =
      ∫ u, insA μ γ κ A₁ w₁ ((op μ (kr γ κ))^[j] (insA μ γ κ A₂ w₂ ((op μ (kr γ κ))^[n₀] fun v => kr γ κ v (φ u)))) u
        ∂μ := by
  have hb : ∀ p q : Ω × Γ, |kp κ p q| ≤ C := fun p q => h.bound p q.1
  haveI : Nonempty (Ω × Γ) := nonempty_of_isProbabilityMeasure (μ.prod γ)
  have shm : Measurable fun V : ℕ → Ω × Γ => fun i => V (i + j + w₁) :=
    measurable_pi_lambda _ fun i => measurable_pi_apply _
  have hc₁ : ∀ V, |A₁ V| ≤ h₁.2.choose := h₁.2.choose_spec
  have hc₂ : ∀ V, |A₂ V| ≤ h₂.2.choose := h₂.2.choose_spec
  have hΦ : BM fun V : ℕ → Ω × Γ => A₁ V * A₂ (fun i => V (i + j + w₁)) * κ (V N) (φ (V 0).1) := by
    have hpm : Measurable fun V : ℕ → Ω × Γ => (V N, φ (V 0).1) :=
      (measurable_pi_apply N).prodMk (hφ.comp (measurable_fst.comp (measurable_pi_apply 0)))
    have hkm : StronglyMeasurable fun V : ℕ → Ω × Γ => κ (V N) (φ (V 0).1) := h.meas.comp_measurable hpm
    refine ⟨(h₁.1.mul (h₂.1.comp_measurable shm)).mul hkm, h₁.2.choose * h₂.2.choose * C, fun V => ?_⟩
    rw [abs_mul, abs_mul]
    exact mul_le_mul (mul_le_mul (hc₁ V) (hc₂ _) (abs_nonneg _) ((abs_nonneg _).trans (hc₁ V))) (h.bound _ _)
      (abs_nonneg _) (mul_nonneg ((abs_nonneg _).trans (hc₁ V)) ((abs_nonneg _).trans (hc₂ V)))
  have h3 := chain_J (ν := μ.prod γ) (kp_meas h) hb N _ hΦ
  have e0 : ∀ V : Fin (N+1) → Ω × Γ, extF V 0 = V 0 := fun V => extF_apply V (Nat.succ_pos N)
  have eN : ∀ V : Fin (N+1) → Ω × Γ, extF V N = V (Fin.last N) := fun V => extF_apply V (Nat.lt_succ_self N)
  simp only [e0, eN] at h3
  refine h3.trans ?_
  rw [integral_prod _ (J_BM (ν := μ.prod γ) (kp_meas h) hb N hΦ).integrable]
  refine integral_congr_ae (Eventually.of_forall fun u => ?_)
  -- the functions of the pairs, for a fixed first slice
  let k0 : Ω × Γ → ℝ := fun q => κ q (φ u)
  have hk0 : BM k0 := ⟨h.meas.comp_measurable (measurable_id.prodMk measurable_const), C, fun q => h.bound _ _⟩
  let Zf : Ω × Γ → ℝ := (op (μ.prod γ) (kp κ))^[n₀] k0
  have hZ : BM Zf := iter_BM' (ν := μ.prod γ) (kp_meas h) hb hk0 n₀
  let Yf : Ω × Γ → ℝ := J (μ.prod γ) (kp κ) w₂ fun V => A₂ V * Zf (V w₂)
  have hY : BM Yf := J_BM (ν := μ.prod γ) (kp_meas h) hb w₂ (h₂.mul (at_BM hZ w₂))
  let Hf : Ω × Γ → ℝ := (op (μ.prod γ) (kp κ))^[j] Yf
  have hH : BM Hf := iter_BM' (ν := μ.prod γ) (kp_meas h) hb hY j
  have key : ∀ g, J (μ.prod γ) (kp κ) N (fun V => A₁ V * A₂ (fun i => V (i + j + w₁)) * κ (V N) (φ (V 0).1)) (u, g) =
      J (μ.prod γ) (kp κ) w₁ (fun V => A₁ V * Hf (V w₁)) (u, g) := by
    intro g
    let B₂ : (ℕ → Ω × Γ) → ℝ := fun V => A₂ V * (fun V' : ℕ → Ω × Γ => k0 (V' n₀)) fun i => V (i + w₂)
    let B₁ : (ℕ → Ω × Γ) → ℝ := fun V => B₂ fun i => V (i + j)
    have s1 : J (μ.prod γ) (kp κ) N (fun V => A₁ V * A₂ (fun i => V (i + j + w₁)) * κ (V N) (φ (V 0).1)) (u, g) =
        J (μ.prod γ) (kp κ) (n₀ + w₂ + j + w₁) (fun V => A₁ V * B₁ fun i => V (i + w₁)) (u, g) := by
      subst hN
      refine J_congr _ fun V hV => ?_
      change A₁ V * A₂ (fun i => V (i + j + w₁)) * κ (V (n₀ + w₂ + j + w₁)) (φ (V 0).1) =
        A₁ V * (A₂ (fun i => V (i + j + w₁)) * κ (V (n₀ + w₂ + j + w₁)) (φ u))
      rw [hV, mul_assoc]
    have s2 := J_split (ν := μ.prod γ) (K := kp κ) (n₀ + w₂ + j) B₁ w₁ A₁ d₁.le (u, g)
    have s3 : J (μ.prod γ) (kp κ) (n₀ + w₂ + j) B₁ = Hf := by
      funext q
      rw [show J (μ.prod γ) (kp κ) (n₀ + w₂ + j) B₁ q = _ from J_shift (n₀ + w₂) B₂ j q]
      have s4 : J (μ.prod γ) (kp κ) (n₀ + w₂) B₂ = Yf := by
        funext q'
        rw [show J (μ.prod γ) (kp κ) (n₀ + w₂) B₂ q' = _ from
          J_split (ν := μ.prod γ) (K := kp κ) n₀ (fun V' => k0 (V' n₀)) w₂ A₂ d₂.le q']
        have s5 : J (μ.prod γ) (kp κ) n₀ (fun V' => k0 (V' n₀)) = Zf := funext fun q'' => J_point n₀ k0 q''
        rw [s5]
      rw [s4]
    rw [s1, s2, s3]
  change ∫ g, J (μ.prod γ) (kp κ) N (fun V => A₁ V * A₂ (fun i => V (i + j + w₁)) * κ (V N) (φ (V 0).1)) (u, g) ∂γ = _
  simp only [key]
  have a1 : av2 γ Zf = (op μ (kr γ κ))^[n₀] fun v => kr γ κ v (φ u) := av2_iter h hk0 n₀
  have a2 : av2 γ Yf = insA μ γ κ A₂ w₂ (av2 γ Zf) := funext fun v => J_avg h hZ w₂ h₂ d₂ v
  have a3 : av2 γ Hf = (op μ (kr γ κ))^[j] (av2 γ Yf) := av2_iter h hY j
  have a4 : av2 γ (J (μ.prod γ) (kp κ) w₁ fun V => A₁ V * Hf (V w₁)) u = insA μ γ κ A₁ w₁ (av2 γ Hf) u :=
    J_avg h hH w₁ h₁ d₁ u
  rw [a3, a2, a1] at a4
  exact a4
end Closed

end YMR110x.Win
#print axioms YMR110x.Win.insA_dom
#print axioms YMR110x.Win.insA_even
#print axioms YMR110x.Win.insA_param
#print axioms YMR110x.Win.closed_chain
