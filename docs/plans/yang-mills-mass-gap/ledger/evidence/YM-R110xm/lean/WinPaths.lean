import GapLimit
/-!
# YM-R110x: nested integrals over paths of a kernel

General measure theory, no lattice.  `ν` is a probability measure on `X`, `K` a bounded measurable kernel (it need not be
symmetric).  Functions of a path are functions `Φ` of a sequence `ℕ → X`; a path of `m` steps uses the members `0, …, m`.

* `J ν K m Φ u`: the integral over all paths `u = V 0, V 1, …, V m` of `K (V 0) (V 1) ⋯ K (V (m-1)) (V m) * Φ V`, defined as
  a nested integral.
* `chain_J`: the integral over all chains `V : Fin (m+1) → X` of the product of the kernels times `Φ` is `∫ J m Φ`.
* `J_split`: if `A` depends on the members `0, …, w` only, the paths of `A V * B (V (· + w))` with `m + w` steps are the paths
  of `A V * J m B (V w)` with `w` steps.
* `J_point`: the paths of a function of the last member are the iterates of the operator of `K`.
* `J_param`, `J_BM`: measurability (also with a parameter) and bounds;  `J_smul`, `J_lin`: linearity;  `J_mono`: domination
  for a kernel `K ≥ 0`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x.Win
open MeasureTheory Filter Topology Set
open scoped BigOperators

variable {X : Type} [MeasurableSpace X] {ν : Measure X} {K : X → X → ℝ} {C : ℝ}

/-- The sequence with the new first member `u`. -/
def ncons (u : X) (V : ℕ → X) : ℕ → X
  | 0 => u
  | i+1 => V i

theorem ncons_meas : Measurable fun p : X × (ℕ → X) => ncons p.1 p.2 := by
  refine measurable_pi_lambda _ fun i => ?_
  cases i with
  | zero => exact measurable_fst
  | succ i => exact (measurable_pi_apply i).comp measurable_snd

/-- The nested integral over the paths of `m` steps that start at `u`. -/
def J (ν : Measure X) (K : X → X → ℝ) : ℕ → ((ℕ → X) → ℝ) → X → ℝ
  | 0, Φ => fun u => Φ fun _ => u
  | m+1, Φ => fun u => ∫ v, K u v * J ν K m (fun V => Φ (ncons u V)) v ∂ν

theorem J_succ (m : ℕ) (Φ : (ℕ → X) → ℝ) (u : X) :
    J ν K (m+1) Φ u = ∫ v, K u v * J ν K m (fun V => Φ (ncons u V)) v ∂ν := rfl

/-- Only the paths that start at `u` count. -/
theorem J_congr (m : ℕ) {Φ Ψ : (ℕ → X) → ℝ} {u : X} (h : ∀ V : ℕ → X, V 0 = u → Φ V = Ψ V) :
    J ν K m Φ u = J ν K m Ψ u := by
  cases m with
  | zero => exact h _ rfl
  | succ m =>
    have e : (fun V => Φ (ncons u V)) = fun V => Ψ (ncons u V) := funext fun V => h _ rfl
    rw [J_succ, J_succ, e]

theorem J_smul (m : ℕ) : ∀ (Φ : (ℕ → X) → ℝ) (c : ℝ) (u : X), J ν K m (fun V => c * Φ V) u = c * J ν K m Φ u := by
  induction m with
  | zero => intro Φ c u; rfl
  | succ m ih =>
    intro Φ c u
    rw [J_succ, J_succ, ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun v => ?_)
    change K u v * J ν K m (fun V => c * Φ (ncons u V)) v = c * (K u v * J ν K m (fun V => Φ (ncons u V)) v)
    rw [ih (fun V => Φ (ncons u V)) c v]; ring

/-- **Composition.**  The first `w` steps and the other `m` steps. -/
theorem J_split (m : ℕ) (B : (ℕ → X) → ℝ) (w : ℕ) : ∀ A : (ℕ → X) → ℝ,
    (∀ V V' : ℕ → X, (∀ i, i ≤ w → V i = V' i) → A V = A V') → ∀ u,
      J ν K (m + w) (fun V => A V * B fun i => V (i + w)) u = J ν K w (fun V => A V * J ν K m B (V w)) u := by
  induction w with
  | zero =>
    intro A hA u
    change J ν K m (fun V => A V * B fun i => V i) u = A (fun _ => u) * J ν K m B u
    rw [← J_smul]
    refine J_congr m fun V hV => ?_
    change A V * B V = A (fun _ => u) * B V
    rw [hA V (fun _ => u) fun i hi => by rw [Nat.le_zero.1 hi, hV]]
  | succ w ih =>
    intro A hA u
    change ∫ v, K u v * J ν K (m + w) (fun V => A (ncons u V) * B fun i => ncons u V (i + (w+1))) v ∂ν =
      ∫ v, K u v * J ν K w (fun V => A (ncons u V) * J ν K m B (ncons u V (w+1))) v ∂ν
    refine integral_congr_ae (Eventually.of_forall fun v => ?_)
    have hA' : ∀ V V' : ℕ → X, (∀ i, i ≤ w → V i = V' i) → A (ncons u V) = A (ncons u V') := by
      intro V V' hV
      refine hA _ _ fun i hi => ?_
      cases i with
      | zero => rfl
      | succ i => exact hV i (Nat.le_of_succ_le_succ hi)
    exact congrArg (fun z => K u v * z) (ih (fun V => A (ncons u V)) hA' v)

/-- The paths of a function of the last member. -/
theorem J_point (j : ℕ) (Y : X → ℝ) : ∀ u, J ν K j (fun V => Y (V j)) u = (op ν K)^[j] Y u := by
  induction j with
  | zero => intro u; rfl
  | succ j ih =>
    intro u
    rw [J_succ, Function.iterate_succ_apply']
    change ∫ v, K u v * J ν K j (fun V => Y (V j)) v ∂ν = ∫ v, K u v * (op ν K)^[j] Y v ∂ν
    exact integral_congr_ae (Eventually.of_forall fun v => congrArg (fun z => K u v * z) (ih v))

variable [IsProbabilityMeasure ν]

/-- Measurability with a parameter, and a bound. -/
theorem J_param (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) (m : ℕ) :
    ∀ {P : Type} [MeasurableSpace P] (Φ : P → (ℕ → X) → ℝ) (c : ℝ), StronglyMeasurable (Function.uncurry Φ) →
      (∀ p V, |Φ p V| ≤ c) →
      StronglyMeasurable (fun q : P × X => J ν K m (Φ q.1) q.2) ∧ ∀ p u, |J ν K m (Φ p) u| ≤ C^m * c := by
  haveI : Nonempty X := nonempty_of_isProbabilityMeasure ν
  have hC0 : 0 ≤ C := (abs_nonneg _).trans (hC (Classical.arbitrary X) (Classical.arbitrary X))
  induction m with
  | zero =>
    intro P _ Φ c hΦ hc
    refine ⟨?_, fun p u => by rw [pow_zero, one_mul]; exact hc p fun _ => u⟩
    have h1 : Measurable fun q : P × X => (q.1, fun _ : ℕ => q.2) :=
      measurable_fst.prodMk (measurable_pi_lambda _ fun _ => measurable_snd)
    exact hΦ.comp_measurable h1
  | succ m ih =>
    intro P _ Φ c hΦ hc
    have h1 : Measurable fun r : (P × X) × (ℕ → X) => (r.1.1, ncons r.1.2 r.2) :=
      (measurable_fst.comp measurable_fst).prodMk
        (ncons_meas.comp ((measurable_snd.comp measurable_fst).prodMk measurable_snd))
    obtain ⟨m1, m2⟩ := ih (fun (q : P × X) V => Φ q.1 (ncons q.2 V)) c (hΦ.comp_measurable h1) (fun q V => hc _ _)
    constructor
    · have h2 : StronglyMeasurable (Function.uncurry fun (q : P × X) (v : X) =>
          K q.2 v * J ν K m (fun V => Φ q.1 (ncons q.2 V)) v) := by
        refine StronglyMeasurable.mul ?_ m1
        exact hK.comp_measurable ((measurable_snd.comp measurable_fst).prodMk measurable_snd)
      exact h2.integral_prod_right (ν := ν)
    · intro p u
      change |∫ v, K u v * J ν K m (fun V => Φ p (ncons u V)) v ∂ν| ≤ _
      refine abs_integral_le fun v => ?_
      rw [abs_mul, pow_succ', mul_assoc]
      exact mul_le_mul (hC u v) (m2 (p, u) v) (abs_nonneg _) hC0

theorem J_BM (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) (m : ℕ) {Φ : (ℕ → X) → ℝ}
    (hΦ : BM Φ) : BM (J ν K m Φ) := by
  obtain ⟨m1, m2⟩ := J_param (ν := ν) hK hC m (fun _ : Unit => Φ) hΦ.2.choose (hΦ.1.comp_measurable measurable_snd)
    (fun _ V => hΦ.2.choose_spec V)
  have h1 : Measurable fun u : X => ((), u) := measurable_const.prodMk measurable_id
  exact ⟨m1.comp_measurable h1, _, m2 ()⟩

omit [IsProbabilityMeasure ν] in
theorem cons_BM {Φ : (ℕ → X) → ℝ} (hΦ : BM Φ) (u : X) : BM fun V => Φ (ncons u V) :=
  ⟨hΦ.1.comp_measurable (ncons_meas.comp (measurable_const.prodMk measurable_id)), hΦ.2.choose,
    fun _ => hΦ.2.choose_spec _⟩

theorem step_int (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) {f : X → ℝ} (hf : BM f)
    (u : X) : Integrable (fun v => K u v * f v) ν :=
  prob_integrable ((hK.comp_measurable (measurable_const.prodMk measurable_id)).mul hf.1) (c := C * hf.2.choose) fun v => by
    rw [abs_mul]
    exact mul_le_mul (hC u v) (hf.2.choose_spec v) (abs_nonneg _) ((abs_nonneg _).trans (hC u v))

theorem J_lin (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) (m : ℕ) :
    ∀ {Φ Ψ : (ℕ → X) → ℝ}, BM Φ → BM Ψ → ∀ (a b : ℝ) (u : X),
      J ν K m (fun V => a * Φ V + b * Ψ V) u = a * J ν K m Φ u + b * J ν K m Ψ u := by
  induction m with
  | zero => intro Φ Ψ _ _ a b u; rfl
  | succ m ih =>
    intro Φ Ψ hΦ hΨ a b u
    have h1 := step_int (ν := ν) hK hC (J_BM (ν := ν) hK hC m (cons_BM hΦ u)) u
    have h2 := step_int (ν := ν) hK hC (J_BM (ν := ν) hK hC m (cons_BM hΨ u)) u
    rw [J_succ, J_succ, J_succ, ← integral_const_mul, ← integral_const_mul,
      ← integral_add (h1.const_mul a) (h2.const_mul b)]
    refine integral_congr_ae (Eventually.of_forall fun v => ?_)
    change K u v * J ν K m (fun V => a * Φ (ncons u V) + b * Ψ (ncons u V)) v = _
    rw [ih (cons_BM hΦ u) (cons_BM hΨ u) a b v]; ring

/-- Domination, for a kernel `K ≥ 0`. -/
theorem J_mono (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) (h0 : ∀ u v, 0 ≤ K u v) (m : ℕ) :
    ∀ {Φ Ψ : (ℕ → X) → ℝ}, BM Φ → BM Ψ → (∀ V, |Φ V| ≤ Ψ V) → ∀ u, |J ν K m Φ u| ≤ J ν K m Ψ u := by
  induction m with
  | zero => intro Φ Ψ _ _ h u; exact h _
  | succ m ih =>
    intro Φ Ψ hΦ hΨ h u
    have h1 := step_int (ν := ν) hK hC (J_BM (ν := ν) hK hC m (cons_BM hΦ u)) u
    have h2 := step_int (ν := ν) hK hC (J_BM (ν := ν) hK hC m (cons_BM hΨ u)) u
    rw [J_succ, J_succ]
    refine (abs_integral_le_integral_abs).trans (integral_mono h1.abs h2 fun v => ?_)
    change |K u v * J ν K m (fun V => Φ (ncons u V)) v| ≤ K u v * J ν K m (fun V => Ψ (ncons u V)) v
    rw [abs_mul, abs_of_nonneg (h0 u v)]
    exact mul_le_mul_of_nonneg_left (ih (cons_BM hΦ u) (cons_BM hΨ u) (fun V => h _) v) (h0 u v)

/-! ### Chains with finitely many points -/

/-- A chain of `m+1` points as a sequence that is constant from the last point on. -/
def extF {m : ℕ} (V : Fin (m+1) → X) : ℕ → X := fun i => V ⟨min i m, Nat.lt_succ_of_le (min_le_right i m)⟩

omit [IsProbabilityMeasure ν] in
theorem extF_meas {m : ℕ} : Measurable (extF (X := X) (m := m)) := measurable_pi_lambda _ fun _ => measurable_pi_apply _

omit [MeasurableSpace X] in
theorem extF_cons {m : ℕ} (W : Fin (m+2) → X) : extF W = ncons (W 0) (extF fun j : Fin (m+1) => W j.succ) := by
  funext i
  cases i with
  | zero => exact congrArg W (Fin.ext (Nat.zero_min _))
  | succ i =>
    refine congrArg W (Fin.ext ?_)
    change min (i+1) (m+1) = min i m + 1
    omega

omit [MeasurableSpace X] in
theorem extF_apply {m : ℕ} (V : Fin (m+1) → X) {i : ℕ} (hi : i < m+1) : extF V i = V ⟨i, hi⟩ :=
  congrArg V (Fin.ext (Nat.min_eq_left (Nat.lt_succ_iff.1 hi)))

/-- The integral over all chains is the integral of the nested integral. -/
theorem chain_J (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) (m : ℕ) :
    ∀ Φ : (ℕ → X) → ℝ, BM Φ →
      ∫ V : Fin (m+1) → X, (∏ s : Fin m, K (V s.castSucc) (V s.succ)) * Φ (extF V) ∂(Measure.pi fun _ => ν) =
        ∫ u, J ν K m Φ u ∂ν := by
  haveI : Nonempty X := nonempty_of_isProbabilityMeasure ν
  have hC0 : 0 ≤ C := (abs_nonneg _).trans (hC (Classical.arbitrary X) (Classical.arbitrary X))
  induction m with
  | zero =>
    intro Φ _
    have h := (measurePreserving_funUnique ν (Fin 1)).integral_comp' (fun u => Φ fun _ => u)
    refine Eq.trans ?_ h
    refine integral_congr_ae (Eventually.of_forall fun V => ?_)
    change (∏ s : Fin 0, K (V s.castSucc) (V s.succ)) * Φ (extF V) = Φ fun _ => V 0
    rw [Fin.prod_univ_zero, one_mul]
    exact congrArg Φ (funext fun i => congrArg V (Fin.ext (Nat.min_zero i)))
  | succ m ih =>
    intro Φ hΦ
    obtain ⟨hΦm, c, hc⟩ := hΦ
    have hc0 : 0 ≤ c := (abs_nonneg _).trans (hc fun _ => Classical.arbitrary X)
    let G (p : X × (Fin (m+1) → X)) : ℝ :=
      (∏ s : Fin m, K (p.2 s.castSucc) (p.2 s.succ)) * (K p.1 (p.2 0) * Φ (ncons p.1 (extF p.2)))
    have hGm : StronglyMeasurable G := by
      refine StronglyMeasurable.mul ?_ (StronglyMeasurable.mul ?_ ?_)
      · refine Finset.stronglyMeasurable_fun_prod _ fun s _ => ?_
        have h1 : Measurable fun p : X × (Fin (m+1) → X) => (p.2 s.castSucc, p.2 s.succ) := by fun_prop
        exact hK.comp_measurable h1
      · have h1 : Measurable fun p : X × (Fin (m+1) → X) => (p.1, p.2 0) := by fun_prop
        exact hK.comp_measurable h1
      · exact hΦm.comp_measurable (ncons_meas.comp (measurable_fst.prodMk (extF_meas.comp measurable_snd)))
    have hGb : ∀ p, |G p| ≤ C^m * (C * c) := by
      intro p
      change |(∏ s : Fin m, K (p.2 s.castSucc) (p.2 s.succ)) * (K p.1 (p.2 0) * Φ (ncons p.1 (extF p.2)))| ≤ _
      rw [abs_mul, abs_mul, Finset.abs_prod]
      refine mul_le_mul ?_ (mul_le_mul (hC _ _) (hc _) (abs_nonneg _) hC0) (by positivity) (by positivity)
      calc ∏ s : Fin m, |K (p.2 s.castSucc) (p.2 s.succ)| ≤ ∏ _s : Fin m, C :=
            Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun _ _ => hC _ _
        _ = C^m := by simp
    have hmp := measurePreserving_piFinSuccAbove (fun _ : Fin (m+2) => ν) 0
    have e1 : ∀ V : Fin (m+2) → X, (∏ s : Fin (m+1), K (V s.castSucc) (V s.succ)) * Φ (extF V) =
        G (MeasurableEquiv.piFinSuccAbove (fun _ : Fin (m+2) => X) 0 V) := by
      intro V
      rw [Fin.prod_univ_succ, extF_cons]
      change _ = (∏ s : Fin m, K (V s.castSucc.succ) (V s.succ.succ)) *
        (K (V 0) (V (Fin.succ 0)) * Φ (ncons (V 0) (extF fun j : Fin (m+1) => V j.succ)))
      simp only [Fin.succ_castSucc, Fin.castSucc_zero]
      ring
    simp only [e1]
    rw [hmp.integral_comp' G, integral_prod _ (prob_integrable hGm hGb)]
    refine integral_congr_ae (Eventually.of_forall fun u => ?_)
    change ∫ V : Fin (m+1) → X, (∏ s : Fin m, K (V s.castSucc) (V s.succ)) * (K u (V 0) * Φ (ncons u (extF V)))
      ∂(Measure.pi fun _ => ν) = _
    have hB : BM fun V : ℕ → X => K u (V 0) * Φ (ncons u V) :=
      ⟨(hK.comp_measurable (measurable_const.prodMk (measurable_pi_apply 0))).mul
        (hΦm.comp_measurable (ncons_meas.comp (measurable_const.prodMk measurable_id))), C * c, fun V => by
          rw [abs_mul]; exact mul_le_mul (hC _ _) (hc _) (abs_nonneg _) hC0⟩
    have h2 := ih (fun V : ℕ → X => K u (V 0) * Φ (ncons u V)) hB
    have e2 : ∀ V : Fin (m+1) → X, extF V 0 = V 0 := fun V => extF_apply V (Nat.succ_pos m)
    simp only [e2] at h2
    rw [h2, J_succ]
    refine integral_congr_ae (Eventually.of_forall fun v => ?_)
    change J ν K m (fun V => K u (V 0) * Φ (ncons u V)) v = K u v * J ν K m (fun V => Φ (ncons u V)) v
    rw [← J_smul]
    exact J_congr m fun V hV => by rw [hV]

end YMR110x.Win
#print axioms YMR110x.Win.J_split
#print axioms YMR110x.Win.J_param
#print axioms YMR110x.Win.J_mono
#print axioms YMR110x.Win.chain_J
