import GapLimit
/-!
# YM-R110x: chains of kernels with a function at an interior point

General measure theory.  `Kernels.chain` computes the integral over chains `V 0, …, V m` of a product of kernels with a
function of the two ends.  Here a function may sit at every point of the chain:

* `dress μ K m g φ = g 0 · K (g 1 · K (… K (g m · φ)))`, and `chainD`: the integral over chains with the factors
  `g t (V t)` is an iterated operator with these multipliers.
* `dress_at`: with one multiplier `G` at the point `p` it is `K^p (G · K^(m-p) φ)`.
* `cycle_ins`: closed chains of `m+2` kernels, with a symmetry `φ` in the last step if `b = true`, a function `F` at the
  point 0 and a function `G` at the point `q`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped BigOperators

variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {K : Ω → Ω → ℝ} {C : ℝ}

/-- The iterate with multipliers: `dress μ K m g φ = g 0 · K (g 1 · K (… K (g m · φ)))`. -/
def dress (μ : Measure Ω) (K : Ω → Ω → ℝ) : ℕ → (ℕ → Ω → ℝ) → (Ω → ℝ) → Ω → ℝ
  | 0, g, φ => fun a => g 0 a * φ a
  | m+1, g, φ => fun a => g 0 a * op μ K (dress μ K m (fun t => g (t+1)) φ) a

omit [IsProbabilityMeasure μ] in
theorem dress_smul (m : ℕ) : ∀ (g : ℕ → Ω → ℝ) (c : ℝ) (φ : Ω → ℝ),
    dress μ K m g (fun v => c * φ v) = fun a => c * dress μ K m g φ a := by
  induction m with
  | zero =>
    intro g c φ
    funext a
    change g 0 a * (c * φ a) = c * (g 0 a * φ a)
    ring
  | succ m ih =>
    intro g c φ
    funext a
    change g 0 a * op μ K (dress μ K m (fun t => g (t+1)) (fun v => c * φ v)) a =
      c * (g 0 a * op μ K (dress μ K m (fun t => g (t+1)) φ) a)
    rw [ih, op_smul]; ring

theorem chainD (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) (m : ℕ) :
    ∀ (g : ℕ → Ω → ℝ) (cg : ℝ), (∀ t, StronglyMeasurable (g t)) → (∀ t a, |g t a| ≤ cg) →
    ∀ F : Ω → Ω → ℝ, StronglyMeasurable (Function.uncurry F) → (∃ c, ∀ u v, |F u v| ≤ c) →
      ∫ V : Fin (m+1) → Ω, (∏ t : Fin m, K (V t.castSucc) (V t.succ)) * (∏ t : Fin (m+1), g t (V t)) *
        F (V 0) (V (Fin.last m)) ∂(Measure.pi fun _ => μ) = ∫ u, dress μ K m g (F u) u ∂μ := by
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  have hC0 : 0 ≤ C := (abs_nonneg _).trans (hC (Classical.arbitrary Ω) (Classical.arbitrary Ω))
  induction m with
  | zero =>
    intro g cg _ _ F _ _
    have h := (measurePreserving_funUnique μ (Fin 1)).integral_comp' (fun u => g 0 u * F u u)
    have e0 : ∀ u, dress μ K 0 g (F u) u = g 0 u * F u u := fun u => rfl
    simp only [e0]
    refine Eq.trans ?_ h
    refine integral_congr_ae (Eventually.of_forall fun V => ?_)
    change (∏ t : Fin 0, K (V t.castSucc) (V t.succ)) * (∏ t : Fin 1, g t (V t)) * F (V 0) (V (Fin.last 0)) =
      g 0 (V 0) * F (V 0) (V 0)
    rw [Fin.prod_univ_zero, one_mul, Fin.prod_univ_one]; rfl
  | succ m ih =>
    rintro g cg hg hgb F hF ⟨c, hc⟩
    have hc0 : 0 ≤ c := (abs_nonneg _).trans (hc (Classical.arbitrary Ω) (Classical.arbitrary Ω))
    have hcg0 : 0 ≤ cg := (abs_nonneg _).trans (hgb 0 (Classical.arbitrary Ω))
    let Gp (p : Ω × (Fin (m+1) → Ω)) : ℝ :=
      (∏ t : Fin m, K (p.2 t.castSucc) (p.2 t.succ)) * (∏ t : Fin (m+1), g (t+1) (p.2 t)) *
        (g 0 p.1 * K p.1 (p.2 0) * F p.1 (p.2 (Fin.last m)))
    have hGm : StronglyMeasurable Gp := by
      refine StronglyMeasurable.mul (StronglyMeasurable.mul ?_ ?_) (StronglyMeasurable.mul (StronglyMeasurable.mul ?_ ?_) ?_)
      · refine Finset.stronglyMeasurable_fun_prod _ fun t _ => ?_
        have h1 : Measurable fun p : Ω × (Fin (m+1) → Ω) => (p.2 t.castSucc, p.2 t.succ) := by fun_prop
        exact hK.comp_measurable h1
      · refine Finset.stronglyMeasurable_fun_prod _ fun t _ => ?_
        have h1 : Measurable fun p : Ω × (Fin (m+1) → Ω) => p.2 t := by fun_prop
        exact (hg (t+1)).comp_measurable h1
      · exact (hg 0).comp_measurable measurable_fst
      · have h1 : Measurable fun p : Ω × (Fin (m+1) → Ω) => (p.1, p.2 0) := by fun_prop
        exact hK.comp_measurable h1
      · have h1 : Measurable fun p : Ω × (Fin (m+1) → Ω) => (p.1, p.2 (Fin.last m)) := by fun_prop
        exact hF.comp_measurable h1
    have hGb : ∀ p, |Gp p| ≤ C^m * cg^(m+1) * (cg * C * c) := by
      intro p
      change |(∏ t : Fin m, K (p.2 t.castSucc) (p.2 t.succ)) * (∏ t : Fin (m+1), g (t+1) (p.2 t)) *
        (g 0 p.1 * K p.1 (p.2 0) * F p.1 (p.2 (Fin.last m)))| ≤ _
      rw [abs_mul, abs_mul, abs_mul, abs_mul, Finset.abs_prod, Finset.abs_prod]
      have h1 : ∏ t : Fin m, |K (p.2 t.castSucc) (p.2 t.succ)| ≤ C^m := by
        calc ∏ t : Fin m, |K (p.2 t.castSucc) (p.2 t.succ)| ≤ ∏ _t : Fin m, C :=
              Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun _ _ => hC _ _
          _ = C^m := by simp
      have h2 : ∏ t : Fin (m+1), |g (t+1) (p.2 t)| ≤ cg^(m+1) := by
        calc ∏ t : Fin (m+1), |g (t+1) (p.2 t)| ≤ ∏ _t : Fin (m+1), cg :=
              Finset.prod_le_prod (fun _ _ => abs_nonneg _) fun _ _ => hgb _ _
          _ = cg^(m+1) := by simp
      have h3 : |g 0 p.1| * |K p.1 (p.2 0)| * |F p.1 (p.2 (Fin.last m))| ≤ cg * C * c :=
        mul_le_mul (mul_le_mul (hgb _ _) (hC _ _) (abs_nonneg _) hcg0) (hc _ _) (abs_nonneg _) (mul_nonneg hcg0 hC0)
      exact mul_le_mul (mul_le_mul h1 h2 (Finset.prod_nonneg fun _ _ => abs_nonneg _) (pow_nonneg hC0 m)) h3
        (by positivity) (by positivity)
    have hmp := measurePreserving_piFinSuccAbove (fun _ : Fin (m+2) => μ) 0
    have e1 : ∀ V : Fin (m+2) → Ω, (∏ t : Fin (m+1), K (V t.castSucc) (V t.succ)) * (∏ t : Fin (m+2), g t (V t)) *
        F (V 0) (V (Fin.last (m+1))) = Gp (MeasurableEquiv.piFinSuccAbove (fun _ : Fin (m+2) => Ω) 0 V) := by
      intro V
      rw [Fin.prod_univ_succ (fun t : Fin (m+1) => K (V t.castSucc) (V t.succ)),
        Fin.prod_univ_succ (fun t : Fin (m+2) => g t (V t))]
      change _ = (∏ t : Fin m, K (V t.castSucc.succ) (V t.succ.succ)) * (∏ t : Fin (m+1), g (t+1) (V t.succ)) *
        (g 0 (V 0) * K (V 0) (V (Fin.succ 0)) * F (V 0) (V (Fin.last m).succ))
      simp only [Fin.succ_castSucc, Fin.castSucc_zero, Fin.succ_last, Fin.val_succ, Fin.val_zero]
      ring
    simp only [e1]
    rw [hmp.integral_comp' Gp, integral_prod _ (prob_integrable hGm hGb)]
    refine integral_congr_ae (Eventually.of_forall fun u => ?_)
    change ∫ V : Fin (m+1) → Ω, (∏ t : Fin m, K (V t.castSucc) (V t.succ)) * (∏ t : Fin (m+1), g (t+1) (V t)) *
      (g 0 u * K u (V 0) * F u (V (Fin.last m))) ∂(Measure.pi fun _ => μ) = _
    rw [ih (fun t => g (t+1)) cg (fun t => hg (t+1)) (fun t => hgb (t+1)) (fun a b => g 0 u * K u a * F u b)
      ((stronglyMeasurable_const.mul (hK.comp_measurable (measurable_const.prodMk measurable_fst))).mul
        (hF.comp_measurable (measurable_const.prodMk measurable_snd)))
      ⟨cg * C * c, fun a b => by
        rw [abs_mul, abs_mul]
        exact mul_le_mul (mul_le_mul (hgb _ _) (hC _ _) (abs_nonneg _) hcg0) (hc _ _) (abs_nonneg _) (mul_nonneg hcg0 hC0)⟩]
    change _ = g 0 u * ∫ a, K u a * dress μ K m (fun t => g (t+1)) (F u) a ∂μ
    rw [← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun a => ?_)
    change dress μ K m (fun t => g (t+1)) (fun b => g 0 u * K u a * F u b) a =
      g 0 u * (K u a * dress μ K m (fun t => g (t+1)) (F u) a)
    rw [dress_smul]; ring

omit [IsProbabilityMeasure μ] in
theorem dress_one (m : ℕ) (φ : Ω → ℝ) : dress μ K m (fun _ _ => 1) φ = (op μ K)^[m] φ := by
  induction m with
  | zero => funext a; change 1 * φ a = φ a; rw [one_mul]
  | succ m ih =>
    funext a
    change 1 * op μ K (dress μ K m (fun _ _ => 1) φ) a = (op μ K)^[m+1] φ a
    rw [one_mul, ih, Function.iterate_succ_apply']

/-- One multiplier, at the point `p`. -/
def atPos (p : ℕ) (G : Ω → ℝ) : ℕ → Ω → ℝ := fun t => if t = p then G else fun _ => 1

omit [IsProbabilityMeasure μ] in
theorem dress_at (G φ : Ω → ℝ) : ∀ (p m : ℕ), p ≤ m →
    dress μ K m (atPos p G) φ = (op μ K)^[p] (fun w => G w * ((op μ K)^[m - p] φ) w) := by
  intro p
  induction p with
  | zero =>
    intro m _
    cases m with
    | zero =>
      funext a
      change atPos 0 G 0 a * φ a = G a * φ a
      unfold atPos; rw [if_pos rfl]
    | succ m =>
      funext a
      change atPos 0 G 0 a * op μ K (dress μ K m (fun t => atPos 0 G (t+1)) φ) a = G a * ((op μ K)^[m+1] φ) a
      have e : (fun t => atPos 0 G (t+1)) = fun _ _ => (1:ℝ) := by
        funext t; unfold atPos; rw [if_neg (Nat.succ_ne_zero t)]
      rw [e, dress_one, Function.iterate_succ_apply']
      unfold atPos; rw [if_pos rfl]
  | succ p ih =>
    intro m hm
    obtain ⟨m, rfl⟩ := Nat.exists_eq_succ_of_ne_zero (show m ≠ 0 by omega)
    funext a
    change atPos (p+1) G 0 a * op μ K (dress μ K m (fun t => atPos (p+1) G (t+1)) φ) a = _
    have e : (fun t => atPos (p+1) G (t+1)) = atPos p G := by
      funext t; unfold atPos
      by_cases ht : t = p
      · rw [if_pos ht, if_pos (by omega)]
      · rw [if_neg ht, if_neg (by omega)]
    have e0 : atPos (p+1) G 0 a = 1 := by unfold atPos; rw [if_neg (by omega)]
    rw [e, e0, one_mul, ih m (by omega), Nat.succ_sub_succ, Function.iterate_succ_apply']

/-- Closed chains with a function at the point 0 and a function at the point `q`. -/
theorem cycle_ins (hK : StronglyMeasurable (Function.uncurry K)) (hC : ∀ u v, |K u v| ≤ C) {φ : Ω → Ω} (hφ : Measurable φ)
    (b : Bool) (m : ℕ) (q : Fin (m+2)) {F G : Ω → ℝ} (hF : BM F) (hG : BM G) :
    ∫ V : Fin (m+2) → Ω, F (V 0) * G (V q) * ∏ t, K (V t) (if b = true ∧ t = -1 then φ (V (t+1)) else V (t+1))
        ∂(Measure.pi fun _ : Fin (m+2) => μ) =
      ∫ u, F u * ((op μ K)^[(q : ℕ)] (fun w => G w * ((op μ K)^[m + 1 - (q : ℕ)]
        (fun w' => K w' (if b = true then φ u else u))) w)) u ∂μ := by
  haveI : Nonempty Ω := nonempty_of_isProbabilityMeasure μ
  obtain ⟨hFm, cF, hcF⟩ := hF
  obtain ⟨hGm, cG, hcG⟩ := hG
  have hfm : Measurable fun u : Ω => if b = true then φ u else u := by
    cases b
    · exact measurable_id
    · exact hφ
  have hq : (q : ℕ) ≤ m + 1 := Nat.lt_succ_iff.1 q.2
  have h1 := chainD (μ := μ) (K := K) hK hC (m+1) (atPos (q : ℕ) G) (max 1 cG)
    (fun t => by unfold atPos; split_ifs; exacts [hGm, stronglyMeasurable_const])
    (fun t a => by
      unfold atPos; split_ifs
      · exact (hcG a).trans (le_max_right _ _)
      · simp)
    (fun u w => F u * K w (if b = true then φ u else u))
    ((hFm.comp_measurable measurable_fst).mul (hK.comp_measurable (measurable_snd.prodMk (hfm.comp measurable_fst))))
    ⟨cF * C, fun u w => by
      rw [abs_mul]
      exact mul_le_mul (hcF u) (hC _ _) (abs_nonneg _) ((abs_nonneg _).trans (hcF u))⟩
  have e2 : ∀ u, dress μ K (m+1) (atPos (q : ℕ) G) (fun w => F u * K w (if b = true then φ u else u)) u =
      F u * ((op μ K)^[(q : ℕ)] (fun w => G w * ((op μ K)^[m + 1 - (q : ℕ)]
        (fun w' => K w' (if b = true then φ u else u))) w)) u := by
    intro u
    rw [dress_at G _ (q : ℕ) (m+1) hq, iter_smul]
    have e3 : (fun w => G w * (fun u_1 => F u * (op μ K)^[m + 1 - (q : ℕ)]
        (fun w' => K w' (if b = true then φ u else u)) u_1) w) =
        fun w => F u * (G w * ((op μ K)^[m + 1 - (q : ℕ)] (fun w' => K w' (if b = true then φ u else u))) w) := by
      funext w; ring
    rw [e3, iter_smul]
  rw [← integral_congr_ae (Eventually.of_forall e2), ← h1]
  refine integral_congr_ae (Eventually.of_forall fun V => ?_)
  change F (V 0) * G (V q) * ∏ t : Fin (m+2), K (V t) (if b = true ∧ t = -1 then φ (V (t+1)) else V (t+1)) =
    (∏ t : Fin (m+1), K (V t.castSucc) (V t.succ)) * (∏ t : Fin (m+2), atPos (q : ℕ) G t (V t)) *
      (F (V 0) * K (V (Fin.last (m+1))) (if b = true then φ (V 0) else V 0))
  have hlast : Fin.last (m+1) = -1 := eq_neg_of_add_eq_zero_left (Fin.last_add_one (m+1))
  have hprod : ∏ t : Fin (m+2), atPos (q : ℕ) G t (V t) = G (V q) := by
    rw [Finset.prod_eq_single q]
    · unfold atPos; rw [if_pos rfl]
    · intro t _ ht
      unfold atPos
      rw [if_neg fun h => ht (Fin.ext h)]
    · intro h; exact absurd (Finset.mem_univ q) h
  rw [hprod, Fin.prod_univ_castSucc]
  have hA : ∏ t : Fin (m+1), K (V t.castSucc) (if b = true ∧ t.castSucc = -1 then φ (V (t.castSucc+1)) else V (t.castSucc+1)) =
      ∏ t : Fin (m+1), K (V t.castSucc) (V t.succ) := by
    refine Finset.prod_congr rfl fun t _ => ?_
    have h3 : ¬ (b = true ∧ t.castSucc = -1) := by
      rintro ⟨-, h⟩
      rw [← hlast] at h
      exact absurd h (Fin.castSucc_lt_last t).ne
    rw [if_neg h3, Fin.coeSucc_eq_succ]
  have hB : K (V (Fin.last (m+1))) (if b = true ∧ Fin.last (m+1) = -1 then φ (V (Fin.last (m+1) + 1)) else V (Fin.last (m+1) + 1)) =
      K (V (Fin.last (m+1))) (if b = true then φ (V 0) else V 0) := by
    rw [Fin.last_add_one]
    by_cases hb : b = true
    · rw [if_pos ⟨hb, hlast⟩, if_pos hb]
    · rw [if_neg fun h => hb h.1, if_neg hb]
  rw [hA, hB]
  ring

end YMR110x
#print axioms YMR110x.chainD
#print axioms YMR110x.dress_at
#print axioms YMR110x.cycle_ins
