import AvgBounds
/-!
# YM-R110x, for Section 6: the integral of a gauge invariant function that is a Gaussian near the flat fields

`upper`, `lower`: if `F` is gauge invariant and near each flat field at most (at least) `K exp (-β (|TT y|² - |D* y|²))`, then
its integral over the fields on the boxes is at most (at least)
`K (number of flat fields) c0^(links) gint TT β / (bound for the average)`, up to small factors.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open MeasureTheory Set
open scoped BigOperators

section
variable {P : Type} {L : Fin 4 → ℕ} [Fintype P] [DecidableEq P] [∀ i, NeZero (L i)] {c0 : ℝ}

theorem avg_meas (r β : ℝ) : Measurable (avg (P := P) (L := L) r β) := by
  unfold avg
  refine Finset.measurable_sum _ fun s _ => ?_
  exact ((ht_gV_meas r β s).stronglyMeasurable.integral_prod_left').measurable
theorem avg_nonneg (r β : ℝ) (V : Fd P L) : 0 ≤ avg r β V :=
  Finset.sum_nonneg fun _ _ => integral_nonneg fun _ => ht_nonneg _ _ _

omit [Fintype P] [∀ i, NeZero (L i)] [DecidableEq P] in
theorem mulF_cont (s : P → Fin 2 → Bool) : Continuous fun E : Fd P L => mulF E (flatF s) :=
  continuous_mul_const (flatF s : Fd P L)

theorem flats_card : (Fintype.card (P → Fin 2 → Bool) : ℝ) = 4 ^ Fintype.card P := by
  rw [Fintype.card_fun, Fintype.card_fun, Fintype.card_bool, Fintype.card_fin]; push_cast; norm_num

omit [Fintype P] [DecidableEq P] [∀ i, NeZero (L i)] in
theorem co_ex' (y : Gf P L ℝ) : co (ex' y) = y := funext fun i => gn_ex' y i.1 i.2

omit [DecidableEq P] in
theorem ht_ex' {r β : ℝ} {y : Gf P L ℝ} (hy : y ∈ cube _ r) : ht r β (ex' y) = Real.exp (-β * sq2 (dst y)) := by
  rw [ht_of (ex'_small hy), co_ex']

/-- **Upper bound for the integral.** -/
theorem upper (hch : HaarChart c0) {β r lam Λ : ℝ} (hβ : 0 < β) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hΛ0 : 0 < Λ)
    (hΛ : ∀ i, (L i : ℝ) ≤ Λ) (R : Rows) {F : Fd P L → ℝ} (hFm : Measurable F) (hF0 : ∀ V, 0 ≤ F V) {M : ℝ} (hFM : ∀ V, F V ≤ M)
    (hFg : ∀ τ V, F (gV τ V) = F V) {a K : ℝ} (hK0 : 0 ≤ K) (ha : ∀ V, F V ≠ 0 → a ≤ avg r β V)
    (hK : ∀ s, ∀ E ∈ small (Lk P L) r, F (mulF E (flatF s)) ≤ K * Real.exp (-β * (sq2 (TT R lam (co E)) - sq2 (dst (co E))))) :
    a * ∫ V, F V ∂hm (Lk P L) ≤ 4 ^ Fintype.card P * (K * (c0 ^ Fintype.card (Lk P L) * gint (TT (P := P) (L := L) (𝕜 := ℝ) R lam) β)) := by
  have hc : 0 < lam * (4 / Λ ^ 2) := by positivity
  have hFa : ∀ V, |F V| ≤ M := fun V => by rw [abs_of_nonneg (hF0 V)]; exact hFM V
  have hM0 : 0 ≤ M := (abs_nonneg _).trans (hFa fun _ => 1)
  have hi : Integrable F (hm (Lk P L)) := Integrable.of_bound hFm.aestronglyMeasurable M (Filter.Eventually.of_forall hFa)
  have hav : ∀ V : Fd P L, avg r β V ≤ 4 ^ Fintype.card P := fun V => by
    rw [← flats_card]
    refine (Finset.sum_le_sum fun s _ => (?_ : _ ≤ (1:ℝ))).trans (le_of_eq (by rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, mul_one]))
    have h := integral_mono_of_nonneg (μ := hm (Vx P L)) (Filter.Eventually.of_forall fun τ => ht_nonneg r β (dE s (gV τ V)))
      (integrable_const (1:ℝ)) (Filter.Eventually.of_forall fun τ => ht_le r hβ.le (dE s (gV τ V)))
    rwa [integral_const, probReal_univ, one_smul] at h
  have hi2 : Integrable (fun V => F V * avg r β V) (hm (Lk P L)) :=
    Integrable.of_bound (hFm.mul (avg_meas r β)).aestronglyMeasurable (M * 4 ^ Fintype.card P) (Filter.Eventually.of_forall fun V => by
      rw [Real.norm_eq_abs, abs_mul, abs_of_nonneg (avg_nonneg r β V)]
      exact mul_le_mul (hFa V) (hav V) (avg_nonneg _ _ _) hM0)
  have h1 : a * ∫ V, F V ∂hm (Lk P L) ≤ ∫ V, F V * avg r β V ∂hm (Lk P L) := by
    rw [← integral_const_mul]
    refine integral_mono (hi.const_mul a) hi2 fun V => ?_
    change a * F V ≤ F V * avg r β V
    by_cases h0 : F V = 0
    · rw [h0]; simp
    · rw [mul_comm]; exact mul_le_mul_of_nonneg_left (ha V h0) (hF0 V)
  rw [avg_unfold r hβ.le hFm hFa hFg] at h1
  refine h1.trans ?_
  have h2 : ∀ s : P → Fin 2 → Bool, ∫ E, F (mulF E (flatF s)) * ht r β E ∂hm (Lk P L) ≤
      K * (c0 ^ Fintype.card (Lk P L) * gint (TT (P := P) (L := L) (𝕜 := ℝ) R lam) β) := by
    intro s
    have hm1 : Measurable fun E : Fd P L => F (mulF E (flatF s)) * ht r β E := (hFm.comp (mulF_cont s).measurable).mul (ht_meas r β)
    rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (s := small (Lk P L) r) fun E hE => by rw [ht_not hE, mul_zero]]
    have h3 := chart_le hch (ι := Lk P L) (r := r) (G := fun y => K * Real.exp (-β * sq2 (TT R lam y))) hm1
      (fun E => mul_nonneg (hF0 _) (ht_nonneg _ _ _)) ((gint_integrable hβ hc (TT_coer R hlam.le hlam1 hΛ)).const_mul K)
      (fun y => by positivity) (fun y hy => by
        have h4 := hK s (ex' y) (ex'_small hy)
        rw [co_ex'] at h4
        rw [ht_ex' hy]
        refine (mul_le_mul_of_nonneg_right h4 (Real.exp_pos _).le).trans (le_of_eq ?_)
        rw [mul_assoc, ← Real.exp_add]; congr 2; ring)
    rw [integral_const_mul] at h3
    refine h3.trans (le_of_eq ?_)
    change c0 ^ _ * (K * gint _ β) = _
    ring
  refine (Finset.sum_le_sum fun s _ => h2 s).trans (le_of_eq ?_)
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, flats_card]

/-- **Lower bound for the integral.** -/
theorem lower (hch : HaarChart c0) {β r lam Λ : ℝ} (hβ : 0 < β) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hΛ0 : 0 < Λ)
    (hΛ : ∀ i, (L i : ℝ) ≤ Λ) (R : Rows) {F : Fd P L → ℝ} (hFm : Measurable F) (hF0 : ∀ V, 0 ≤ F V) {M : ℝ} (hFM : ∀ V, F V ≤ M)
    (hFg : ∀ τ V, F (gV τ V) = F V) {A K : ℝ} (hK0 : 0 ≤ K) (r0 : 0 ≤ r) (hA : ∀ V : Fd P L, avg r β V ≤ A)
    (hK : ∀ s, ∀ E ∈ small (Lk P L) r, K * Real.exp (-β * (sq2 (TT R lam (co E)) - sq2 (dst (co E)))) ≤ F (mulF E (flatF s))) :
    4 ^ Fintype.card P * (K * ((c0 / (1 + 3 * r ^ 2) ^ 2) ^ Fintype.card (Lk P L) *
      ((1 - Real.exp (-(3/4) * β * (lam * (4 / Λ ^ 2)) * r ^ 2) * 2 ^ Fintype.card (Lk P L × Fin 3)) *
        gint (TT (P := P) (L := L) (𝕜 := ℝ) R lam) β))) ≤ A * ∫ V, F V ∂hm (Lk P L) := by
  have hc0 := hch.1
  have hc : 0 < lam * (4 / Λ ^ 2) := by positivity
  have hFa : ∀ V, |F V| ≤ M := fun V => by rw [abs_of_nonneg (hF0 V)]; exact hFM V
  have hM0 : 0 ≤ M := (abs_nonneg _).trans (hFa fun _ => 1)
  have hi : Integrable F (hm (Lk P L)) := Integrable.of_bound hFm.aestronglyMeasurable M (Filter.Eventually.of_forall hFa)
  have h1 : ∫ V, F V * avg r β V ∂hm (Lk P L) ≤ A * ∫ V, F V ∂hm (Lk P L) := by
    rw [← integral_const_mul]
    refine integral_mono_of_nonneg (Filter.Eventually.of_forall fun V => mul_nonneg (hF0 V) (avg_nonneg r β V)) (hi.const_mul A)
      (Filter.Eventually.of_forall fun V => ?_)
    change F V * avg r β V ≤ A * F V
    rw [mul_comm A]; exact mul_le_mul_of_nonneg_left (hA V) (hF0 V)
  rw [avg_unfold r hβ.le hFm hFa hFg] at h1
  refine le_trans ?_ h1
  have h2 : ∀ s : P → Fin 2 → Bool, K * ((c0 / (1 + 3 * r ^ 2) ^ 2) ^ Fintype.card (Lk P L) *
      ((1 - Real.exp (-(3/4) * β * (lam * (4 / Λ ^ 2)) * r ^ 2) * 2 ^ Fintype.card (Lk P L × Fin 3)) *
        gint (TT (P := P) (L := L) (𝕜 := ℝ) R lam) β)) ≤ ∫ E, F (mulF E (flatF s)) * ht r β E ∂hm (Lk P L) := by
    intro s
    have hm1 : Measurable fun E : Fd P L => F (mulF E (flatF s)) * ht r β E := (hFm.comp (mulF_cont s).measurable).mul (ht_meas r β)
    rw [← setIntegral_eq_integral_of_forall_compl_eq_zero (s := small (Lk P L) r) fun E hE => by rw [ht_not hE, mul_zero]]
    have h3 := chart_ge hch (ι := Lk P L) (r := r) (M := M) (G := fun y => K * Real.exp (-β * sq2 (TT R lam y))) hm1
      (fun E => mul_nonneg (hF0 _) (ht_nonneg _ _ _))
      (fun E => (mul_le_mul (hFM _) (ht_le r hβ.le E) (ht_nonneg _ _ _) hM0).trans (mul_one M).le)
      ((gint_integrable hβ hc (TT_coer R hlam.le hlam1 hΛ)).const_mul K)
      (fun y => by positivity) (fun y hy => by
        have h4 := hK s (ex' y) (ex'_small hy)
        rw [co_ex'] at h4
        rw [ht_ex' hy]
        refine le_trans (le_of_eq ?_) (mul_le_mul_of_nonneg_right h4 (Real.exp_pos _).le)
        rw [mul_assoc, ← Real.exp_add]; congr 2; ring)
    rw [integral_const_mul] at h3
    have h5 := cube_ge hβ hc (TT_coer (P := P) R hlam.le hlam1 hΛ) r0
    refine le_trans ?_ h3
    have h6 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left h5 hK0)
      (by positivity : 0 ≤ (c0 / (1 + 3 * r ^ 2) ^ 2) ^ Fintype.card (Lk P L))
    refine le_trans (le_of_eq ?_) h6
    ring
  refine le_trans (le_of_eq ?_) (Finset.sum_le_sum fun s _ => h2 s)
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, flats_card]
end
end YMR110x
#print axioms YMR110x.upper
#print axioms YMR110x.lower
