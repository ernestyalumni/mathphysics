import Average
/-!
# YM-R110x, for Section 6: bounds for the average over the gauge group, and the integrals over a sector

* `avg_ge`: near a flat field the average is at least `2^(boxes) c0^(sites) gint GG`, up to small factors;
* `avg_le`: it is nowhere larger than that, up to small factors (here the stabilizer of the flat fields enters);
* `upper`, `lower`: the integral of a gauge invariant function that is a Gaussian near the flat fields.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open MeasureTheory Set
open scoped BigOperators

/-! ### Gaussian integrals over cubes -/
section Cubes
variable {ι κ : Type} [Fintype ι] [Fintype κ] {T : (ι → ℝ) →ₗ[ℝ] (κ → ℝ)} {β c ρ : ℝ}

theorem cube_ge (hβ : 0 < β) (hc : 0 < c) (hT : ∀ x, c * sq2 x ≤ sq2 (T x)) (hρ : 0 ≤ ρ) :
    (1 - Real.exp (-(3/4) * β * c * ρ ^ 2) * 2 ^ Fintype.card ι) * gint T β ≤ ∫ x in cube ι ρ, Real.exp (-β * sq2 (T x)) := by
  have h1 := gint_tail hβ hc hT hρ
  have h2 := integral_add_compl (cube_meas (κ := ι) ρ) (gint_integrable hβ hc hT)
  have h3 : ∫ x in (cube ι ρ)ᶜ, Real.exp (-β * sq2 (T x)) ≤ Real.exp (-(3/4) * β * c * ρ ^ 2) * 2 ^ Fintype.card ι * gint T β := h1
  have h4 : ∫ x, Real.exp (-β * sq2 (T x)) = gint T β := rfl
  rw [h4] at h2
  linarith

theorem cube_shift_ge (hβ : 0 < β) (hc : 0 < c) (hT : ∀ x, c * sq2 x ≤ sq2 (T x)) (hρ : 0 ≤ ρ) {x0 : ι → ℝ} (h0 : ∀ i, |x0 i| ≤ ρ) :
    (1 - Real.exp (-(3/4) * β * c * ρ ^ 2) * 2 ^ Fintype.card ι) * gint T β ≤
      ∫ x in cube ι (2 * ρ), Real.exp (-β * sq2 (T x0 - T x)) := by
  refine (cube_ge hβ hc hT hρ).trans ?_
  rw [← integral_indicator (cube_meas ρ), ← integral_indicator (cube_meas (2 * ρ)),
    ← integral_sub_left_eq_self (fun x => (cube ι ρ).indicator (fun x => Real.exp (-β * sq2 (T x))) x) volume x0]
  refine integral_mono ?_ ((shift_integrable hβ hc hT x0).indicator (cube_meas _)) fun x => ?_
  · exact ((gint_integrable hβ hc hT).indicator (cube_meas ρ)).comp_sub_left x0
  · by_cases h : x0 - x ∈ cube ι ρ
    · have h2 : x ∈ cube ι (2 * ρ) := fun i => by
        have h3 : x i = x0 i - (x0 - x) i := by rw [Pi.sub_apply]; ring
        rw [h3]
        refine (abs_sub _ _).trans ?_
        linarith [h0 i, h i]
      simp only [indicator_of_mem h, indicator_of_mem h2, map_sub]; exact le_rfl
    · simp only [indicator_of_notMem h]
      exact indicator_nonneg (fun _ _ => (Real.exp_pos _).le) _
end Cubes

section
variable {P : Type} {L : Fin 4 → ℕ} [Fintype P] [∀ i, NeZero (L i)]

omit [∀ i, NeZero (L i)] [Fintype P] in
theorem sq2_unit {κ : Type} [Fintype κ] (v : κ → ℝ) : sq2 (fun r : Unit × κ => v r.2) = sq2 v := by
  unfold sq2; rw [Fintype.sum_prod_type]; simp

/-- The gauge-fixing function of a field is that of a gauge direction. -/
theorem solve {Λ : ℝ} (hΛ0 : 0 < Λ) (hΛ : ∀ i, (L i : ℝ) ≤ Λ) (y : Gf P L ℝ) :
    ∃ x0 : Fn P L ℝ, (∀ q, dst (grd x0) q = dst y q) ∧ (4 / Λ ^ 2) ^ 2 * sq2 x0 ≤ sq2 (dst y) := by
  classical
  have hc : 0 < (4 / Λ ^ 2) ^ 2 := by positivity
  have hinj : Function.Injective (GG (P := P) (L := L) (𝕜 := ℝ)) := by
    rw [injective_iff_map_eq_zero]
    intro v hv
    have h := GG_coer hΛ v
    have h0 : sq2 (GG (P := P) (L := L) (𝕜 := ℝ) v) = 0 := by rw [hv]; simp [sq2]
    rw [h0] at h
    have h1 : sq2 v ≤ 0 := by
      by_contra hn
      rw [not_le] at hn
      exact absurd h (not_le.2 (mul_pos hc hn))
    funext q
    have h2 := sq2_coord v q
    have h3 : v q ^ 2 = 0 := le_antisymm (h2.trans h1) (sq_nonneg _)
    exact pow_eq_zero_iff (two_ne_zero) |>.1 h3
  have hfin : Module.finrank ℝ (Fn P L ℝ) = Module.finrank ℝ (Unit × (Vx P L × Fin 3) → ℝ) := by
    rw [Module.finrank_fintype_fun_eq_card, Module.finrank_fintype_fun_eq_card, Fintype.card_prod Unit, Fintype.card_unit, one_mul]
  have hs := (LinearMap.injective_iff_surjective_of_finrank_eq_finrank hfin).1 hinj
  obtain ⟨x0, h⟩ := hs fun r => dst y r.2
  refine ⟨x0, fun q => congrFun h ((), q), ?_⟩
  have h1 := GG_coer hΛ x0
  rw [h, sq2_unit (dst y)] at h1
  exact h1

theorem dst_shift {y : Gf P L ℝ} {x0 : Fn P L ℝ} (h : ∀ q, dst (grd x0) q = dst y q) (ξ : Fn P L ℝ) :
    sq2 (dst y - dst (grd ξ)) = sq2 (GG x0 - GG ξ) := by
  rw [← sq2_unit (dst y - dst (grd ξ))]
  congr 1
  funext r
  change dst y r.2 - dst (grd ξ) r.2 = dst (grd x0) r.2 - dst (grd ξ) r.2
  rw [h]

variable {c0 : ℝ}

/-- The error of the gauge-fixing term in the exponent. -/
def er (P : Type) (L : Fin 4 → ℕ) [Fintype P] [∀ i, NeZero (L i)] (β R : ℝ) : ℝ := β * (Fintype.card (Vx P L) * (25200 * R ^ 3))

omit [Fintype P] [∀ i, NeZero (L i)] in
theorem gn_ex'_fun (ξ : Fn P L ℝ) : (fun q : Vx P L × Fin 3 => gn (ex' ξ q.1) q.2) = ξ := funext fun q => gn_ex' ξ q.1 q.2

/-- The weight along the orbit of a field near a flat field. -/
theorem orbit_near (s : P → Fin 2 → Bool) {β r₁ r₂ : ℝ} (hβ : 0 ≤ β) (p1 : 0 ≤ r₁) (p2 : 0 ≤ r₂) (h40 : r₁ + r₂ ≤ 1/40)
    {E : Fd P L} (hE : E ∈ small (Lk P L) r₂) {x0 : Fn P L ℝ} (h0 : ∀ q, dst (grd x0) q = dst (co E) q)
    {ξ : Fn P L ℝ} (hξ : ξ ∈ cube _ r₁) :
    Real.exp (-er P L β (r₁ + r₂)) * Real.exp (-β * sq2 (GG x0 - GG ξ)) ≤ Real.exp (-β * sq2 (dst (co (gE s (ex' ξ) E)))) ∧
      Real.exp (-β * sq2 (dst (co (gE s (ex' ξ) E)))) ≤ Real.exp (er P L β (r₁ + r₂)) * Real.exp (-β * sq2 (GG x0 - GG ξ)) := by
  have h := dst_near s (ex'_small hξ) hE p1 p2 h40
  rw [gn_ex'_fun, dst_shift h0] at h
  have h2 := mul_le_mul_of_nonneg_left h hβ
  have h3 : |β * (sq2 (dst (co (gE s (ex' ξ) E))) - sq2 (GG x0 - GG ξ))| ≤ er P L β (r₁ + r₂) := by
    rw [abs_mul, abs_of_nonneg hβ]; exact h2
  have h4 := abs_le.1 h3
  rw [← Real.exp_add, ← Real.exp_add]
  constructor
  · exact Real.exp_le_exp.2 (by linarith [h4.2])
  · exact Real.exp_le_exp.2 (by linarith [h4.1])

/-! The weight along an orbit, as a function of the gauge transformation -/
omit [Fintype P] [∀ i, NeZero (L i)] in
theorem gE_cont (s : P → Fin 2 → Bool) (E : Fd P L) : Continuous fun τ : Vx P L → SU2 => gE s τ E := by
  refine continuous_pi fun i => ?_
  have h1 : Continuous fun τ : Vx P L → SU2 => τ i.1 := continuous_apply _
  have h2 : Continuous fun τ : Vx P L → SU2 => τ (i.1.1, i.1.2 + e i.2) := continuous_apply _
  exact (h1.mul continuous_const).mul ((continuous_const.mul h2.inv).mul continuous_const)
theorem orb_meas (r β : ℝ) (s : P → Fin 2 → Bool) (E : Fd P L) : Measurable fun τ : Vx P L → SU2 => ht r β (gE s τ E) :=
  (ht_meas r β).comp (gE_cont s E).measurable
omit [∀ i, NeZero (L i)] [Fintype P] in
theorem gE_sgn (s : P → Fin 2 → Bool) (σ : P → Bool) (τ : Vx P L → SU2) (E : Fd P L) : gE s (sgnV σ * τ) E = gE s τ E := by
  rw [← dE_gE, gV_sgn, dE_gE]
theorem orb_int (r : ℝ) {β : ℝ} (hβ : 0 ≤ β) (s : P → Fin 2 → Bool) (E : Fd P L) :
    Integrable (fun τ : Vx P L → SU2 => ht r β (gE s τ E)) (hm (Vx P L)) :=
  Integrable.of_bound (orb_meas r β s E).aestronglyMeasurable 1 (Filter.Eventually.of_forall fun τ => by
    rw [Real.norm_eq_abs, abs_of_nonneg (ht_nonneg _ _ _)]; exact ht_le _ hβ _)

variable [DecidableEq P]

/-- **Lower bound for the average near a flat field.** -/
theorem avg_ge (hch : HaarChart c0) {β r r₁ r₂ Λ : ℝ} (hβ : 0 < β) (hΛ0 : 0 < Λ) (hΛ : ∀ i, (L i : ℝ) ≤ Λ) (p1 : 0 ≤ r₁) (p2 : 0 ≤ r₂)
    (h40 : r₁ + r₂ ≤ 1/40) (hr : 4 * (r₁ + r₂) ≤ r)
    (hx : Fintype.card (Vx P L × Fin 3) * (8 * r₂) ^ 2 ≤ (4 / Λ ^ 2) ^ 2 * (r₁ / 2) ^ 2)
    (s : P → Fin 2 → Bool) {E : Fd P L} (hE : E ∈ small (Lk P L) r₂) :
    2 ^ Fintype.card P * ((c0 / (1 + 3 * r₁ ^ 2) ^ 2) ^ Fintype.card (Vx P L) * (Real.exp (-er P L β (r₁ + r₂)) *
      ((1 - Real.exp (-(3/4) * β * (4 / Λ ^ 2) ^ 2 * (r₁ / 2) ^ 2) * 2 ^ Fintype.card (Vx P L × Fin 3)) *
        gint (GG (P := P) (L := L) (𝕜 := ℝ)) β))) ≤ avg r β (mulF E (flatF s)) := by
  have hc : 0 < (4 / Λ ^ 2) ^ 2 := by positivity
  obtain ⟨h, hh⟩ : ∃ h : (Vx P L → SU2) → ℝ, h = fun τ => ht r β (gE s τ E) := ⟨_, rfl⟩
  have hv : ∀ τ, h τ = ht r β (gE s τ E) := fun τ => by rw [hh]
  have hσ : ∀ σ τ, h (sgnV σ * τ) = h τ := fun σ τ => by rw [hv, hv, gE_sgn]
  have hm0 : Measurable h := by rw [hh]; exact orb_meas r β s E
  have h0 : ∀ τ, 0 ≤ h τ := fun τ => by rw [hv]; exact ht_nonneg _ _ _
  have h1 : ∀ τ, h τ ≤ 1 := fun τ => by rw [hv]; exact ht_le _ hβ.le _
  have hi : Integrable h (hm (Vx P L)) := by rw [hh]; exact orb_int r hβ.le s E
  -- one flat field
  have a1 : ∫ τ, h τ ∂hm (Vx P L) ≤ avg r β (mulF E (flatF s)) := by
    unfold avg
    have h2 := Finset.single_le_sum (f := fun s' : P → Fin 2 → Bool => ∫ τ, ht r β (dE s' (gV τ (mulF E (flatF s)))) ∂hm (Vx P L))
      (fun s' _ => integral_nonneg fun τ => ht_nonneg _ _ _) (Finset.mem_univ s)
    refine le_trans (le_of_eq ?_) h2
    simp only [dE_gE, hv]
  -- the signs
  have a2 : 2 ^ Fintype.card P * ∫ τ in small (Vx P L) r₁, h τ ∂hm (Vx P L) ≤ ∫ τ, h τ ∂hm (Vx P L) := by
    rw [← signs_sum h r₁]
    have hiσ : ∀ σ : P → Bool, Integrable (fun τ => (small (Vx P L) r₁).indicator h (sgnV σ * τ)) (hm (Vx P L)) := fun σ =>
      (hi.indicator (small_meas r₁)).comp_mul_left (sgnV σ)
    rw [← integral_finsetSum _ fun σ _ => hiσ σ]
    refine integral_mono (integrable_finsetSum _ fun σ _ => hiσ σ) hi fun τ => ?_
    change ∑ σ : P → Bool, (small (Vx P L) r₁).indicator h (sgnV σ * τ) ≤ h τ
    by_cases hex : ∃ σ : P → Bool, sgnV σ * τ ∈ small (Vx P L) r₁
    · obtain ⟨σ₀, hσ₀⟩ := hex
      rw [Finset.sum_eq_single σ₀]
      · rw [indicator_of_mem hσ₀, hσ]
      · intro σ _ hne
        refine indicator_of_notMem (fun hmem => hne ?_) _
        exact sgn_disj (fun y => (hmem y).1) (fun y => (hσ₀ y).1)
      · intro hn; exact absurd (Finset.mem_univ _) hn
    · rw [Finset.sum_eq_zero fun σ _ => indicator_of_notMem (fun hmem => hex ⟨σ, hmem⟩) _]
      exact h0 τ
  -- the chart
  obtain ⟨x0, e0, e1⟩ := solve hΛ0 hΛ (co E)
  have b0 : ∀ q, |x0 q| ≤ r₁ / 2 := fun q => by
    have h3 := sq2_le (dst_le (y := co E) (B := r₂) fun i => (hE i.1).2 i.2)
    have h4 : (4 / Λ ^ 2) ^ 2 * sq2 x0 ≤ (4 / Λ ^ 2) ^ 2 * (r₁ / 2) ^ 2 := e1.trans (h3.trans hx)
    exact abs_le_of_sq_le_sq' ((sq2_coord x0 q).trans (le_of_mul_le_mul_left h4 hc)) (by linarith) |> abs_le.2
  have a3 := chart_ge hch (ι := Vx P L) (F := h) (M := 1) (r := r₁)
    (G := fun ξ => Real.exp (-er P L β (r₁ + r₂)) * Real.exp (-β * sq2 (GG x0 - GG ξ))) hm0 h0 h1
    ((shift_integrable hβ hc (GG_coer hΛ) x0).const_mul _) (fun ξ => by positivity) (fun ξ hξ => by
      have h5 := gE_near s (ex'_small hξ) hE p1 p2 h40
      have h6 : gE s (ex' ξ) E ∈ small (Lk P L) r := fun i => ⟨(h5 i).1, fun a => ((h5 i).2 a).1.trans hr⟩
      rw [hv, ht_of h6]
      exact (orbit_near s hβ.le p1 p2 h40 hE e0 hξ).1)
  have a4 := cube_shift_ge hβ hc (GG_coer (P := P) hΛ) (by linarith : 0 ≤ r₁ / 2) b0
  rw [show 2 * (r₁ / 2) = r₁ by ring] at a4
  rw [integral_const_mul] at a3
  have hc0 := hch.1
  refine le_trans ?_ (a2.trans a1)
  refine mul_le_mul_of_nonneg_left (le_trans ?_ a3) (by positivity)
  exact mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left a4 (Real.exp_pos _).le) (by positivity)

/-- **Upper bound for the average.** -/
theorem avg_le (hch : HaarChart c0) {Cn : ℝ} {k : ℕ} (hS : ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) →
      ∀ (t : Box L → SU2) (s s' : Fin 2 → Bool) (δ : ℝ), 0 ≤ δ →
        (∀ x i, 1 - a0 (t x * flat s (x, i) * (t (x + e i))⁻¹ * (flat s' (x, i))⁻¹) ≤ δ ^ 2) → Cn * Λ ^ k * δ ≤ 1 →
          s = s' ∧ ((∀ x, 1 - a0 (t x) ≤ (Cn * Λ ^ k * δ) ^ 2) ∨ ∀ x, 1 - a0 (mone * t x) ≤ (Cn * Λ ^ k * δ) ^ 2))
    {Λ : ℕ} (hΛ0 : 0 < Λ) (hΛ : ∀ i, L i ≤ Λ) {β r : ℝ} (hβ : 0 < β) (r0 : 0 ≤ r) (hCn : 0 ≤ Cn)
    (hr : Cn * Λ ^ k * (5/2 * r) ≤ 1/2) (h40 : 2 * (Cn * Λ ^ k * (5/2 * r)) + r ≤ 1/40) (V : Fd P L) :
    avg r β V ≤ 2 ^ Fintype.card P * (c0 ^ Fintype.card (Vx P L) *
      (Real.exp (er P L β (2 * (Cn * Λ ^ k * (5/2 * r)) + r)) * gint (GG (P := P) (L := L) (𝕜 := ℝ)) β)) := by
  have hc0 := hch.1
  have hΛ0' : (0:ℝ) < Λ := by exact_mod_cast hΛ0
  have hΛ' : ∀ i, (L i : ℝ) ≤ Λ := fun i => by exact_mod_cast hΛ i
  have hc : 0 < (4 / (Λ:ℝ) ^ 2) ^ 2 := by positivity
  have hG : 0 < gint (GG (P := P) (L := L) (𝕜 := ℝ)) β := gint_pos hβ hc (GG_coer hΛ')
  set r' := 2 * (Cn * Λ ^ k * (5/2 * r)) with hr'
  have r0' : 0 ≤ r' := by rw [hr']; positivity
  by_cases hex : ∃ (s : P → Fin 2 → Bool) (τ : Vx P L → SU2), dE s (gV τ V) ∈ small (Lk P L) r
  swap
  · have : avg r β V = 0 := by
      unfold avg
      refine Finset.sum_eq_zero fun s _ => ?_
      have h1 : ∀ τ, ht r β (dE s (gV τ V)) = 0 := fun τ => ht_not fun h => hex ⟨s, τ, h⟩
      simp only [h1, integral_zero]
    rw [this]; positivity
  obtain ⟨s, τ₁, hE⟩ := hex
  set E := dE s (gV τ₁ V) with hEd
  have hW : gV τ₁ V = mulF E (flatF s) := (mulF_dE s _).symm
  rw [← avg_gV r β τ₁, hW]
  obtain ⟨h, hh⟩ : ∃ h : (Vx P L → SU2) → ℝ, h = fun τ => ht r β (gE s τ E) := ⟨_, rfl⟩
  have hv : ∀ τ, h τ = ht r β (gE s τ E) := fun τ => by rw [hh]
  have hσ : ∀ σ τ, h (sgnV σ * τ) = h τ := fun σ τ => by rw [hv, hv, gE_sgn]
  have hm0 : Measurable h := by rw [hh]; exact orb_meas r β s E
  have h0 : ∀ τ, 0 ≤ h τ := fun τ => by rw [hv]; exact ht_nonneg _ _ _
  have h1 : ∀ τ, h τ ≤ 1 := fun τ => by rw [hv]; exact ht_le _ hβ.le _
  have hi : Integrable h (hm (Vx P L)) := by rw [hh]; exact orb_int r hβ.le s E
  -- the support
  have key : ∀ (s' : P → Fin 2 → Bool) (τ : Vx P L → SU2), dE s' (gV τ (mulF E (flatF s))) ∈ small (Lk P L) r →
      s = s' ∧ ∃ σ : P → Bool, sgnV σ * τ ∈ small (Vx P L) r' := fun s' τ hm' =>
    stab_boxes hS hΛ r0 hCn hr hE hm' (mulF_dE s' _).symm
  have a1 : avg r β (mulF E (flatF s)) = ∫ τ, h τ ∂hm (Vx P L) := by
    unfold avg
    rw [Finset.sum_eq_single s]
    · simp only [dE_gE, hv]
    · intro s' _ hne
      have h2 : ∀ τ, ht r β (dE s' (gV τ (mulF E (flatF s)))) = 0 := fun τ => ht_not fun hm' => hne (key s' τ hm').1.symm
      simp only [h2, integral_zero]
    · intro hn; exact absurd (Finset.mem_univ _) hn
  have a2 : ∫ τ, h τ ∂hm (Vx P L) ≤ 2 ^ Fintype.card P * ∫ τ in small (Vx P L) r', h τ ∂hm (Vx P L) := by
    rw [← signs_sum h r']
    have hiσ : ∀ σ : P → Bool, Integrable (fun τ => (small (Vx P L) r').indicator h (sgnV σ * τ)) (hm (Vx P L)) := fun σ =>
      (hi.indicator (small_meas r')).comp_mul_left (sgnV σ)
    rw [← integral_finsetSum _ fun σ _ => hiσ σ]
    refine integral_mono hi (integrable_finsetSum _ fun σ _ => hiσ σ) fun τ => ?_
    change h τ ≤ ∑ σ : P → Bool, (small (Vx P L) r').indicator h (sgnV σ * τ)
    have hnn : ∀ σ : P → Bool, 0 ≤ (small (Vx P L) r').indicator h (sgnV σ * τ) := fun σ => indicator_nonneg (fun _ _ => h0 _) _
    by_cases hz : gE s τ E ∈ small (Lk P L) r
    · obtain ⟨-, σ, hσm⟩ := key s τ (by rw [dE_gE]; exact hz)
      refine le_trans (le_of_eq ?_) (Finset.single_le_sum (fun σ _ => hnn σ) (Finset.mem_univ σ))
      rw [indicator_of_mem hσm, hσ]
    · have : h τ = 0 := by rw [hv]; exact ht_not hz
      rw [this]; exact Finset.sum_nonneg fun σ _ => hnn σ
  obtain ⟨x0, e0, -⟩ := solve hΛ0' hΛ' (co E)
  have a3 := chart_le hch (ι := Vx P L) (F := h) (r := r')
    (G := fun ξ => Real.exp (er P L β (r' + r)) * Real.exp (-β * sq2 (GG x0 - GG ξ))) hm0 h0
    ((shift_integrable hβ hc (GG_coer hΛ') x0).const_mul _) (fun ξ => by positivity) (fun ξ hξ => by
      rw [hv]
      by_cases h6 : gE s (ex' ξ) E ∈ small (Lk P L) r
      · rw [ht_of h6]
        exact (orbit_near s hβ.le r0' r0 h40 hE e0 hξ).2
      · rw [ht_not h6]; positivity)
  rw [integral_const_mul, gint_shift] at a3
  rw [a1]
  exact a2.trans (mul_le_mul_of_nonneg_left a3 (by positivity))
end
end YMR110x
#print axioms YMR110x.avg_ge
#print axioms YMR110x.avg_le
