import RareGauge
/-!
# YM-GLUE8L: a control for gauge theory: at very strong coupling the criterion holds

* `cond_ratio`: if the part of the density that reads the cells of `K` lies between `E⁻¹` and `E`, the values off `K` change the law of a cell of `K` by at
  most `E ^ 4 - 1`.
* `strong_criterion`: lattice gauge theory on any torus in dimension 4, any gauge group, any measurable function `s` of the plaquette with
  `|s| ≤ 1/20000000`: the criterion holds for cells of one point, with all boundary values good and the influence `1/1088`.
* **`strong_decay`**: so the correlations of such a theory decay exponentially, uniformly in the size of the torus.  There is no hypothesis left.

This is the easy side.  That lattice gauge theories have this property at strong coupling has been known since the 1970s, with much better constants.
The theorem says nothing about weak coupling and nothing about the continuum limit.  Its purpose is to show that the two hypotheses of the
criterion can hold in a gauge theory with interaction, with four long directions.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
open MeasureTheory Finset Function
open scoped ENNReal

namespace Rare

section
variable {V : Type} [Fintype V] [DecidableEq V] {D : Cells V} {X : V → Type} [∀ v, MeasurableSpace (X v)]

/-- The influence of the held values, from the size of the interaction. -/
theorem cond_ratio (F : Field D X) {K : Finset V} {R T : (∀ v, X v) → ℝ≥0∞} {E : ℝ≥0∞} (mR : Measurable R) (E1 : 1 ≤ E) (E2 : E ≠ ∞)
    (hh : ∀ x, F.h x = R x * T x) (hT : ∀ x y, (∀ v, v ∉ K → x v = y v) → T x = T y) (T0 : ∀ x, T x ≠ 0) (T1 : ∀ x, T x ≠ ∞)
    (hR : ∀ x, R x ≤ E) (hR' : ∀ x, 1 ≤ E * R x) {Q : V} (hQ : Q ∈ K) {B : Set (X Q)} (hB : MeasurableSet B) (x y : ∀ v, X v) :
    F.cond K (fun w => B.indicator 1 (w Q)) x ≤ F.cond K (fun w => B.indicator 1 (w Q)) y + (E ^ 4 - 1) := by
  have pr := F.prob
  obtain ⟨ν, hν⟩ : ∃ ν, ν = Measure.pi fun i : K => F.μ i := ⟨_, rfl⟩
  have pν : IsProbabilityMeasure ν := by rw [hν]; infer_instance
  obtain ⟨g, hg⟩ : ∃ g : (∀ i : K, X i) → ℝ≥0∞, g = fun z => B.indicator 1 (z ⟨Q, hQ⟩) := ⟨_, rfl⟩
  have mg : Measurable g := by
    rw [hg]
    exact (measurable_one.indicator hB).comp (measurable_pi_apply (⟨Q, hQ⟩ : K))
  have g1 : ∀ z, g z ≤ 1 := fun z => by
    rw [hg]
    exact Set.indicator_le_self' (fun _ _ => zero_le_one) _
  have mu : ∀ w : ∀ v, X v, Measurable fun z : ∀ i : K, X i => updateFinset w K z := fun w => measurable_updateFinset
  have mRu : ∀ w : ∀ v, X v, Measurable fun z : ∀ i : K, X i => R (updateFinset w K z) := fun w => mR.comp (mu w)
  have mgR : ∀ w : ∀ v, X v, Measurable fun z : ∀ i : K, X i => g z * R (updateFinset w K z) := fun w => mg.mul (mRu w)
  -- the conditional mean, without the part of the density that does not read `K`
  have key : ∀ w, F.cond K (fun w => B.indicator 1 (w Q)) w = (∫⁻ z, g z * R (updateFinset w K z) ∂ν) / ∫⁻ z, R (updateFinset w K z) ∂ν := fun w => by
    have eT : ∀ z : ∀ i : K, X i, T (updateFinset w K z) = T w := fun z => hT _ _ fun v hv => by simp only [updateFinset, hv, dite_false]
    have eg : ∀ z : ∀ i : K, X i, B.indicator (1 : X Q → ℝ≥0∞) (updateFinset w K z Q) = g z := fun z => by
      rw [hg]
      simp only [updateFinset, hQ, dite_true]
    have e1 : (∫⋯∫⁻_K, (fun y => B.indicator 1 (y Q) * F.h y) ∂F.μ) w = T w * ∫⁻ z, g z * R (updateFinset w K z) ∂ν := by
      rw [← lintegral_const_mul _ (mgR w), hν]
      change ∫⁻ z : ∀ i : K, X i, B.indicator (1 : X Q → ℝ≥0∞) (updateFinset w K z Q) * F.h (updateFinset w K z) ∂_ = _
      refine lintegral_congr fun z => ?_
      rw [eg, hh, eT]
      ring
    have e2 : (∫⋯∫⁻_K, F.h ∂F.μ) w = T w * ∫⁻ z, R (updateFinset w K z) ∂ν := by
      rw [← lintegral_const_mul _ (mRu w), hν]
      change ∫⁻ z : ∀ i : K, X i, F.h (updateFinset w K z) ∂_ = _
      refine lintegral_congr fun z => ?_
      rw [hh, eT]
      ring
    rw [Field.cond, e1, e2, ENNReal.mul_div_mul_left _ _ (T0 w) (T1 w)]
  obtain ⟨m, hm⟩ : ∃ m, m = ∫⁻ z, g z ∂ν := ⟨_, rfl⟩
  have up : ∀ w, F.cond K (fun w => B.indicator 1 (w Q)) w ≤ E ^ 2 * m := fun w => by
    rw [key w]
    refine ENNReal.div_le_of_le_mul ?_
    have h1 : ∫⁻ z, g z * R (updateFinset w K z) ∂ν ≤ E * m := by
      rw [hm, ← lintegral_const_mul _ mg]
      refine lintegral_mono fun z => ?_
      rw [mul_comm]
      exact mul_le_mul_left (hR _) _
    have h2 : 1 ≤ E * ∫⁻ z, R (updateFinset w K z) ∂ν := by
      rw [← lintegral_const_mul _ (mRu w)]
      calc (1 : ℝ≥0∞) = ∫⁻ _z, 1 ∂ν := by rw [lintegral_one, measure_univ]
        _ ≤ _ := lintegral_mono fun z => hR' _
    calc _ ≤ E * m * 1 := by rw [mul_one]; exact h1
      _ ≤ E * m * (E * ∫⁻ z, R (updateFinset w K z) ∂ν) := mul_le_mul_right h2 _
      _ = _ := by ring
  have c1 : ∀ w, F.cond K (fun w => B.indicator 1 (w Q)) w ≤ 1 := fun w => by
    rw [key w]
    refine ENNReal.div_le_of_le_mul ?_
    rw [one_mul]
    refine lintegral_mono fun z => ?_
    calc g z * R (updateFinset w K z) ≤ 1 * R (updateFinset w K z) := mul_le_mul_left (g1 z) _
      _ = _ := one_mul _
  have low : ∀ w, m ≤ E ^ 2 * F.cond K (fun w => B.indicator 1 (w Q)) w := fun w => by
    have d0 : ∫⁻ z, R (updateFinset w K z) ∂ν ≠ 0 := fun h => by
      have h2 : 1 ≤ E * ∫⁻ z, R (updateFinset w K z) ∂ν := by
        rw [← lintegral_const_mul _ (mRu w)]
        calc (1 : ℝ≥0∞) = ∫⁻ _z, 1 ∂ν := by rw [lintegral_one, measure_univ]
          _ ≤ _ := lintegral_mono fun z => hR' _
      rw [h, mul_zero] at h2
      exact absurd h2 (by simp)
    have d1 : ∫⁻ z, R (updateFinset w K z) ∂ν ≤ E := by
      calc _ ≤ ∫⁻ _z, E ∂ν := lintegral_mono fun z => hR _
        _ = E := by rw [lintegral_const, measure_univ, mul_one]
    have h1 : m ≤ E * ∫⁻ z, g z * R (updateFinset w K z) ∂ν := by
      rw [hm, ← lintegral_const_mul _ (mgR w)]
      refine lintegral_mono fun z => ?_
      calc g z = g z * 1 := (mul_one _).symm
        _ ≤ g z * (E * R (updateFinset w K z)) := mul_le_mul_right (hR' _) _
        _ = _ := by ring
    have h3 : ∫⁻ z, g z * R (updateFinset w K z) ∂ν = F.cond K (fun w => B.indicator 1 (w Q)) w * ∫⁻ z, R (updateFinset w K z) ∂ν := by
      rw [key w, ENNReal.div_mul_cancel d0 (ne_top_of_le_ne_top E2 d1)]
    calc m ≤ E * (F.cond K (fun w => B.indicator 1 (w Q)) w * ∫⁻ z, R (updateFinset w K z) ∂ν) := by rw [← h3]; exact h1
      _ ≤ E * (F.cond K (fun w => B.indicator 1 (w Q)) w * E) := mul_le_mul_right (mul_le_mul_right d1 _) _
      _ = _ := by ring
  obtain ⟨c, hc⟩ : ∃ c, c = F.cond K (fun w => B.indicator 1 (w Q)) y := ⟨_, rfl⟩
  rw [← hc]
  have cc : c ≤ 1 := by rw [hc]; exact c1 y
  have hE : 1 + (E ^ 4 - 1) = E ^ 4 := add_tsub_cancel_of_le (one_le_pow₀ E1)
  calc _ ≤ E ^ 2 * m := up x
    _ ≤ E ^ 2 * (E ^ 2 * c) := mul_le_mul_right (by rw [hc]; exact low y) _
    _ = (1 + (E ^ 4 - 1)) * c := by rw [hE]; ring
    _ = c + (E ^ 4 - 1) * c := by rw [add_mul, one_mul]
    _ ≤ c + (E ^ 4 - 1) * 1 := add_le_add le_rfl (mul_le_mul_right cc _)
    _ = _ := by rw [mul_one]
end

/-! ### Cells of one point -/

theorem cell1_inj (m : ℕ) [NeZero m] : Injective (cell1 m 1) := by
  intro a b h
  have ha : a.val < m := by have := ZMod.val_lt a; omega
  have hb : b.val < m := by have := ZMod.val_lt b; omega
  unfold cell1 at h
  rw [Nat.div_one, Nat.div_one, ZMod.natCast_eq_natCast_iff', Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hb] at h
  exact ZMod.val_injective _ h

variable {n : Fin 4 → ℕ} [∀ i, NeZero (n i)]

theorem cellOf_inj : Injective (cellOf : Site n 1 → ∀ i, ZMod (n i)) := fun _ _ h => funext fun i => cell1_inj (n i) (congrFun h i)

/-- The plaquettes that read a cell of `K`. -/
def reads (K : Finset (∀ i, ZMod (n i))) : Finset (Site n 1 × Fin 4 × Fin 4) :=
  univ.filter fun p => cellOf p.1 ∈ K ∨ cellOf (p.1 + stp p.2.1) ∈ K ∨ cellOf (p.1 + stp p.2.2) ∈ K

theorem card_reads (K : Finset (∀ i, ZMod (n i))) : (reads K).card ≤ 48 * K.card := by
  have one : ∀ t : Fin 4 × Fin 4 → Site n 1,
      (univ.filter fun p : Site n 1 × Fin 4 × Fin 4 => cellOf (p.1 + t p.2) ∈ K).card ≤ 16 * K.card := fun t => by
    have h : (univ.filter fun p : Site n 1 × Fin 4 × Fin 4 => cellOf (p.1 + t p.2) ∈ K).card ≤
        (K ×ˢ (univ : Finset (Fin 4 × Fin 4))).card := by
      refine card_le_card_of_injOn (fun p => (cellOf (p.1 + t p.2), p.2)) (fun p hp => ?_) (fun p _ q _ hpq => ?_)
      · exact mem_coe.2 (mem_product.2 ⟨(mem_filter.1 (mem_coe.1 hp)).2, mem_univ _⟩)
      · have h0 : (cellOf (p.1 + t p.2), p.2) = (cellOf (q.1 + t q.2), q.2) := hpq
        have h1 : p.2 = q.2 := (Prod.mk.inj h0).2
        have h2 : cellOf (p.1 + t p.2) = cellOf (q.1 + t q.2) := (Prod.mk.inj h0).1
        have h3 := cellOf_inj h2
        rw [h1] at h3
        exact Prod.ext (add_right_cancel h3) h1
    rw [card_product, card_univ, Fintype.card_prod, Fintype.card_fin] at h
    omega
  have h0 := one fun _ => 0
  have h1 := one fun q => stp q.1
  have h2 := one fun q => stp q.2
  simp only [add_zero] at h0
  have hs : reads K ⊆ ((univ.filter fun p : Site n 1 × Fin 4 × Fin 4 => cellOf p.1 ∈ K) ∪
      (univ.filter fun p : Site n 1 × Fin 4 × Fin 4 => cellOf (p.1 + stp p.2.1) ∈ K)) ∪
      (univ.filter fun p : Site n 1 × Fin 4 × Fin 4 => cellOf (p.1 + stp p.2.2) ∈ K) := fun p hp => by
    rcases (mem_filter.1 hp).2 with h | h | h
    · exact mem_union_left _ (mem_union_left _ (mem_filter.2 ⟨mem_univ _, h⟩))
    · exact mem_union_left _ (mem_union_right _ (mem_filter.2 ⟨mem_univ _, h⟩))
    · exact mem_union_right _ (mem_filter.2 ⟨mem_univ _, h⟩)
  have h3 := (card_le_card hs).trans ((card_union_le _ _).trans (Nat.add_le_add_right (card_union_le _ _) _))
  omega

variable {G : Type} [Group G] [MeasurableSpace G] [MeasurableMul₂ G] [MeasurableInv G] (lam : Measure G) [IsProbabilityMeasure lam]
  {s : G → ℝ} (hs : Measurable s)

/-- **At very strong coupling the criterion holds**: all boundary values are good. -/
theorem strong_criterion (hC : ∀ g, |s g| ≤ 1/20000000) (z : ℝ≥0∞) :
    Criterion (gaugeField n 1 lam hs hC) (fun _ _ => Set.univ) (ENNReal.ofReal (1/1088)) z where
  meas _ _ := MeasurableSet.univ
  loc _ _ _ _ _ _ := Set.mem_univ _
  rare N _ := by
    rcases N.eq_empty_or_nonempty with rfl | ⟨Q, hQ⟩
    · rw [card_empty, pow_zero]
      exact (measure_mono (Set.subset_univ _)).trans (le_of_eq measure_univ)
    · refine (measure_mono (t := ∅) fun x hx => ?_).trans (by rw [measure_empty]; exact zero_le)
      obtain ⟨K, -, -, h⟩ := hx Q hQ
      exact h (Set.mem_univ _)
  influence Q K hQ hK x _ y _ _ B hB := by
    obtain ⟨e, he⟩ : ∃ e : ℝ≥0∞, e = ENNReal.ofReal (Real.exp (1/20000000)) := ⟨_, rfl⟩
    have e1 : 1 ≤ e := by
      rw [he, ← ENNReal.ofReal_one]
      exact ENNReal.ofReal_le_ofReal (Real.one_le_exp (by norm_num))
    have e2 : e ≠ ∞ := by rw [he]; exact ENNReal.ofReal_ne_top
    have cK : (reads K).card ≤ 3888 := by
      have h1 := card_reads K
      have h2 := (card_le_card hK).trans (card_ball_torus Q 1)
      omega
    have f1 : ∀ p (U : Link n 1 → G), ENNReal.ofReal (factor s p U) ≤ e := fun p U => by
      rw [he]
      refine ENNReal.ofReal_le_ofReal ?_
      unfold factor
      split_ifs
      · exact Real.exp_le_exp.2 (by linarith [(abs_le.1 (hC (plaq U p.1 p.2.1 p.2.2))).1])
      · exact Real.one_le_exp (by norm_num)
    have f2 : ∀ p (U : Link n 1 → G), 1 ≤ e * ENNReal.ofReal (factor s p U) := fun p U => by
      rw [he, ← ENNReal.ofReal_mul (Real.exp_pos _).le, ← ENNReal.ofReal_one]
      refine ENNReal.ofReal_le_ofReal ?_
      unfold factor
      split_ifs
      · rw [← Real.exp_add]
        exact Real.one_le_exp (by linarith [(abs_le.1 (hC (plaq U p.1 p.2.1 p.2.2))).2])
      · rw [mul_one]
        exact Real.one_le_exp (by norm_num)
    have h := cond_ratio (gaugeField n 1 lam hs hC) (K := K) (E := e ^ 3888)
      (R := fun y => ∏ p ∈ reads K, ENNReal.ofReal (factor s p (glue y))) (T := fun y => ∏ p ∈ (reads K)ᶜ, ENNReal.ofReal (factor s p (glue y)))
      (Finset.measurable_fun_prod _ fun p _ => ((factor_meas hs p).comp glue_meas).ennreal_ofReal) (one_le_pow₀ e1) (ENNReal.pow_ne_top e2)
      (fun y => by
        rw [gaugeField, Field.of_h]
        exact (Finset.prod_mul_prod_compl _ _).symm)
      (fun y y' h => Finset.prod_congr rfl fun p hp => by
        have hp' := mem_compl.1 hp
        have q : ¬ (cellOf p.1 ∈ K ∨ cellOf (p.1 + stp p.2.1) ∈ K ∨ cellOf (p.1 + stp p.2.2) ∈ K) := fun hq => hp' (mem_filter.2 ⟨mem_univ _, hq⟩)
        push Not at q
        have q1 := h _ q.1
        have q2 := h _ q.2.1
        have q3 := h _ q.2.2
        have e : plaq (glue y) p.1 p.2.1 p.2.2 = plaq (glue y') p.1 p.2.1 p.2.2 := by
          unfold plaq glue
          rw [q1, q2, q3]
        unfold factor
        rw [e])
      (fun y => Finset.prod_ne_zero_iff.2 fun p _ => (ENNReal.ofReal_pos.2 (factor_pos s p _)).ne')
      (fun y => ENNReal.prod_ne_top fun p _ => ENNReal.ofReal_ne_top)
      (fun y => by
        calc ∏ p ∈ reads K, ENNReal.ofReal (factor s p (glue y)) ≤ ∏ _p ∈ reads K, e := Finset.prod_le_prod' fun p _ => f1 p _
          _ = e ^ (reads K).card := Finset.prod_const _
          _ ≤ e ^ 3888 := pow_le_pow_right₀ e1 cK)
      (fun y => by
        calc (1 : ℝ≥0∞) ≤ ∏ p ∈ reads K, (e * ENNReal.ofReal (factor s p (glue y))) := Finset.one_le_prod' fun p _ => f2 p _
          _ = e ^ (reads K).card * ∏ p ∈ reads K, ENNReal.ofReal (factor s p (glue y)) := by rw [Finset.prod_mul_distrib, Finset.prod_const]
          _ ≤ _ := mul_le_mul_left (pow_le_pow_right₀ e1 cK) _)
      hQ hB x y
    refine h.trans (add_le_add le_rfl ?_)
    rw [tsub_le_iff_right, ← pow_mul, he, ← ENNReal.ofReal_pow (Real.exp_pos _).le, ← Real.exp_nat_mul, ← ENNReal.ofReal_one,
      ← ENNReal.ofReal_add (by norm_num) (by norm_num)]
    refine ENNReal.ofReal_le_ofReal ?_
    have h4 := Real.abs_exp_sub_one_sub_id_le (x := ((3888 * 4 : ℕ) : ℝ) * (1/20000000)) (by rw [abs_of_nonneg (by positivity)]; norm_num)
    have h5 := (abs_le.1 h4).2
    have h6 : ((3888 * 4 : ℕ) : ℝ) * (1/20000000) + (((3888 * 4 : ℕ) : ℝ) * (1/20000000)) ^ 2 ≤ 1/1088 := by norm_num
    linarith

include hs in
/-- **Exponential decay of correlations in lattice gauge theory at very strong coupling**, with four long directions and uniformly in the size of the
torus.  No hypothesis is left. -/
theorem strong_decay (hC : ∀ g, |s g| ≤ 1/20000000) {A A' : Finset (∀ i, ZMod (n i))} {M : ℕ} {F H : (Link n 1 → G) → ℝ} (hF : Measurable F)
    (hH : Measurable H) (hF1 : ∀ U, |F U| ≤ 1) (hH1 : ∀ U, |H U| ≤ 1) (hFA : ∀ U U', (∀ p : Link n 1, cellOf p.1 ∈ A → U p = U' p) → F U = F U')
    (hHA : ∀ U U', (∀ p : Link n 1, cellOf p.1 ∈ A' → U p = U' p) → H U = H U') (far : ∀ u ∈ A, ∀ w ∈ A', 2 * M ≤ (torus n).d u w) :
    |gibbs n 1 lam s (fun U => F U * H U) - gibbs n 1 lam s F * gibbs n 1 lam s H| ≤ 12 * 2 ^ A.card * Real.exp (-(1/48960000)) ^ M :=
  gauge_decay lam hs hC (strong_criterion lam hs hC _) hF hH hF1 hH1 hFA hHA far

end Rare
#print axioms Rare.strong_criterion
#print axioms Rare.strong_decay
