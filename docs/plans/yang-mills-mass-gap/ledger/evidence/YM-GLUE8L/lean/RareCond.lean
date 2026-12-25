import RarePage
/-!
# YM-GLUE8L: conditional means of a field with a positive bounded density

`F.cond Λ G x` is the mean of `G` when the values of `x` off `Λ` are held.  The file has the rules of calculation (monotone on the fiber, additive,
constants, the tower property), the comparison of means from the comparison of probabilities (`cond_tv`), and the separation `cond_far`: revealed cells at
distance 2 from `I` cut the field.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
open MeasureTheory Finset Function
open scoped ENNReal

namespace Rare

variable {V : Type} [Fintype V] [DecidableEq V] {D : Cells V} {X : V → Type} [∀ v, MeasurableSpace (X v)]

attribute [instance] Field.prob

/-- `G` does not read the cells in `Λ`. -/
def Free (Λ : Finset V) (G : (∀ v, X v) → ℝ≥0∞) : Prop := ∀ x y, (∀ v, v ∉ Λ → x v = y v) → G x = G y

theorem upd_off (x : ∀ v, X v) (Λ : Finset V) (y : ∀ i : Λ, X i) {v : V} (hv : v ∉ Λ) : updateFinset x Λ y v = x v := by
  simp [updateFinset, hv]

/-- The product of some of the factors. -/
def Field.part (F : Field D X) (S : Finset ℕ) (x : ∀ v, X v) : ℝ≥0∞ := ∏ i ∈ S, F.φ i x

theorem Field.part_meas (F : Field D X) (S : Finset ℕ) : Measurable (F.part S) := by
  unfold Field.part
  exact Finset.measurable_fun_prod S fun i _ => F.meas i

theorem Field.part_ne (F : Field D X) (S : Finset ℕ) (x : ∀ v, X v) : F.part S x ≠ 0 :=
  Finset.prod_ne_zero_iff.mpr fun i _ => F.pos i x

theorem Field.part_bdd (F : Field D X) (S : Finset ℕ) : ∃ c : ℝ≥0∞, c ≠ ∞ ∧ ∀ x, F.part S x ≤ c := by
  choose c hc hb using F.bdd
  exact ⟨∏ i ∈ S, c i, ENNReal.prod_ne_top fun i _ => hc i, fun x => Finset.prod_le_prod' fun i _ => hb i x⟩

theorem Field.h_meas (F : Field D X) : Measurable F.h := F.part_meas F.ι

section Marg
variable {μ : ∀ v, Measure (X v)}

theorem marg_mul {Λ : Finset V} {c k : (∀ v, X v) → ℝ≥0∞} (hc : Free Λ c) (hk : Measurable k) (x : ∀ v, X v) :
    (∫⋯∫⁻_Λ, (fun y => c y * k y) ∂μ) x = c x * (∫⋯∫⁻_Λ, k ∂μ) x := by
  have hm : Measurable fun y : ∀ i : Λ, X i => k (updateFinset x Λ y) := hk.comp measurable_updateFinset
  unfold lmarginal
  rw [← lintegral_const_mul _ hm]
  refine lintegral_congr fun y => ?_
  change c _ * k _ = c x * k _
  rw [hc _ x fun v hv => upd_off x Λ y hv]

theorem marg_congr_on {Λ : Finset V} {S : Set V} {k : (∀ v, X v) → ℝ≥0∞} (hk : ∀ x y, (∀ v ∈ S, x v = y v) → k x = k y)
    {x x' : ∀ v, X v} (hx : ∀ v ∈ S, v ∉ Λ → x v = x' v) : (∫⋯∫⁻_Λ, k ∂μ) x = (∫⋯∫⁻_Λ, k ∂μ) x' := by
  refine lintegral_congr fun y => hk _ _ fun v hv => ?_
  by_cases h : v ∈ Λ
  · simp [updateFinset, h]
  · rw [upd_off x Λ y h, upd_off x' Λ y h, hx v hv h]

end Marg

theorem Field.Z_ne (F : Field D X) (S : Finset ℕ) (Λ : Finset V) (x : ∀ v, X v) : (∫⋯∫⁻_Λ, F.part S ∂F.μ) x ≠ 0 := by
  have hm : Measurable fun y : ∀ i : Λ, X i => F.part S (updateFinset x Λ y) := (F.part_meas S).comp measurable_updateFinset
  have hs : support (fun y : ∀ i : Λ, X i => F.part S (updateFinset x Λ y)) = Set.univ :=
    Set.eq_univ_of_forall fun y => F.part_ne S _
  refine ((lintegral_pos_iff_support hm).2 ?_).ne'
  rw [hs, measure_univ]
  exact zero_lt_one

theorem Field.Z_top (F : Field D X) (S : Finset ℕ) (Λ : Finset V) (x : ∀ v, X v) : (∫⋯∫⁻_Λ, F.part S ∂F.μ) x ≠ ∞ := by
  obtain ⟨c, hc, hb⟩ := F.part_bdd S
  refine ne_top_of_le_ne_top hc ?_
  calc (∫⋯∫⁻_Λ, F.part S ∂F.μ) x ≤ ∫⁻ _ : ∀ i : Λ, X i, c ∂Measure.pi fun i : Λ => F.μ i := lintegral_mono fun y => hb _
    _ = c := by rw [lintegral_const, measure_univ, mul_one]

section Cond
variable (F : Field D X) {Λ Λ' : Finset V} {G G' : (∀ v, X v) → ℝ≥0∞} {x x' : ∀ v, X v}

/-- The mean is monotone on the fiber of the held values. -/
theorem Field.cond_mono (h : ∀ y, (∀ v, v ∉ Λ → y v = x v) → G y ≤ G' y) : F.cond Λ G x ≤ F.cond Λ G' x := by
  unfold Field.cond
  refine ENNReal.div_le_div_right ?_ _
  exact lintegral_mono fun y => mul_le_mul' (h _ fun v hv => upd_off x Λ y hv) le_rfl

theorem Field.cond_const (c : ℝ≥0∞) (x : ∀ v, X v) : F.cond Λ (fun _ => c) x = c := by
  unfold Field.cond
  rw [marg_mul (c := fun _ => c) (fun _ _ _ => rfl) F.h_meas]
  exact ENNReal.mul_div_cancel_right (F.Z_ne F.ι Λ x) (F.Z_top F.ι Λ x)

theorem Field.cond_add (hG : Measurable G) (x : ∀ v, X v) :
    F.cond Λ (fun y => G y + G' y) x = F.cond Λ G x + F.cond Λ G' x := by
  unfold Field.cond
  rw [← ENNReal.add_div]
  congr 1
  have hm : Measurable fun y : ∀ i : Λ, X i => G (updateFinset x Λ y) * F.h (updateFinset x Λ y) :=
    (hG.mul F.h_meas).comp measurable_updateFinset
  exact (lintegral_congr fun y => add_mul _ _ _).trans (lintegral_add_left hm _)

theorem Field.cond_mul {c : (∀ v, X v) → ℝ≥0∞} (hc : Free Λ c) (hG : Measurable G) (x : ∀ v, X v) :
    F.cond Λ (fun y => c y * G y) x = c x * F.cond Λ G x := by
  have hm : Measurable fun y => G y * F.h y := hG.mul F.h_meas
  unfold Field.cond
  rw [← mul_div_assoc, ← marg_mul hc hm]
  simp only [mul_assoc]

theorem Field.cond_isFree (G : (∀ v, X v) → ℝ≥0∞) : Free Λ (F.cond Λ G) := fun x y h => by
  unfold Field.cond
  rw [lmarginal_congr F.μ _ h, lmarginal_congr F.μ _ h]

theorem Field.cond_free (hG : Free Λ G) (x : ∀ v, X v) : F.cond Λ G x = G x :=
  le_antisymm ((F.cond_mono (G' := fun _ => G x) fun y hy => (hG y x hy).le).trans_eq (F.cond_const _ _))
    ((F.cond_const _ _).symm.trans_le (F.cond_mono (G := fun _ => G x) fun y hy => (hG y x hy).ge))

theorem Field.cond_meas (hG : Measurable G) : Measurable (F.cond Λ G) :=
  (Measurable.lmarginal F.μ (hG.mul F.h_meas)).div (Measurable.lmarginal F.μ F.h_meas)

theorem Field.cond_le (c : ℝ≥0∞) (h : ∀ y, G y ≤ c) (x : ∀ v, X v) : F.cond Λ G x ≤ c :=
  (F.cond_mono fun y _ => h y).trans_eq (F.cond_const c x)

/-- Two independent means: a bound for every pair of points of the two fibers gives a bound for the means. -/
theorem Field.cond_sep {G₁ G₂ : (∀ v, X v) → ℝ≥0∞}
    (h : ∀ y y', (∀ v, v ∉ Λ → y v = x v) → (∀ v, v ∉ Λ → y' v = x' v) → G y ≤ G₁ y + G₂ y') :
    F.cond Λ G x ≤ F.cond Λ G₁ x + F.cond Λ G₂ x' := by
  have h1 : ∀ y', (∀ v, v ∉ Λ → y' v = x' v) → F.cond Λ G x ≤ G₂ y' + F.cond Λ G₁ x := fun y' hy' => by
    refine (F.cond_mono (G' := fun y => G₂ y' + G₁ y) fun y hy => (h y y' hy hy').trans_eq (add_comm _ _)).trans_eq ?_
    rw [F.cond_add measurable_const, F.cond_const]
  calc F.cond Λ G x = F.cond Λ (fun _ => F.cond Λ G x) x' := (F.cond_const _ _).symm
    _ ≤ F.cond Λ (fun y' => F.cond Λ G₁ x + G₂ y') x' := F.cond_mono fun y' hy' => (h1 y' hy').trans_eq (add_comm _ _)
    _ = _ := by rw [F.cond_add measurable_const, F.cond_const]

/-- The tower property. -/
theorem Field.cond_tower (hs : Λ' ⊆ Λ) (hG : Measurable G) (x : ∀ v, X v) : F.cond Λ (F.cond Λ' G) x = F.cond Λ G x := by
  have key : ∫⋯∫⁻_Λ, (fun y => F.cond Λ' G y * F.h y) ∂F.μ = ∫⋯∫⁻_Λ, (fun y => G y * F.h y) ∂F.μ := by
    have hd : Disjoint (Λ \ Λ') Λ' := Finset.sdiff_disjoint
    have m1 : Measurable fun y => F.cond Λ' G y * F.h y := (F.cond_meas hG).mul F.h_meas
    have m2 : Measurable fun y => G y * F.h y := hG.mul F.h_meas
    rw [← Finset.sdiff_union_of_subset hs, lmarginal_union F.μ _ m1 hd, lmarginal_union F.μ _ m2 hd]
    congr 1
    funext y
    rw [marg_mul (F.cond_isFree G) F.h_meas]
    exact ENNReal.div_mul_cancel (F.Z_ne F.ι Λ' y) (F.Z_top F.ι Λ' y)
  unfold Field.cond at key ⊢
  rw [key]

/-! ### The law of the whole field -/

theorem Field.point (F : Field D X) : Nonempty (∀ v, X v) := Classical.nonempty_pi.2 fun v => nonempty_of_isProbabilityMeasure (F.μ v)

theorem Field.lintegral_law (hG : Measurable G) (x : ∀ v, X v) : ∫⁻ y, G y ∂F.law = F.cond univ G x := by
  unfold Field.law Field.cond
  rw [lintegral_smul_measure, lintegral_withDensity_eq_lintegral_mul _ F.h_meas hG, lmarginal_univ, lmarginal_univ, smul_eq_mul,
    ENNReal.div_eq_inv_mul]
  simp only [Pi.mul_apply, mul_comm]

instance Field.law_prob : IsProbabilityMeasure F.law := ⟨by
  obtain ⟨x⟩ := F.point
  rw [← lintegral_one, F.lintegral_law measurable_const x, F.cond_const]⟩

theorem Field.law_cond (Λ : Finset V) (hG : Measurable G) : ∫⁻ y, F.cond Λ G y ∂F.law = ∫⁻ y, G y ∂F.law := by
  obtain ⟨x⟩ := F.point
  rw [F.lintegral_law (F.cond_meas hG) x, F.lintegral_law hG x, F.cond_tower (subset_univ _) hG]

/-! ### Means from probabilities -/

/-- The law with the values of `x` off `Λ` held, as a measure. -/
def Field.kernel (F : Field D X) (Λ : Finset V) (x : ∀ v, X v) : Measure (∀ v, X v) :=
  ((∫⋯∫⁻_Λ, F.h ∂F.μ) x)⁻¹ • ((Measure.pi fun i : Λ => F.μ i).map (updateFinset x Λ)).withDensity F.h

theorem Field.lintegral_kernel (hG : Measurable G) (x : ∀ v, X v) : ∫⁻ y, G y ∂F.kernel Λ x = F.cond Λ G x := by
  unfold Field.kernel Field.cond
  rw [lintegral_smul_measure, lintegral_withDensity_eq_lintegral_mul _ F.h_meas hG,
    lintegral_map (F.h_meas.mul hG) measurable_updateFinset, smul_eq_mul, ENNReal.div_eq_inv_mul]
  congr 1
  exact lintegral_congr fun y => mul_comm _ _

/-- If the probabilities of two laws differ by at most `δ`, the means of a function with values in `[0, c]` differ by at most `c δ`. -/
theorem tv_fun {Y : Type} [MeasurableSpace Y] {P P' : Measure Y} {δ c : ℝ≥0∞} (hc : c ≠ ∞) {r : Y → ℝ≥0∞} (hr : Measurable r)
    (hb : ∀ y, r y ≤ c) (h : ∀ t : ℝ, P {y | t < (r y).toReal} ≤ P' {y | t < (r y).toReal} + δ) :
    ∫⁻ y, r y ∂P ≤ ∫⁻ y, r y ∂P' + c * δ := by
  have L : ∀ Q : Measure Y, ∫⁻ y, r y ∂Q = ∫⁻ t in Set.Ioi (0 : ℝ), Q {y | t < (r y).toReal} := fun Q => by
    rw [← lintegral_eq_lintegral_meas_lt Q (Filter.Eventually.of_forall fun y => ENNReal.toReal_nonneg) hr.ennreal_toReal.aemeasurable]
    exact lintegral_congr fun y => (ENNReal.ofReal_toReal (ne_top_of_le_ne_top hc (hb y))).symm
  rw [L P, L P']
  calc ∫⁻ t in Set.Ioi (0 : ℝ), P {y | t < (r y).toReal}
      ≤ ∫⁻ t in Set.Ioi (0 : ℝ), (P' {y | t < (r y).toReal} + (Set.Iio c.toReal).indicator (fun _ => δ) t) := by
        refine lintegral_mono fun t => ?_
        by_cases ht : t < c.toReal
        · rw [Set.indicator_of_mem (show t ∈ Set.Iio c.toReal from ht)]
          exact h t
        · have he : {y | t < (r y).toReal} = ∅ := by
            ext y
            simp only [Set.mem_setOf_eq, Set.mem_empty_iff_false, iff_false, not_lt]
            exact (ENNReal.toReal_mono hc (hb y)).trans (not_lt.1 ht)
          rw [he, measure_empty]
          exact zero_le
    _ = (∫⁻ t in Set.Ioi (0 : ℝ), P' {y | t < (r y).toReal}) + c * δ := by
        rw [lintegral_add_right _ (measurable_const.indicator measurableSet_Iio)]
        congr 1
        rw [lintegral_indicator measurableSet_Iio, Measure.restrict_restrict measurableSet_Iio, lintegral_const,
          Measure.restrict_apply MeasurableSet.univ, Set.univ_inter, Set.Iio_inter_Ioi, Real.volume_Ioo, sub_zero,
          ENNReal.ofReal_toReal hc, mul_comm]

theorem Field.cond_tv {Q : V} {δ c : ℝ≥0∞} (hc : c ≠ ∞) {r : X Q → ℝ≥0∞} (hr : Measurable r) (hb : ∀ q, r q ≤ c)
    (h : ∀ B : Set (X Q), MeasurableSet B →
      F.cond Λ (fun w => B.indicator 1 (w Q)) x ≤ F.cond Λ (fun w => B.indicator 1 (w Q)) x' + δ) :
    F.cond Λ (fun w => r (w Q)) x ≤ F.cond Λ (fun w => r (w Q)) x' + c * δ := by
  have hm : Measurable fun w : ∀ v, X v => r (w Q) := hr.comp (measurable_pi_apply Q)
  rw [← F.lintegral_kernel hm, ← F.lintegral_kernel hm]
  refine tv_fun hc hm (fun w => hb _) fun t => ?_
  have hB : MeasurableSet {q : X Q | t < (r q).toReal} := measurableSet_lt measurable_const hr.ennreal_toReal
  have e : ∀ y, F.kernel Λ y {w | t < (r (w Q)).toReal} = F.cond Λ (fun w => ({q : X Q | t < (r q).toReal}).indicator 1 (w Q)) y := fun y => by
    have hi : Measurable fun w : ∀ v, X v => ({q : X Q | t < (r q).toReal}).indicator (1 : X Q → ℝ≥0∞) (w Q) :=
      (measurable_one.indicator hB).comp (measurable_pi_apply Q)
    rw [← F.lintegral_kernel hi, ← lintegral_indicator_one (measurableSet_lt measurable_const hm.ennreal_toReal)]
    rfl
  rw [e, e]
  exact h _ hB

/-! ### Separation -/

/-- If no cell of `Λ` has distance exactly 2 from `I`, the part of the field at distance at least 2 from `I` does not feel the values on `I`. -/
theorem Field.cond_far {I : Finset V} (hG : Measurable G) (gap : ∀ v ∈ Λ, (∃ u ∈ I, D.d u v ≤ 2) → ∃ u ∈ I, D.d u v ≤ 1)
    (hf : ∀ y y', (∀ v ∈ {v | ∀ u ∈ I, 2 ≤ D.d u v}, y v = y' v) → G y = G y') (hx : ∀ v, v ∉ Λ → v ∉ I → x v = x' v) :
    F.cond Λ G x = F.cond Λ G x' := by
  classical
  obtain ⟨S, hS⟩ : ∃ S : Set V, S = {v | ∀ u ∈ I, 2 ≤ D.d u v} := ⟨_, rfl⟩
  rw [← hS] at hf
  obtain ⟨Λo, hΛo⟩ : ∃ L, L = Λ.filter (· ∈ S) := ⟨_, rfl⟩
  obtain ⟨Λi, hΛi⟩ : ∃ L, L = Λ.filter (· ∉ S) := ⟨_, rfl⟩
  have hu : Λ = Λi ∪ Λo := by
    ext v
    rw [hΛi, hΛo, mem_union, mem_filter, mem_filter]
    tauto
  have hd : Disjoint Λi Λo := by
    rw [Finset.disjoint_left, hΛi, hΛo]
    intro v h1 h2
    exact (mem_filter.1 h1).2 (mem_filter.1 h2).2
  obtain ⟨So, hSo⟩ : ∃ L, L = F.ι.filter fun i => ∃ v ∈ F.supp i, v ∈ Λo := ⟨_, rfl⟩
  obtain ⟨Si, hSi⟩ : ∃ L, L = F.ι.filter fun i => ¬ ∃ v ∈ F.supp i, v ∈ Λo := ⟨_, rfl⟩
  have hh : ∀ y, F.h y = F.part Si y * F.part So y := fun y => by
    rw [mul_comm, hSo, hSi]
    exact (Finset.prod_filter_mul_prod_filter_not F.ι _ fun i => F.φ i y).symm
  -- the outer factors read `S` only
  have ho : ∀ y y', (∀ v ∈ S, y v = y' v) → F.part So y = F.part So y' := fun y y' h => by
    refine Finset.prod_congr rfl fun i hi => F.loc i y y' fun v hv => h v ?_
    rw [hSo] at hi
    obtain ⟨w, hw, hwo⟩ := (mem_filter.1 hi).2
    rw [hΛo] at hwo
    obtain ⟨hwΛ, hwS⟩ := mem_filter.1 hwo
    rw [hS] at hwS ⊢
    intro u hu
    have h3 : 3 ≤ D.d u w := by
      by_contra hlt
      obtain ⟨u', hu', h1⟩ := gap w hwΛ ⟨u, hu, by omega⟩
      have := hwS u' hu'
      omega
    have h4 := D.tri u v w
    have h5 := F.small i v hv w hw
    omega
  -- the inner factors do not read `Λo`
  have hin : Free Λo (F.part Si) := fun y y' h => Finset.prod_congr rfl fun i hi => F.loc i y y' fun v hv => h v fun hvo => by
    rw [hSi] at hi
    exact (mem_filter.1 hi).2 ⟨v, hv, hvo⟩
  have key : ∀ K : (∀ v, X v) → ℝ≥0∞, Measurable K → (∀ y y', (∀ v ∈ S, y v = y' v) → K y = K y') → ∀ y,
      (∫⋯∫⁻_Λ, (fun w => K w * F.h w) ∂F.μ) y
        = (∫⋯∫⁻_Λo, (fun w => K w * F.part So w) ∂F.μ) y * (∫⋯∫⁻_Λi, F.part Si ∂F.μ) y := by
    intro K hK hKS y
    have m : Measurable fun w => K w * F.h w := hK.mul F.h_meas
    have e : (∫⋯∫⁻_Λo, (fun w => K w * F.h w) ∂F.μ)
        = fun w => (∫⋯∫⁻_Λo, (fun w => K w * F.part So w) ∂F.μ) w * F.part Si w := by
      funext w
      have m2 : Measurable fun w => K w * F.part So w := hK.mul (F.part_meas So)
      rw [mul_comm, ← marg_mul hin m2]
      refine lintegral_congr fun y => ?_
      change K _ * F.h _ = F.part Si _ * (K _ * F.part So _)
      rw [hh]
      ring
    rw [hu, lmarginal_union F.μ _ m hd, e]
    refine marg_mul (fun w w' hw => ?_) (F.part_meas Si) y
    refine marg_congr_on (S := S) (fun a b hab => by rw [hKS a b hab, ho a b hab]) fun v hv hvo => hw v fun hvi => ?_
    rw [hΛi] at hvi
    exact (mem_filter.1 hvi).2 hv
  have e1 : ∀ y, F.cond Λ G y = (∫⋯∫⁻_Λo, (fun w => G w * F.part So w) ∂F.μ) y / (∫⋯∫⁻_Λo, F.part So ∂F.μ) y := fun y => by
    have h1 := key (fun _ => 1) measurable_const (fun _ _ _ => rfl) y
    simp only [one_mul] at h1
    have h2 := key G hG hf y
    unfold Field.cond
    rw [h2]
    refine (congrArg _ h1).trans ?_
    exact ENNReal.mul_div_mul_right _ _ (F.Z_ne Si Λi y) (F.Z_top Si Λi y)
  have hxx : ∀ v ∈ S, v ∉ Λo → x v = x' v := fun v hv hvo => by
    refine hx v (fun hvΛ => hvo ?_) fun hvI => ?_
    · rw [hΛo]
      exact mem_filter.2 ⟨hvΛ, hv⟩
    · rw [hS] at hv
      have := hv v hvI
      rw [D.self] at this
      omega
  rw [e1 x, e1 x', marg_congr_on (S := S) (fun a b hab => by rw [hf a b hab, ho a b hab]) hxx, marg_congr_on (S := S) ho hxx]

end Cond

end Rare
