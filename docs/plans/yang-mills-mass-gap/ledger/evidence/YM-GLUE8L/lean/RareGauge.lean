import RareTorus
/-!
# YM-GLUE8L: the criterion for lattice gauge theory in four dimensions

The torus has `n i * L` points in the direction `i`; it is cut into cells of side `L`.  The gauge group `G` is any group with a measurable
multiplication and a probability measure `lam` (for a compact group: Haar measure), and `s` is any bounded measurable function (for SU(2) with the
Wilson action: `s g = β (1 - Re tr g / 2)`).

* `Link n L → G`: the fields.  `plaq U x i j`: the product around a plaquette.  `action s U`: the sum of `s` over the plaquettes.
* `gibbs n L lam s F`: the expectation `∫ F exp (-S) / ∫ exp (-S)`.
* `gaugeField`: the same theory as a `Field` on the cells: the variable of a cell is the collection of the links that start in it.  `glue` puts the
  cells together again.
* **`gauge_decay`**: if the one-box criterion holds for the cells of side `L` with the influence `1/1088` and the rarity `13600 ^ (-446148000000)`, then
  the correlations of the Gibbs expectation decay: for `|F|, |H| ≤ 1` that depend on the links that start in the cells of `A` and of `A'`, at a
  distance of at least `2 M` cells, `|⟨F H⟩ - ⟨F⟩ ⟨H⟩| ≤ 12 · 2 ^ |A| · exp (-M / 48960000)`.

**What it does not say.**  The criterion is a hypothesis.  It is not shown here for any coupling.  The numbers do not depend on `L`, on the torus, on
the group or on `s`.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
open MeasureTheory Finset Function
open scoped ENNReal

namespace Rare

/-! ### A field from factors that are indexed by any finite type -/

/-- A field with factors `w p`, `p` in a finite type. -/
def Field.of {V : Type} [Fintype V] [DecidableEq V] {D : Cells V} {X : V → Type} [∀ v, MeasurableSpace (X v)] {P : Type} [Fintype P]
    (μ : ∀ v, Measure (X v)) (prob : ∀ v, IsProbabilityMeasure (μ v)) (supp : P → Finset V) (w : P → (∀ v, X v) → ℝ≥0∞)
    (meas : ∀ p, Measurable (w p)) (pos : ∀ p x, w p x ≠ 0) (bdd : ∀ p, ∃ c : ℝ≥0∞, c ≠ ∞ ∧ ∀ x, w p x ≤ c)
    (loc : ∀ p x y, (∀ v ∈ supp p, x v = y v) → w p x = w p y) (small : ∀ p, ∀ u ∈ supp p, ∀ v ∈ supp p, D.d u v ≤ 1) : Field D X where
  μ := μ
  prob := prob
  ι := range (Fintype.card P)
  supp k := if h : k < Fintype.card P then supp ((Fintype.equivFin P).symm ⟨k, h⟩) else ∅
  φ k x := if h : k < Fintype.card P then w ((Fintype.equivFin P).symm ⟨k, h⟩) x else 1
  meas k := by
    by_cases h : k < Fintype.card P
    · simp only [h, dite_true]
      exact meas _
    · simp only [h, dite_false]
      exact measurable_const
  pos k x := by
    by_cases h : k < Fintype.card P
    · simp only [h, dite_true]
      exact pos _ _
    · simp only [h, dite_false]
      exact one_ne_zero
  bdd k := by
    by_cases h : k < Fintype.card P
    · simp only [h, dite_true]
      exact bdd _
    · simp only [h, dite_false]
      exact ⟨1, ENNReal.one_ne_top, fun _ => le_rfl⟩
  loc k x y hxy := by
    by_cases h : k < Fintype.card P
    · simp only [h, dite_true] at hxy ⊢
      exact loc _ _ _ hxy
    · simp only [h, dite_false]
  small k := by
    by_cases h : k < Fintype.card P
    · simp only [h, dite_true]
      exact small _
    · simp only [h, dite_false]
      intro u hu
      exact absurd hu (notMem_empty u)

theorem Field.of_h {V : Type} [Fintype V] [DecidableEq V] {D : Cells V} {X : V → Type} [∀ v, MeasurableSpace (X v)] {P : Type} [Fintype P]
    {μ : ∀ v, Measure (X v)} {prob : ∀ v, IsProbabilityMeasure (μ v)} {supp : P → Finset V} {w : P → (∀ v, X v) → ℝ≥0∞}
    {meas : ∀ p, Measurable (w p)} {pos : ∀ p x, w p x ≠ 0} {bdd : ∀ p, ∃ c : ℝ≥0∞, c ≠ ∞ ∧ ∀ x, w p x ≤ c}
    {loc : ∀ p x y, (∀ v ∈ supp p, x v = y v) → w p x = w p y} {small : ∀ p, ∀ u ∈ supp p, ∀ v ∈ supp p, D.d u v ≤ 1} (x : ∀ v, X v) :
    (Field.of (D := D) μ prob supp w meas pos bdd loc small).h x = ∏ p, w p x := by
  change ∏ k ∈ range (Fintype.card P), (if h : k < Fintype.card P then w ((Fintype.equivFin P).symm ⟨k, h⟩) x else 1) = _
  rw [Finset.prod_range]
  refine Fintype.prod_equiv (Fintype.equivFin P).symm _ _ fun k => ?_
  rw [dif_pos k.2]

/-! ### The lattice -/

/-- The points of the torus with `n i * L` points in the direction `i`. -/
abbrev Site (n : Fin 4 → ℕ) (L : ℕ) : Type := ∀ i, ZMod (n i * L)

/-- The links: `(x, i)` goes from `x` in the direction `i`. -/
abbrev Link (n : Fin 4 → ℕ) (L : ℕ) : Type := Site n L × Fin 4

variable {n : Fin 4 → ℕ} {L : ℕ}

/-- The unit vector in the direction `i`. -/
def stp (i : Fin 4) : Site n L := Pi.single i 1

/-- The cell of a point. -/
def cellOf (x : Site n L) : ∀ i, ZMod (n i) := fun i => cell1 (n i) L (x i)

theorem cellOf_stp [∀ i, NeZero (n i)] [NeZero L] (x : Site n L) (i j : Fin 4) : cyc (cellOf (x + stp i) j) (cellOf x j) ≤ 1 := by
  by_cases h : j = i
  · subst h
    have e : (x + stp j : Site n L) j = x j + 1 := by rw [Pi.add_apply, stp, Pi.single_eq_same]
    rw [cellOf, cellOf, e]
    exact cell1_succ _ _ _
  · have e : (x + stp i : Site n L) j = x j := by rw [Pi.add_apply, stp, Pi.single_eq_of_ne h, add_zero]
    rw [cellOf, cellOf, e, cyc_self]
    exact zero_le_one

theorem cellOf_stp_ne (x : Site n L) {i j : Fin 4} (h : j ≠ i) : cellOf (x + stp i) j = cellOf x j := by
  have e : (x + stp i : Site n L) j = x j := by rw [Pi.add_apply, stp, Pi.single_eq_of_ne h, add_zero]
  rw [cellOf, cellOf, e]

variable {G : Type} [Group G]

/-- The product around the plaquette at `x` in the plane `(i, j)`. -/
def plaq (U : Link n L → G) (x : Site n L) (i j : Fin 4) : G := U (x, i) * U (x + stp i, j) * (U (x + stp j, i))⁻¹ * (U (x, j))⁻¹

section
variable [∀ i, NeZero (n i)] [NeZero L]

/-- The action: the sum of `s` over all plaquettes. -/
def action (s : G → ℝ) (U : Link n L → G) : ℝ := ∑ x : Site n L, ∑ i, ∑ j, if i < j then s (plaq U x i j) else 0

variable [MeasurableSpace G]

/-- The expectation of `F`. -/
def gibbs (n : Fin 4 → ℕ) (L : ℕ) [∀ i, NeZero (n i)] [NeZero L] (lam : Measure G) (s : G → ℝ) (F : (Link n L → G) → ℝ) : ℝ :=
  (∫ U : Link n L → G, F U * Real.exp (-action s U) ∂Measure.pi fun _ => lam) / ∫ U : Link n L → G, Real.exp (-action s U) ∂Measure.pi fun _ => lam

end

/-! ### The same theory on the cells -/

/-- The variable of a cell: the links that start in it. -/
abbrev Part (n : Fin 4 → ℕ) (L : ℕ) (G : Type) (v : ∀ i, ZMod (n i)) : Type := {p : Link n L // cellOf p.1 = v} → G

/-- Put the cells together. -/
def glue (y : ∀ v, Part n L G v) : Link n L → G := fun p => y (cellOf p.1) ⟨p, rfl⟩

variable [MeasurableSpace G]

theorem glue_meas : Measurable (glue : (∀ v, Part n L G v) → Link n L → G) := by
  refine measurable_pi_iff.2 fun p => ?_
  have h1 : Measurable fun y : ∀ v, Part n L G v => y (cellOf p.1) := measurable_pi_apply _
  have h2 : Measurable fun z : Part n L G (cellOf p.1) => z ⟨p, rfl⟩ := measurable_pi_apply _
  exact h2.comp h1

variable [∀ i, NeZero (n i)] [NeZero L]

theorem glue_map (lam : Measure G) [IsProbabilityMeasure lam] :
    (Measure.pi fun v => (Measure.pi fun _ => lam : Measure (Part n L G v))).map glue = Measure.pi fun _ : Link n L => lam := by
  symm
  refine Measure.pi_eq fun S hS => ?_
  rw [Measure.map_apply glue_meas (MeasurableSet.univ_pi hS)]
  have e : (glue : (∀ v, Part n L G v) → Link n L → G) ⁻¹' (Set.pi Set.univ S) =
      Set.pi Set.univ fun v => Set.pi Set.univ fun p : {p : Link n L // cellOf p.1 = v} => S p.1 := by
    ext y
    simp only [Set.mem_preimage, Set.mem_pi, Set.mem_univ, true_implies]
    constructor
    · rintro h v ⟨p, rfl⟩
      exact h p
    · exact fun h p => h (cellOf p.1) ⟨p, rfl⟩
  rw [e, Measure.pi_pi]
  simp only [Measure.pi_pi]
  exact Fintype.prod_fiberwise (fun p : Link n L => cellOf p.1) fun p => lam (S p)

variable [MeasurableMul₂ G] [MeasurableInv G]

theorem plaq_meas (x : Site n L) (i j : Fin 4) : Measurable fun U : Link n L → G => plaq U x i j := by
  have h : ∀ p : Link n L, Measurable fun U : Link n L → G => U p := fun p => measurable_pi_apply p
  exact (((h _).mul (h _)).mul (h _).inv).mul (h _).inv

/-- The factor of one plaquette. -/
def factor (s : G → ℝ) (p : Site n L × Fin 4 × Fin 4) (U : Link n L → G) : ℝ := if p.2.1 < p.2.2 then Real.exp (-s (plaq U p.1 p.2.1 p.2.2)) else 1

theorem factor_pos (s : G → ℝ) (p : Site n L × Fin 4 × Fin 4) (U : Link n L → G) : 0 < factor s p U := by
  unfold factor
  split_ifs
  · exact Real.exp_pos _
  · exact one_pos

theorem factor_meas {s : G → ℝ} (hs : Measurable s) (p : Site n L × Fin 4 × Fin 4) : Measurable (factor (n := n) (L := L) s p) := by
  unfold factor
  split_ifs
  · exact (hs.comp (plaq_meas _ _ _)).neg.exp
  · exact measurable_const

theorem prod_factor (s : G → ℝ) (U : Link n L → G) : ∏ p, factor s p U = Real.exp (-action s U) := by
  rw [action, ← Finset.sum_neg_distrib, Real.exp_sum, Fintype.prod_prod_type]
  refine Finset.prod_congr rfl fun x _ => ?_
  rw [← Finset.sum_neg_distrib, Real.exp_sum, Fintype.prod_prod_type]
  refine Finset.prod_congr rfl fun i _ => ?_
  rw [← Finset.sum_neg_distrib, Real.exp_sum]
  refine Finset.prod_congr rfl fun j _ => ?_
  unfold factor
  split_ifs
  · rfl
  · rw [neg_zero, Real.exp_zero]

/-- **The gauge theory as a field on the cells.** -/
def gaugeField (n : Fin 4 → ℕ) (L : ℕ) [∀ i, NeZero (n i)] [NeZero L] (lam : Measure G) [IsProbabilityMeasure lam] {s : G → ℝ}
    (hs : Measurable s) {C : ℝ} (hC : ∀ g, |s g| ≤ C) : Field (torus n) (Part n L G) :=
  Field.of (P := Site n L × Fin 4 × Fin 4) (fun _ => Measure.pi fun _ => lam) (fun _ => inferInstance)
    (fun p => if p.2.1 < p.2.2 then {cellOf p.1, cellOf (p.1 + stp p.2.1), cellOf (p.1 + stp p.2.2)} else ∅)
    (fun p y => ENNReal.ofReal (factor s p (glue y)))
    (fun p => ((factor_meas hs p).comp glue_meas).ennreal_ofReal)
    (fun p y => (ENNReal.ofReal_pos.2 (factor_pos s p _)).ne')
    (fun p => ⟨ENNReal.ofReal (Real.exp C), ENNReal.ofReal_ne_top, fun y => by
      refine ENNReal.ofReal_le_ofReal ?_
      unfold factor
      split_ifs
      · exact Real.exp_le_exp.2 (by linarith [(abs_le.1 (hC (plaq (glue y) p.1 p.2.1 p.2.2))).1])
      · exact Real.one_le_exp ((abs_nonneg _).trans (hC 1))⟩)
    (fun p y y' h => by
      unfold factor
      split_ifs with hij
      · rw [if_pos hij] at h
        have h1 := h _ (mem_insert_self _ _)
        have h2 := h _ (mem_insert_of_mem (mem_insert_self _ _))
        have h3 := h _ (mem_insert_of_mem (mem_insert_of_mem (mem_singleton_self _)))
        have e : plaq (glue y) p.1 p.2.1 p.2.2 = plaq (glue y') p.1 p.2.1 p.2.2 := by
          unfold plaq glue
          rw [h1, h2, h3]
        rw [e]
      · rfl)
    (fun p => by
      by_cases hij : p.2.1 < p.2.2
      · rw [if_pos hij]
        have h1 : (torus n).d (cellOf (p.1 + stp p.2.1)) (cellOf p.1) ≤ 1 := torus_le.2 fun k => cellOf_stp _ _ _
        have h2 : (torus n).d (cellOf (p.1 + stp p.2.2)) (cellOf p.1) ≤ 1 := torus_le.2 fun k => cellOf_stp _ _ _
        have h3 : (torus n).d (cellOf (p.1 + stp p.2.1)) (cellOf (p.1 + stp p.2.2)) ≤ 1 := torus_le.2 fun k => by
          by_cases hk : k = p.2.1
          · rw [cellOf_stp_ne p.1 (show k ≠ p.2.2 by rw [hk]; exact hij.ne)]
            exact cellOf_stp _ _ _
          · rw [cellOf_stp_ne p.1 hk, cyc_symm]
            exact cellOf_stp _ _ _
        have h0 : ∀ v, (torus n).d v v ≤ 1 := fun v => by rw [(torus n).self]; exact zero_le_one
        intro u hu v hv
        simp only [mem_insert, mem_singleton] at hu hv
        rcases hu with rfl | rfl | rfl <;> rcases hv with rfl | rfl | rfl <;>
          first | exact h0 _ | assumption | (rw [(torus n).symm]; assumption)
      · rw [if_neg hij]
        intro u hu
        exact absurd hu (notMem_empty u))

theorem action_meas {s : G → ℝ} (hs : Measurable s) : Measurable (action (n := n) (L := L) s) := by
  unfold action
  refine Finset.measurable_fun_sum _ fun x _ => Finset.measurable_fun_sum _ fun i _ => Finset.measurable_fun_sum _ fun j _ => ?_
  split_ifs
  · exact hs.comp (plaq_meas _ _ _)
  · exact measurable_const

theorem action_low {s : G → ℝ} {C : ℝ} (hC : ∀ g, |s g| ≤ C) (U : Link n L → G) :
    -((Fintype.card (Site n L × Fin 4 × Fin 4) : ℝ) * C) ≤ action s U := by
  have C0 : 0 ≤ C := (abs_nonneg _).trans (hC 1)
  have e : action s U = ∑ p : Site n L × Fin 4 × Fin 4, if p.2.1 < p.2.2 then s (plaq U p.1 p.2.1 p.2.2) else 0 := by
    rw [action, Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun x _ => ?_
    rw [Fintype.sum_prod_type]
  rw [e, ← nsmul_eq_mul, ← Finset.card_univ, ← smul_neg]
  refine Finset.card_nsmul_le_sum _ _ _ fun p _ => ?_
  split_ifs
  · exact (abs_le.1 (hC _)).1
  · linarith

variable (lam : Measure G) [IsProbabilityMeasure lam] {s : G → ℝ} (hs : Measurable s) {C : ℝ} (hC : ∀ g, |s g| ≤ C)

theorem gauge_h (y : ∀ v, Part n L G v) : (gaugeField n L lam hs hC).h y = ENNReal.ofReal (Real.exp (-action s (glue y))) := by
  rw [gaugeField, Field.of_h, ← prod_factor, ENNReal.ofReal_prod_of_nonneg fun p _ => (factor_pos s p _).le]

/-- The law of the field on the cells gives the expectations of the gauge theory. -/
theorem gauge_law {F : (Link n L → G) → ℝ} (hF : Measurable F) :
    ∫ y, F (glue y) ∂(gaugeField n L lam hs hC).law = gibbs n L lam s F := by
  obtain ⟨π, hπ⟩ : ∃ π, π = Measure.pi fun v => (Measure.pi fun _ => lam : Measure (Part n L G v)) := ⟨_, rfl⟩
  have pπ : IsProbabilityMeasure π := by rw [hπ]; infer_instance
  have mS : Measurable fun U : Link n L → G => Real.exp (-action s U) := (action_meas hs).neg.exp
  have mSg : Measurable fun y : ∀ v, Part n L G v => Real.exp (-action s (glue y)) := mS.comp glue_meas
  have h1 : (gaugeField n L lam hs hC).h = fun y => ENNReal.ofReal (Real.exp (-action s (glue y))) := funext fun y => gauge_h lam hs hC y
  have hμ : Measure.pi (gaugeField n L lam hs hC).μ = π := by rw [hπ]; rfl
  have ch : ∀ {f : (Link n L → G) → ℝ}, Measurable f → ∫ y, f (glue y) ∂π = ∫ U, f U ∂Measure.pi fun _ : Link n L => lam := fun {f} hf => by
    rw [← glue_map lam, ← hπ, integral_map glue_meas.aemeasurable hf.aestronglyMeasurable]
  have iS : Integrable (fun y => Real.exp (-action s (glue y))) π := by
    refine Integrable.of_bound mSg.aestronglyMeasurable (Real.exp ((Fintype.card (Site n L × Fin 4 × Fin 4) : ℝ) * C))
      (Filter.Eventually.of_forall fun y => ?_)
    rw [Real.norm_eq_abs, abs_of_pos (Real.exp_pos _)]
    exact Real.exp_le_exp.2 (by linarith [action_low hC (glue y)])
  have hZ : (∫⁻ y, ENNReal.ofReal (Real.exp (-action s (glue y))) ∂π) = ENNReal.ofReal (∫ y, Real.exp (-action s (glue y)) ∂π) :=
    (ofReal_integral_eq_lintegral_ofReal iS (Filter.Eventually.of_forall fun y => (Real.exp_pos _).le)).symm
  have Z0 : 0 ≤ ∫ y, Real.exp (-action s (glue y)) ∂π := integral_nonneg fun y => (Real.exp_pos _).le
  rw [Field.law, hμ, h1, hZ, integral_smul_measure, integral_withDensity_eq_integral_toReal_smul mSg.ennreal_ofReal
    (Filter.Eventually.of_forall fun y => ENNReal.ofReal_lt_top), ENNReal.toReal_inv, ENNReal.toReal_ofReal Z0]
  have e : ∀ y, (ENNReal.ofReal (Real.exp (-action s (glue y)))).toReal • F (glue y) = F (glue y) * Real.exp (-action s (glue y)) := fun y => by
    rw [ENNReal.toReal_ofReal (Real.exp_pos _).le, smul_eq_mul, mul_comm]
  simp only [e]
  rw [gibbs, ch mS, ch (f := fun U => F U * Real.exp (-action s U)) (hF.mul mS), smul_eq_mul, inv_mul_eq_div]

/-- **Exponential decay in lattice gauge theory from one box.** -/
theorem gauge_decay {good : (∀ i, ZMod (n i)) → Finset (∀ i, ZMod (n i)) → Set (∀ v, Part n L G v)}
    (crit : Criterion (gaugeField n L lam hs hC) good (ENNReal.ofReal (1/1088)) (ENNReal.ofReal ((1/3400 / 4) ^ (68000000 * 6561))))
    {A A' : Finset (∀ i, ZMod (n i))} {M : ℕ} {F H : (Link n L → G) → ℝ} (hF : Measurable F) (hH : Measurable H) (hF1 : ∀ U, |F U| ≤ 1)
    (hH1 : ∀ U, |H U| ≤ 1) (hFA : ∀ U U', (∀ p : Link n L, cellOf p.1 ∈ A → U p = U' p) → F U = F U')
    (hHA : ∀ U U', (∀ p : Link n L, cellOf p.1 ∈ A' → U p = U' p) → H U = H U') (far : ∀ u ∈ A, ∀ w ∈ A', 2 * M ≤ (torus n).d u w) :
    |gibbs n L lam s (fun U => F U * H U) - gibbs n L lam s F * gibbs n L lam s H| ≤ 12 * 2 ^ A.card * Real.exp (-(1/48960000)) ^ M := by
  have h := rare_four (fun v => card_shell_torus v) (fun v => (card_ball_torus v 2).trans (by norm_num))
    (fun v => (card_ball_torus v 4).trans (by norm_num)) crit A A' M (fun y => F (glue y)) (fun y => H (glue y)) (hF.comp glue_meas)
    (hH.comp glue_meas) (fun y => hF1 _) (fun y => hH1 _)
    (fun y y' h => hFA _ _ fun p hp => by unfold glue; rw [h _ hp]) (fun y y' h => hHA _ _ fun p hp => by unfold glue; rw [h _ hp]) far
  rw [gauge_law lam hs hC hF, gauge_law lam hs hC hH, gauge_law lam hs hC (F := fun U => F U * H U) (hF.mul hH)] at h
  exact h

end Rare
#print axioms Rare.gauge_decay
