import RareCount
/-!
# YM-GLUE8L: one step of the exploration, as an inequality between means

The field is known off `Λ` in two copies `x`, `x'`, which agree off `Λ` and off a set `I`.  A step reveals more cells.

* `Criterion.trial_tv`: the laws of one cell `Q` at distance exactly 2 from `I` differ by at most `δ` plus the two probabilities that `Q` is bad.
* `Field.trial_step`: **trial**, the cell `Q` is revealed.  If the two copies agree at `Q` the cost is `w`, otherwise `w + e`, and the laws of the
  cell differ by at most `t`: then the cost before the step is `w + e t`.  No coupling is needed: the second copy enters through an infimum.
* `Field.test_step`: **test**, if `Q` is bad with probability at least `l` in one of the copies, the cost before the step has the factor `1 - l/2`,
  because every bad cell halves the cost.
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
open MeasureTheory Finset Function
open scoped ENNReal

namespace Rare

variable {V : Type} [Fintype V] [DecidableEq V] {D : Cells V} {X : V → Type} [∀ v, MeasurableSpace (X v)]
variable {F : Field D X} {good : V → Finset V → Set (∀ v, X v)} {δ z : ℝ≥0∞}

theorem Criterion.trial_tv (hC : Criterion F good δ z) {Λ I : Finset V} {Q : V} (hQ : Q ∈ Λ) (far : ∀ w ∈ I, 2 ≤ D.d w Q)
    {x x' : ∀ v, X v} (hx : ∀ v, v ∉ Λ → v ∉ I → x v = x' v) (B : Set (X Q)) (hB : MeasurableSet B) :
    F.cond Λ (fun w => B.indicator 1 (w Q)) x ≤ F.cond Λ (fun w => B.indicator 1 (w Q)) x'
      + (δ + F.cond Λ ((bad D good Q).indicator 1) x + F.cond Λ ((bad D good Q).indicator 1) x') := by
  obtain ⟨K, hK⟩ : ∃ K, K = D.ball Q 1 ∩ Λ := ⟨_, rfl⟩
  have hKΛ : K ⊆ Λ := by rw [hK]; exact inter_subset_right
  have hKb : K ⊆ D.ball Q 1 := by rw [hK]; exact inter_subset_left
  have hQK : Q ∈ K := by rw [hK]; exact mem_inter.2 ⟨self_mem_ball Q 1, hQ⟩
  have hm : Measurable fun w : ∀ v, X v => B.indicator (1 : X Q → ℝ≥0∞) (w Q) := (measurable_one.indicator hB).comp (measurable_pi_apply Q)
  obtain ⟨β, hβ⟩ : ∃ β, β = F.cond K (fun w => B.indicator 1 (w Q)) := ⟨_, rfl⟩
  have mβ : Measurable β := by rw [hβ]; exact F.cond_meas hm
  have β1 : ∀ y, β y ≤ 1 := fun y => by
    rw [hβ]
    refine F.cond_le 1 (fun w => ?_) y
    by_cases h : w Q ∈ B
    · rw [Set.indicator_of_mem h, Pi.one_apply]
    · rw [Set.indicator_of_notMem h]
      exact zero_le
  have mβδ : Measurable fun y => β y + δ := mβ.add_const δ
  have step : F.cond Λ β x ≤ F.cond Λ ((bad D good Q).indicator 1) x + F.cond Λ (fun y => (β y + δ) + (bad D good Q).indicator 1 y) x' := by
    refine F.cond_sep fun y y' hy hy' => ?_
    by_cases h1 : y ∈ bad D good Q
    · rw [Set.indicator_of_mem h1, Pi.one_apply]
      exact (β1 y).trans le_self_add
    · by_cases h2 : y' ∈ bad D good Q
      · rw [Set.indicator_of_mem h2, Pi.one_apply]
        exact (β1 y).trans (le_add_self.trans le_add_self)
      · have g1 : y ∈ good Q K := by
          by_contra h
          exact h1 ⟨K, hQK, hKb, h⟩
        have g2 : y' ∈ good Q K := by
          by_contra h
          exact h2 ⟨K, hQK, hKb, h⟩
        have h3 := hC.influence Q K hQK hKb y g1 y' g2 (fun v hv hvK => ?_) B hB
        · rw [← hβ] at h3
          exact h3.trans (le_self_add.trans le_add_self)
        · have hvΛ : v ∉ Λ := fun h => hvK (by rw [hK]; exact mem_inter.2 ⟨hv, h⟩)
          rw [hy v hvΛ, hy' v hvΛ]
          refine hx v hvΛ fun hvI => ?_
          have h4 := far v hvI
          rw [mem_ball, D.symm] at hv
          omega
  rw [← F.cond_tower hKΛ hm x, ← F.cond_tower hKΛ hm x', ← hβ]
  refine step.trans_eq ?_
  rw [F.cond_add mβδ, F.cond_add mβ, F.cond_const]
  ring

/-- **Trial.** -/
theorem Field.trial_step (F : Field D X) {Λ : Finset V} {Q : V} (hQ : Q ∈ Λ) {x x' : ∀ v, X v} {H φ : (∀ v, X v) → ℝ≥0∞}
    (mH : Measurable H) (mφ : Measurable φ) (fH : Free (Λ.erase Q) H) (fφ : Free (Λ.erase Q) φ) {w e t : ℝ≥0∞} (he : e ≠ ∞)
    (h0 : ∀ y y', (∀ v, v ∉ Λ → y v = x v) → (∀ v, v ∉ Λ → y' v = x' v) → y Q = y' Q → H y ≤ H y' + w + φ y + φ y')
    (h1 : ∀ y y', (∀ v, v ∉ Λ → y v = x v) → (∀ v, v ∉ Λ → y' v = x' v) → H y ≤ H y' + (w + e) + φ y + φ y')
    (tv : ∀ B : Set (X Q), MeasurableSet B →
      F.cond Λ (fun w => B.indicator 1 (w Q)) x ≤ F.cond Λ (fun w => B.indicator 1 (w Q)) x' + t) :
    F.cond Λ H x ≤ F.cond Λ H x' + (w + e * t) + F.cond Λ φ x + F.cond Λ φ x' := by
  -- the second copy with the value `q` at `Q`
  obtain ⟨A, hA⟩ : ∃ A : X Q → ℝ≥0∞, A = fun q => H (update x' Q q) + φ (update x' Q q) := ⟨_, rfl⟩
  have hA' : ∀ q, A q = H (update x' Q q) + φ (update x' Q q) := fun q => by rw [hA]
  have upd : ∀ q, ∀ v, v ∉ Λ → update x' Q q v = x' v := fun q v hv => update_of_ne (fun h => hv (by rw [h]; exact hQ)) _ _
  have mA : Measurable A := by
    rw [hA]
    exact (mH.comp (measurable_update x')).add (mφ.comp (measurable_update x'))
  have fA : ∀ y', (∀ v, v ∉ Λ → y' v = x' v) → A (y' Q) = H y' + φ y' := fun y' hy' => by
    have e1 : ∀ v, v ∉ Λ.erase Q → update x' Q (y' Q) v = y' v := fun v hv => by
      by_cases h : v = Q
      · subst h
        exact update_self _ _ _
      · rw [update_of_ne h]
        exact (hy' v fun hΛ => hv (mem_erase.2 ⟨h, hΛ⟩)).symm
    rw [hA', fH _ _ e1, fφ _ _ e1]
  obtain ⟨m, hm⟩ : ∃ m, m = ⨅ q, A q := ⟨_, rfl⟩
  have mA' : ∀ q, m ≤ A q := fun q => by rw [hm]; exact iInf_le _ q
  obtain ⟨r, hr⟩ : ∃ r : X Q → ℝ≥0∞, r = fun q => min (A q - m) e := ⟨_, rfl⟩
  have hr' : ∀ q, r q = min (A q - m) e := fun q => by rw [hr]
  have mr : Measurable r := by
    rw [hr]
    exact (mA.sub measurable_const).min measurable_const
  have key : ∀ y, (∀ v, v ∉ Λ → y v = x v) → H y ≤ φ y + ((m + w) + r (y Q)) := fun y hy => by
    have a0 : H y ≤ A (y Q) + w + φ y := by
      refine (h0 y (update x' Q (y Q)) hy (upd _) (update_self _ _ _).symm).trans_eq ?_
      rw [hA']
      ring
    have a1 : H y ≤ m + ((w + e) + φ y) := by
      have h : ∀ q, H y ≤ A q + ((w + e) + φ y) := fun q => by
        refine (h1 y (update x' Q q) hy (upd _)).trans_eq ?_
        rw [hA']
        ring
      rw [hm, ENNReal.iInf_add]
      exact le_iInf h
    rw [hr']
    rcases le_total (A (y Q) - m) e with h | h
    · rw [min_eq_left h]
      refine a0.trans_eq ?_
      rw [show φ y + ((m + w) + (A (y Q) - m)) = (m + (A (y Q) - m)) + w + φ y by ring, add_tsub_cancel_of_le (mA' _)]
    · rw [min_eq_right h]
      refine a1.trans_eq ?_
      ring
  have last : m + F.cond Λ (fun y => r (y Q)) x' ≤ F.cond Λ H x' + F.cond Λ φ x' := by
    rw [← F.cond_add mH]
    calc m + F.cond Λ (fun y => r (y Q)) x' = F.cond Λ (fun y => m + r (y Q)) x' := by rw [F.cond_add measurable_const, F.cond_const]
      _ ≤ F.cond Λ (fun y => H y + φ y) x' := F.cond_mono fun y hy => by
          rw [← fA y hy, hr']
          exact (add_le_add le_rfl (min_le_left _ _)).trans_eq (add_tsub_cancel_of_le (mA' _))
  calc F.cond Λ H x ≤ F.cond Λ (fun y => φ y + ((m + w) + r (y Q))) x := F.cond_mono key
    _ = F.cond Λ φ x + ((m + w) + F.cond Λ (fun y => r (y Q)) x) := by
        rw [F.cond_add mφ, F.cond_add measurable_const, F.cond_const]
    _ ≤ F.cond Λ φ x + ((m + w) + (F.cond Λ (fun y => r (y Q)) x' + e * t)) :=
        add_le_add le_rfl (add_le_add le_rfl (F.cond_tv he mr (fun q => by rw [hr']; exact min_le_right _ _) tv))
    _ = F.cond Λ φ x + (m + F.cond Λ (fun y => r (y Q)) x') + (w + e * t) := by ring
    _ ≤ F.cond Λ φ x + (F.cond Λ H x' + F.cond Λ φ x') + (w + e * t) := add_le_add (add_le_add le_rfl last) le_rfl
    _ = _ := by ring

open Classical in
/-- `1/2` on `S` and 1 elsewhere. -/
def half (S : Set (∀ v, X v)) (y : ∀ v, X v) : ℝ≥0∞ := if y ∈ S then 2⁻¹ else 1

theorem half_le (S : Set (∀ v, X v)) (y : ∀ v, X v) : half S y ≤ 1 := by
  unfold half
  split_ifs
  · exact ENNReal.inv_le_one.2 one_le_two
  · exact le_rfl

theorem half_meas {S : Set (∀ v, X v)} (hS : MeasurableSet S) : Measurable (half S) := by
  classical
  unfold half
  exact Measurable.ite hS measurable_const measurable_const

theorem half_add (S : Set (∀ v, X v)) (y : ∀ v, X v) : half S y + 2⁻¹ * S.indicator 1 y = 1 := by
  by_cases h : y ∈ S
  · rw [Set.indicator_of_mem h, half, if_pos h, Pi.one_apply, mul_one, ENNReal.inv_two_add_inv_two]
  · rw [Set.indicator_of_notMem h, half, if_neg h, mul_zero, add_zero]

/-- The mean of `half S`, if `S` has at least the probability `l`. -/
theorem Field.cond_half (F : Field D X) {Λ : Finset V} {S : Set (∀ v, X v)} (hS : MeasurableSet S) {l : ℝ} (hl0 : 0 ≤ l) (hl1 : l ≤ 1)
    {x : ∀ v, X v} (h : ENNReal.ofReal l ≤ F.cond Λ (S.indicator 1) x) : F.cond Λ (half S) x ≤ ENNReal.ofReal (1 - l / 2) := by
  have mi : Measurable (S.indicator (1 : (∀ v, X v) → ℝ≥0∞)) := measurable_one.indicator hS
  have e1 : F.cond Λ (half S) x + 2⁻¹ * F.cond Λ (S.indicator 1) x = 1 := by
    rw [← F.cond_mul (c := fun _ => 2⁻¹) (fun _ _ _ => rfl) mi, ← F.cond_add (half_meas hS)]
    simp only [half_add]
    exact F.cond_const 1 x
  have e2 : ENNReal.ofReal (l / 2) ≤ 2⁻¹ * F.cond Λ (S.indicator 1) x := by
    refine le_trans (le_of_eq ?_) (mul_le_mul' le_rfl h)
    rw [div_eq_inv_mul, ENNReal.ofReal_mul (by norm_num), ENNReal.ofReal_inv_of_pos (by norm_num)]
    norm_num
  have e3 : F.cond Λ (half S) x + ENNReal.ofReal (l / 2) ≤ ENNReal.ofReal (1 - l / 2) + ENNReal.ofReal (l / 2) := by
    rw [← ENNReal.ofReal_add (by linarith) (by linarith), sub_add_cancel, ENNReal.ofReal_one, ← e1]
    exact add_le_add le_rfl e2
  exact (ENNReal.add_le_add_iff_right ENNReal.ofReal_ne_top).1 e3

/-- **Test.** -/
theorem Field.test_step (F : Field D X) {Λ : Finset V} {x x' : ∀ v, X v} {H φ : (∀ v, X v) → ℝ≥0∞} (mH : Measurable H)
    {S : Set (∀ v, X v)} (hS : MeasurableSet S) {l : ℝ} (hl0 : 0 ≤ l) (hl1 : l ≤ 1) {w : ℝ≥0∞}
    (h : ∀ y y', (∀ v, v ∉ Λ → y v = x v) → (∀ v, v ∉ Λ → y' v = x' v) → H y ≤ H y' + w * half S y * half S y' + φ y + φ y')
    (hl : ENNReal.ofReal l ≤ F.cond Λ (S.indicator 1) x ∨ ENNReal.ofReal l ≤ F.cond Λ (S.indicator 1) x') :
    F.cond Λ H x ≤ F.cond Λ H x' + w * ENNReal.ofReal (1 - l / 2) + F.cond Λ φ x + F.cond Λ φ x' := by
  have mw : Measurable fun y => w * half S y := (half_meas hS).const_mul w
  have mwH : Measurable fun y => w * half S y + H y := mw.add mH
  have cw : ∀ y : ∀ v, X v, F.cond Λ (fun y => w * half S y) y = w * F.cond Λ (half S) y := fun y =>
    F.cond_mul (c := fun _ => w) (fun _ _ _ => rfl) (half_meas hS) y
  rcases hl with hl | hl
  · have h1 : F.cond Λ H x ≤ F.cond Λ (fun y => w * half S y + φ y) x + F.cond Λ (fun y => H y + φ y) x' := by
      refine F.cond_sep fun y y' hy hy' => (h y y' hy hy').trans ?_
      calc H y' + w * half S y * half S y' + φ y + φ y' ≤ H y' + w * half S y * 1 + φ y + φ y' := by gcongr; exact half_le S y'
        _ = w * half S y + φ y + (H y' + φ y') := by ring
    rw [F.cond_add mw, F.cond_add mH, cw] at h1
    calc F.cond Λ H x ≤ w * F.cond Λ (half S) x + F.cond Λ φ x + (F.cond Λ H x' + F.cond Λ φ x') := h1
      _ ≤ w * ENNReal.ofReal (1 - l / 2) + F.cond Λ φ x + (F.cond Λ H x' + F.cond Λ φ x') := by
          gcongr
          exact F.cond_half hS hl0 hl1 hl
      _ = _ := by ring
  · have h1 : F.cond Λ H x ≤ F.cond Λ φ x + F.cond Λ (fun y => (w * half S y + H y) + φ y) x' := by
      refine F.cond_sep fun y y' hy hy' => (h y y' hy hy').trans ?_
      calc H y' + w * half S y * half S y' + φ y + φ y' ≤ H y' + w * 1 * half S y' + φ y + φ y' := by gcongr; exact half_le S y
        _ = φ y + (w * half S y' + H y' + φ y') := by ring
    rw [F.cond_add mwH, F.cond_add mw, cw] at h1
    calc F.cond Λ H x ≤ F.cond Λ φ x + (w * F.cond Λ (half S) x' + F.cond Λ H x' + F.cond Λ φ x') := h1
      _ ≤ F.cond Λ φ x + (w * ENNReal.ofReal (1 - l / 2) + F.cond Λ H x' + F.cond Λ φ x') := by
          gcongr
          exact F.cond_half hS hl0 hl1 hl
      _ = _ := by ring

end Rare
