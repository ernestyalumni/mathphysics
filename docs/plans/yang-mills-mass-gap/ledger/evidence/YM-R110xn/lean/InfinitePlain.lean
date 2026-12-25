import Laplace
/-!
# YM-R110x: the Wilson weight as a density without transports and loops

`Laplace.core` holds for every density with the properties `Dens`, not only for the densities of the histories.  Here it is
shown that the Wilson weight itself has these properties.

* `noPath`, `plainClip`: with these data the action of the source is the Wilson action, if there is no large plaquette
  (`channels_small`), and it is smaller than the Wilson action if there is one (`channels_large`).
* `bare_dens`: the Wilson weight has the properties `Dens`, with the constant `E = 0`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG
open scoped BigOperators

/-! ### No transports and no loops -/
/-- A slot for the terms with the coefficient 0. -/
def noSlot : Slot := ⟨[], ⟨(0, 1), by decide⟩⟩
def noAtom (G : Gauge) (k : ℕ) : Atom G k := ⟨fun _ => noSlot, fun _ => 0⟩
/-- All rows and loops have the coefficient 0. -/
def noPath (G : Gauge) : PathData G :=
  ⟨fun _ _ => (0, noSlot), fun _ => noAtom G 2, fun _ => noAtom G 3, fun _ => noAtom G 4⟩
def plainClip : Clip where
  direct := 1
  linear := 1/32
  relaxation := 1
  quadratic_pos := one_pos
  tail_pos := by norm_num
  kink := by norm_num
  radius_pos := one_pos

theorem zero_budget {c : ℝ} (hc : 0 ≤ c) {f : ℕ → ℝ} (hf : ∀ i, f i = 0) : SumBudget f c := by
  obtain rfl : f = fun _ => 0 := funext hf
  exact ⟨fun _ => le_rfl, summable_zero, by rw [tsum_zero]; exact hc⟩

section
variable {G : Gauge}

theorem noAtom_magnitude (k : ℕ) : (noAtom G k).magnitude = 0 := by simp [Atom.magnitude, noAtom]
theorem noAtom_budget (k : ℕ) (σ : ℝ) : (noAtom G k).budget σ = 0 := by
  unfold Atom.budget; rw [noAtom_magnitude, zero_mul]
theorem noAtom_poly (k : ℕ) (x : Fin k → G.Color) : (noAtom G k).poly x = 0 := by simp [Atom.poly, noAtom]
theorem noAtom_invariant (k : ℕ) : (noAtom G k).Invariant := fun u x => by rw [noAtom_poly, noAtom_poly]
theorem noAtom_placed {k : ℕ} {n : Side} (p : BudgetPoint) (U : Config G n) (x : Site n) : (noAtom G k).placed p U x = 0 := by
  have h := (noAtom G k).placed_bound p U x
  rw [noAtom_magnitude, zero_mul] at h
  exact abs_nonpos_iff.1 h

theorem noPath_symbol (i j : PlaqAxes) : (noPath G).symbol0 i j = 0 := by simp [PathData.symbol0, noPath]
theorem noPath_coeff (a : Fin 2 → PlaqAxes) (x : Fin 2 → G.ColorIndex) (k : ℕ) : (noPath G).loop_coeff a x k = 0 := by
  simp [PathData.loop_coeff, noPath, noAtom]

theorem noPath_bounds {σ c Λ : ℝ} (hσ : 0 < σ) (hc : 0 ≤ c) (hΛ : 0 ≤ Λ) : (noPath G).Bounds plainClip σ c Λ where
  width := hσ
  rows p := zero_budget hc fun i => by simp [noPath]
  two := zero_budget hΛ fun i => noAtom_budget 2 σ
  three := zero_budget hc fun i => noAtom_budget 3 σ
  four := zero_budget hc fun i => noAtom_budget 4 σ
  invariant i := ⟨noAtom_invariant 2, noAtom_invariant 3, noAtom_invariant 4⟩
  symTerms p q := by
    have e : (fun k => if ((noPath G).row p k).2.plaq = q then ((noPath G).row p k).1 else 0) = fun _ => (0:ℝ) := by
      funext k; simp [noPath]
    rw [e]; exact summable_zero
  metric i j := by
    simp only [noPath_symbol, mul_zero, Finset.sum_const_zero, add_zero]
    rfl
  loopTerms i x := by
    refine ⟨?_, fun l => ?_⟩
    · have e : (noPath G).loop_coeff i x = fun _ => 0 := funext fun k => noPath_coeff i x k
      rw [e]; exact summable_zero
    · simp only [noPath_coeff, zero_mul]; exact summable_zero
  loop_normal i x := by
    refine ⟨?_, fun l => ?_⟩
    · simp only [noPath_coeff, tsum_zero]
    · simp only [noPath_coeff, zero_mul, tsum_zero]

/-! ### The action without transports -/
variable {n : Side} {p : BudgetPoint} {β : ℝ}

theorem noPath_principal (U : Config G n) : (noPath G).principal plainClip p β U =
    β * ∑ f : Face (Per n), PathData.clipped plainClip p.threshold (G.chord (faceValue U f)) := by
  have h1 : ∀ f : Face (Per n), (noPath G).baseTerm plainClip p U f =
      PathData.clipped plainClip p.threshold (G.chord (faceValue U f)) := fun f => by
    have h : (noPath G).ell U f = 0 := by simp [PathData.ell, PathData.ellTerms, noPath]
    unfold PathData.baseTerm
    rw [h]; simp
  have h2 : ∀ (k : ℕ) (x : Site n), PathData.atomSeries (fun _ => noAtom G k) p U x = 0 := fun k x => by
    unfold PathData.atomSeries
    simp only [noAtom_placed, tsum_zero]
  have h3 : ∀ x : Site n, PathData.atomSeries (noPath G).cubic p U x = 0 := h2 3
  have h4 : ∀ x : Site n, PathData.atomSeries (noPath G).quartic p U x = 0 := h2 4
  have h5 : ∀ x : Site n, PathData.atomSeries (noPath G).loop p U x = 0 := h2 2
  unfold PathData.principal
  simp only [h1, h3, h4, h5, add_zero, Finset.sum_const_zero]

theorem clip_small (u : G.El) {t : ℝ} (h : G.chord u ≤ t) : PathData.clipped plainClip t (G.chord u) = G.price u := by
  unfold PathData.clipped
  rw [if_pos h, G.chord_price]
  change 1 * (2 * G.price u) / 2 = _
  ring

theorem clip_large (u : G.El) {t : ℝ} (ht : 0 < t) (h : t < G.chord u) :
    PathData.clipped plainClip t (G.chord u) + 15/32 * t ^ 2 ≤ G.price u := by
  unfold PathData.clipped
  rw [if_neg (not_le.2 h)]
  change 1/32 * t * G.chord u + 15/32 * t ^ 2 ≤ _
  have h1 := G.chord_price u
  nlinarith

theorem clip_le (u : G.El) {t : ℝ} (ht : 0 < t) : PathData.clipped plainClip t (G.chord u) ≤ G.price u := by
  rcases le_or_gt (G.chord u) t with h | h
  · exact (clip_small u h).le
  · have := clip_large u ht h
    nlinarith [sq_nonneg t]

theorem chord_signed (U : Config G n) (s : Signed) (f : Face (Per n)) :
    G.chord (faceValue (YM.Lattice.pull s 0 U) f) = G.chord (faceValue U (Face.send s 0 f)) :=
  Face.send_price U f s 0 G.chord G.chord_inv fun k g => G.chord_conj g k

theorem mean_signed (a : ℝ) : (Fintype.card Signed : ℝ)⁻¹ * ∑ _s : Signed, a = a := by
  rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, ← mul_assoc, inv_mul_cancel₀, one_mul]
  exact Nat.cast_ne_zero.2 (Fintype.card_ne_zero (α := Signed))

/-- Without large plaquettes the action is the Wilson action. -/
theorem channels_small {U : Config G n} (h : ∀ f, G.chord (faceValue U f) ≤ p.threshold) :
    (noPath G).inChannels plainClip p β U = β * energy U := by
  have h1 : ∀ s : Signed, (noPath G).principal plainClip p β (YM.Lattice.pull s 0 U) = β * energy U := fun s => by
    rw [noPath_principal, ← energy_pull U s 0]
    congr 1
    exact Finset.sum_congr rfl fun f _ => clip_small _ (by rw [chord_signed]; exact h _)
  unfold PathData.inChannels
  simp only [h1]
  exact mean_signed _

/-- With a large plaquette it is smaller than the Wilson action. -/
theorem channels_large (hβ : 0 ≤ β) {U : Config G n} (h : ∃ f, p.threshold < G.chord (faceValue U f)) :
    (noPath G).inChannels plainClip p β U ≤ β * energy U - β * (15/32 * p.threshold ^ 2) := by
  obtain ⟨f, hf⟩ := h
  have ht := p.threshold_pos
  have h1 : ∀ s : Signed, (noPath G).principal plainClip p β (YM.Lattice.pull s 0 U) ≤
      β * energy U - β * (15/32 * p.threshold ^ 2) := fun s => by
    obtain ⟨f', hf'⟩ := (Finite.injective_iff_surjective.1 (Face.injective_send (R := Per n) s 0)) f
    rw [noPath_principal, ← energy_pull U s 0, ← mul_sub]
    refine mul_le_mul_of_nonneg_left ?_ hβ
    have h2 : PathData.clipped plainClip p.threshold (G.chord (faceValue (YM.Lattice.pull s 0 U) f')) + 15/32 * p.threshold ^ 2 ≤
        G.price (faceValue (YM.Lattice.pull s 0 U) f') := clip_large _ ht (by rw [chord_signed, hf']; exact hf)
    have h3 : ∑ g ∈ Finset.univ.erase f', PathData.clipped plainClip p.threshold (G.chord (faceValue (YM.Lattice.pull s 0 U) g)) ≤
        ∑ g ∈ Finset.univ.erase f', G.price (faceValue (YM.Lattice.pull s 0 U) g) := Finset.sum_le_sum fun g _ => clip_le _ ht
    have h4 := Finset.add_sum_erase Finset.univ (fun g => PathData.clipped plainClip p.threshold (G.chord (faceValue (YM.Lattice.pull s 0 U) g)))
      (Finset.mem_univ f')
    have h5 := Finset.add_sum_erase Finset.univ (fun g => G.price (faceValue (YM.Lattice.pull s 0 U) g)) (Finset.mem_univ f')
    unfold energy
    linarith
  unfold PathData.inChannels
  calc _ ≤ (Fintype.card Signed : ℝ)⁻¹ * ∑ _s : Signed, (β * energy U - β * (15/32 * p.threshold ^ 2)) :=
        mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun s _ => h1 s) (by positivity)
    _ = _ := mean_signed _
end

/-- **The Wilson weight has the properties `Dens`.** -/
theorem bare_dens {n : Side} {b σ c Λ e₁ e₂ : ℝ} {p : BudgetPoint} (hb : 0 ≤ b) (hσ : 0 < σ) (hc : 0 ≤ c) (hΛ : 0 ≤ Λ)
    (he₁ : 0 ≤ e₁) (he₂ : Real.exp (-(b * (15/32 * p.threshold ^ 2))) ≤ e₂) :
    Dens (n := n) (bare b) (noPath sheetGroup) plainClip p b σ c Λ 0 e₁ e₂ where
  env := ⟨measurable_bare b, 1, fun U => by
    rw [Real.norm_of_nonneg (bare_pos b U).le]
    exact Real.exp_le_one_iff.2 (by nlinarith [mul_nonneg hb (energy_nonneg U)])⟩
  gauge t U := bare_gauge b U t
  nonneg U := (bare_pos b U).le
  pos := hb
  bounds := noPath_bounds hσ hc hΛ
  near U hU := by
    have e : Real.exp (-(noPath sheetGroup).inChannels plainClip p b U) = bare b U := by
      rw [channels_small hU]; unfold bare; congr 1; ring
    rw [e]
    have h0 := (bare_pos b U).le
    exact ⟨mul_le_of_le_one_left h0 (Real.exp_le_one_iff.2 (by linarith)), le_mul_of_one_le_left h0 (Real.one_le_exp (by linarith))⟩
  far U hU := by
    have h1 := channels_large (G := sheetGroup) hb hU
    have h2 : bare b U ≤ Real.exp (-(noPath sheetGroup).inChannels plainClip p b U) * Real.exp (-(b * (15/32 * p.threshold ^ 2))) := by
      rw [← Real.exp_add]
      refine Real.exp_le_exp.2 ?_
      have h3 : -b * energy U = -(b * energy U) := by ring
      rw [h3]; linarith
    refine h2.trans (mul_le_mul ?_ he₂ (Real.exp_pos _).le (by positivity))
    exact le_mul_of_one_le_left (Real.exp_pos _).le (Real.one_le_exp (by linarith))

end YM.Sheets
#print axioms YM.Sheets.noPath_bounds
#print axioms YM.Sheets.bare_dens
