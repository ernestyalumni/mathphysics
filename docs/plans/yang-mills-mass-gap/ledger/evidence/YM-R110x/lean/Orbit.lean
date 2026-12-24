import Expand
import NearFlat
/-!
# YM-R110x, for Section 6: gauge transformations near a flat field

* `small ι r`: the fields whose coordinates are at most `r`;
* `gV_mulF`, `gE_near`: a gauge transformation with the coordinates `ξ` changes the coordinates `y` of a field near a flat
  field to `y - grd ξ`, up to a quadratic error;  `dst_near`: the effect on the gauge-fixing term;
* `sgnV`: the constant central gauge transformations on the boxes;
* `stab_boxes`: if a field near a flat field is moved to a field near a flat field, the flat fields are the same and the
  transformation is near a constant central one.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open YM (Signed)
open YM.Lattice (Step Walk PlaqAxes square posDir negDir)
open scoped BigOperators

/-- The fields near 1. -/
def small (ι : Type) (r : ℝ) : Set (ι → SU2) := {V | ∀ i, 0 < a0 (V i) ∧ ∀ a, |gn (V i) a| ≤ r}

section
variable {P : Type} {L : Fin 4 → ℕ}

/-- The effect of a gauge transformation on the field relative to the flat field. -/
def gE (s : P → Fin 2 → Bool) (τ : Vx P L → SU2) (E : Fd P L) : Fd P L := fun i =>
  τ i.1 * E i * (flatF s i * (τ (i.1.1, i.1.2 + e i.2))⁻¹ * (flatF s i)⁻¹)

theorem gV_mulF (s : P → Fin 2 → Bool) (τ : Vx P L → SU2) (E : Fd P L) :
    gV τ (mulF E (flatF s)) = mulF (gE s τ E) (flatF s) := by
  funext i
  change τ i.1 * (E i * flatF s i) * (τ (i.1.1, i.1.2 + e i.2))⁻¹ =
    τ i.1 * E i * (flatF s i * (τ (i.1.1, i.1.2 + e i.2))⁻¹ * (flatF s i)⁻¹) * flatF s i
  group

theorem gE_near (s : P → Fin 2 → Bool) {τ : Vx P L → SU2} {E : Fd P L} {r₁ r₂ : ℝ} (hτ : τ ∈ small (Vx P L) r₁)
    (hE : E ∈ small (Lk P L) r₂) (p1 : 0 ≤ r₁) (p2 : 0 ≤ r₂) (hr : r₁ + r₂ ≤ 1/40) (i : Lk P L) : 0 < a0 (gE s τ E i) ∧
      ∀ a, |gn (gE s τ E i) a| ≤ 4 * (r₁ + r₂) ∧
        |gn (gE s τ E i) a - (co E (i, a) - grd (fun q => gn (τ q.1) q.2) (i, a))| ≤ 15 * (r₁ + r₂) ^ 2 := by
  obtain ⟨⟨p, x⟩, j⟩ := i
  have hs := signs_flat (s p) x j
  obtain ⟨u1, u2⟩ := hτ (p, x)
  obtain ⟨v1, v2⟩ := hE ((p, x), j)
  obtain ⟨w1, w2⟩ := hτ (p, x + e j)
  obtain ⟨m1, m2⟩ := gn_mul u1 v1 u2 v2 (by linarith) (by linarith)
  have g1 : ∀ a, gn (flat (s p) (x, j) * (τ (p, x + e j))⁻¹ * (flat (s p) (x, j))⁻¹) a = -(tsgn x j a * gn (τ (p, x + e j)) a) := fun a => by
    rw [hs.gn, gn_inv]; ring
  have n1 : 0 < a0 (flat (s p) (x, j) * (τ (p, x + e j))⁻¹ * (flat (s p) (x, j))⁻¹) := by rw [re_conj, re_inv]; exact w1
  have n2 : ∀ a, |gn (flat (s p) (x, j) * (τ (p, x + e j))⁻¹ * (flat (s p) (x, j))⁻¹) a| ≤ r₁ := fun a => by
    rw [g1, abs_neg, abs_mul, abs_tsgn, one_mul]; exact w2 a
  have b1 : ∀ a, |gn (τ (p, x) * E ((p, x), j)) a| ≤ 2 * (r₁ + r₂) := fun a => by
    have h1 := abs_add_three (gn (τ (p, x) * E ((p, x), j)) a - gn (τ (p, x)) a - gn (E ((p, x), j)) a) (gn (τ (p, x)) a) (gn (E ((p, x), j)) a)
    have e1 : gn (τ (p, x) * E ((p, x), j)) a - gn (τ (p, x)) a - gn (E ((p, x), j)) a + gn (τ (p, x)) a + gn (E ((p, x), j)) a =
      gn (τ (p, x) * E ((p, x), j)) a := by ring
    rw [e1] at h1
    have h2 : 5 * r₁ * r₂ ≤ r₁ + r₂ := by nlinarith
    linarith [m2 a, u2 a, v2 a]
  obtain ⟨o1, o2⟩ := gn_mul m1 n1 b1 n2 (by linarith) (by linarith)
  refine ⟨o1, fun a => ?_⟩
  have e2 : grd (fun q : Vx P L × Fin 3 => gn (τ q.1) q.2) (((p, x), j), a) = tsgn x j a * gn (τ (p, x + e j)) a - gn (τ (p, x)) a := by
    change ds (posDir j) x a * gn (τ (p, x + dv (posDir j))) a - gn (τ (p, x)) a = _
    rfl
  have k1 : |gn (gE s τ E ((p, x), j)) a - (co E (((p, x), j), a) - grd (fun q : Vx P L × Fin 3 => gn (τ q.1) q.2) (((p, x), j), a))| ≤
      15 * (r₁ + r₂) ^ 2 := by
    have h3 := o2 a
    have h4 := m2 a
    rw [g1] at h3
    have e3 : gn (gE s τ E ((p, x), j)) a - (co E (((p, x), j), a) - grd (fun q : Vx P L × Fin 3 => gn (τ q.1) q.2) (((p, x), j), a)) =
        (gn (gE s τ E ((p, x), j)) a - gn (τ (p, x) * E ((p, x), j)) a - -(tsgn x j a * gn (τ (p, x + e j)) a)) +
          (gn (τ (p, x) * E ((p, x), j)) a - gn (τ (p, x)) a - gn (E ((p, x), j)) a) := by
      rw [e2]; unfold co; ring
    rw [e3]
    refine (abs_add_le _ _).trans ((add_le_add h3 h4).trans ?_)
    nlinarith [mul_nonneg p1 p2, sq_nonneg r₁, sq_nonneg r₂]
  refine ⟨?_, k1⟩
  have h5 := o2 a
  have h6 : 5 * (2 * (r₁ + r₂)) * r₁ ≤ r₁ + r₂ := by nlinarith
  have h7 : |gn (gE s τ E ((p, x), j)) a - gn (τ (p, x) * E ((p, x), j)) a -
    gn (flat (s p) (x, j) * (τ (p, x + e j))⁻¹ * (flat (s p) (x, j))⁻¹) a| ≤ 5 * (2 * (r₁ + r₂)) * r₁ := h5
  calc |gn (gE s τ E ((p, x), j)) a| = |(gn (gE s τ E ((p, x), j)) a - gn (τ (p, x) * E ((p, x), j)) a -
        gn (flat (s p) (x, j) * (τ (p, x + e j))⁻¹ * (flat (s p) (x, j))⁻¹) a) + gn (τ (p, x) * E ((p, x), j)) a +
        gn (flat (s p) (x, j) * (τ (p, x + e j))⁻¹ * (flat (s p) (x, j))⁻¹) a| := by congr 1; ring
    _ ≤ _ := (abs_add_three _ _ _).trans (by linarith [b1 a, n2 a])

theorem dst_le {y : Gf P L ℝ} {B : ℝ} (h : ∀ i, |y i| ≤ B) (q) : |dst y q| ≤ 8 * B := by
  rw [dst_apply]
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  have h1 : ∀ j ∈ Finset.univ, |sft (negDir j) (cmp j y) q - cmp j y q| ≤ 2 * B := fun j _ => by
    refine (abs_sub _ _).trans ?_
    have h2 : |sft (negDir j) (cmp j y) q| ≤ B := sft_le (𝕜 := ℝ) (B := B) (negDir j) (v := cmp j y) (fun q => h _) q
    have h3 : |cmp j y q| ≤ B := h _
    linarith
  refine (Finset.sum_le_sum h1).trans (le_of_eq ?_)
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]; push_cast; ring

/-- The gauge-fixing term after a gauge transformation. -/
theorem dst_near [Fintype P] [∀ i, NeZero (L i)] (s : P → Fin 2 → Bool) {τ : Vx P L → SU2} {E : Fd P L} {r₁ r₂ : ℝ} (hτ : τ ∈ small (Vx P L) r₁)
    (hE : E ∈ small (Lk P L) r₂) (p1 : 0 ≤ r₁) (p2 : 0 ≤ r₂) (hr : r₁ + r₂ ≤ 1/40) :
    |sq2 (dst (co (gE s τ E))) - sq2 (dst (co E) - dst (grd fun q => gn (τ q.1) q.2))| ≤
      Fintype.card (Vx P L) * (25200 * (r₁ + r₂) ^ 3) := by
  have h := gE_near s hτ hE p1 p2 hr
  have h1 : ∀ q, |dst (co (gE s τ E)) q| ≤ 32 * (r₁ + r₂) := fun q => by
    have := dst_le (y := co (gE s τ E)) (fun i => ((h i.1).2 i.2).1) q; linarith
  have h2 : ∀ q, |dst (co (gE s τ E)) q - (dst (co E) - dst (grd fun q => gn (τ q.1) q.2)) q| ≤ 120 * (r₁ + r₂) ^ 2 := fun q => by
    have e1 : dst (co (gE s τ E)) q - (dst (co E) - dst (grd fun q => gn (τ q.1) q.2)) q =
        dst (co (gE s τ E) - (co E - grd fun q => gn (τ q.1) q.2)) q := by
      rw [map_sub, map_sub]; rfl
    rw [e1]
    have := dst_le (y := co (gE s τ E) - (co E - grd fun q => gn (τ q.1) q.2)) (fun i => ((h i.1).2 i.2).2) q
    linarith
  have h3 := sq2_near h1 h2
  refine h3.trans ?_
  rw [Fintype.card_prod, Fintype.card_fin]
  push_cast
  have h4 : 0 ≤ r₁ + r₂ := by linarith
  have h5 : 120 * (r₁ + r₂) ^ 2 * (2 * (32 * (r₁ + r₂)) + 120 * (r₁ + r₂) ^ 2) ≤ 8400 * (r₁ + r₂) ^ 3 := by
    have h6 : (r₁ + r₂) ^ 4 ≤ 1/40 * (r₁ + r₂) ^ 3 := by nlinarith [pow_nonneg h4 3]
    nlinarith [pow_nonneg h4 3]
  have h7 : (0:ℝ) ≤ Fintype.card (P × Box L) := Nat.cast_nonneg _
  nlinarith

/-! ### Constant central transformations -/

/-- A sign for each box. -/
def sgnV (σ : P → Bool) : Vx P L → SU2 := fun y => if σ y.1 then mone else 1

theorem sgn_comm (σ : P → Bool) (y : Vx P L) (u : SU2) : sgnV σ y * u = u * sgnV σ y := by
  unfold sgnV; split_ifs
  · exact mone_comm u
  · rw [one_mul, mul_one]
theorem sgn_sq (σ : P → Bool) (y : Vx P L) : sgnV σ y * sgnV σ y = 1 := by
  unfold sgnV; split_ifs
  · exact mone_sq
  · rw [one_mul]

theorem gV_sgn (σ : P → Bool) (τ : Vx P L → SU2) (V : Fd P L) : gV (sgnV σ * τ) V = gV τ V := by
  funext ⟨⟨p, x⟩, j⟩
  change sgnV σ (p, x) * τ (p, x) * V ((p, x), j) * (sgnV σ (p, x + e j) * τ (p, x + e j))⁻¹ =
    τ (p, x) * V ((p, x), j) * (τ (p, x + e j))⁻¹
  have h : sgnV σ (p, x + e j) = sgnV (L := L) σ (p, x) := rfl
  have h2 : (sgnV σ (p, x))⁻¹ = sgnV (L := L) σ (p, x) := inv_eq_of_mul_eq_one_right (sgn_sq σ _)
  rw [h, mul_inv_rev, h2, ← sgn_comm, ← mul_assoc]
  have h3 : sgnV σ (p, x) * τ (p, x) * V ((p, x), j) * sgnV σ (p, x) = τ (p, x) * V ((p, x), j) := by
    rw [← sgn_comm]
    simp only [← mul_assoc]
    rw [sgn_sq, one_mul]
  rw [h3]

/-- The regions of different signs are disjoint. -/
theorem sgn_disj [∀ i, NeZero (L i)] {σ σ' : P → Bool} {τ : Vx P L → SU2} (h : ∀ y, 0 < a0 (sgnV σ y * τ y))
    (h' : ∀ y, 0 < a0 (sgnV σ' y * τ y)) : σ = σ' := by
  funext p
  have h1 := h (p, 0)
  have h2 := h' (p, 0)
  unfold sgnV at h1 h2
  simp only at h1 h2
  by_contra hn
  cases h3 : σ p <;> cases h4 : σ' p <;> rw [h3] at h1 <;> rw [h4] at h2 <;>
    simp only [if_true, if_false, Bool.false_eq_true, one_mul, re_mone_mul] at h1 h2
  · exact hn (by rw [h3, h4])
  · linarith
  · linarith
  · exact hn (by rw [h3, h4])

/-! ### Fields that are moved from a flat field to a flat field -/

theorem sqrt_price {u : SU2} {r : ℝ} (r0 : 0 ≤ r) (h0 : 0 < a0 u) (h : ∀ a, |gn u a| ≤ r) : √(1 - a0 u) ≤ 5/4 * r := by
  refine Real.sqrt_le_iff.2 ⟨by positivity, (price_small h0 h).trans ?_⟩
  nlinarith [sq_nonneg r]

/-- The stabilizer of a flat field, for fields near it. -/
theorem stab_boxes {Cn : ℝ} {k : ℕ} (hS : ∀ (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) →
      ∀ (t : Box L → SU2) (s s' : Fin 2 → Bool) (δ : ℝ), 0 ≤ δ →
        (∀ x i, 1 - a0 (t x * flat s (x, i) * (t (x + e i))⁻¹ * (flat s' (x, i))⁻¹) ≤ δ ^ 2) → Cn * Λ ^ k * δ ≤ 1 →
          s = s' ∧ ((∀ x, 1 - a0 (t x) ≤ (Cn * Λ ^ k * δ) ^ 2) ∨ ∀ x, 1 - a0 (mone * t x) ≤ (Cn * Λ ^ k * δ) ^ 2))
    [∀ i, NeZero (L i)] {Λ : ℕ} (hΛ : ∀ i, L i ≤ Λ) {s s' : P → Fin 2 → Bool} {τ : Vx P L → SU2} {E E' : Fd P L} {r : ℝ} (r0 : 0 ≤ r)
    (hCn : 0 ≤ Cn) (hr : Cn * Λ ^ k * (5/2 * r) ≤ 1/2) (hE : E ∈ small (Lk P L) r) (hE' : E' ∈ small (Lk P L) r)
    (h : gV τ (mulF E (flatF s)) = mulF E' (flatF s')) :
    s = s' ∧ ∃ σ : P → Bool, sgnV σ * τ ∈ small (Vx P L) (2 * (Cn * Λ ^ k * (5/2 * r))) := by
  have key : ∀ p, s p = s' p ∧ ((∀ x, 1 - a0 (τ (p, x)) ≤ (Cn * Λ ^ k * (5/2 * r)) ^ 2) ∨
      ∀ x, 1 - a0 (mone * τ (p, x)) ≤ (Cn * Λ ^ k * (5/2 * r)) ^ 2) := by
    intro p
    refine hS L Λ hΛ (fun x => τ (p, x)) (s p) (s' p) (5/2 * r) (by positivity) (fun x i => ?_) (hr.trans (by norm_num))
    have h1 : τ (p, x) * (E ((p, x), i) * flat (s p) (x, i)) * (τ (p, x + e i))⁻¹ = E' ((p, x), i) * flat (s' p) (x, i) :=
      congrFun h ((p, x), i)
    have h2 : τ (p, x) * flat (s p) (x, i) * (τ (p, x + e i))⁻¹ * (flat (s' p) (x, i))⁻¹ =
        (τ (p, x) * (E ((p, x), i))⁻¹ * (τ (p, x))⁻¹) * E' ((p, x), i) := by
      have h3 : E' ((p, x), i) = τ (p, x) * (E ((p, x), i) * flat (s p) (x, i)) * (τ (p, x + e i))⁻¹ * (flat (s' p) (x, i))⁻¹ := by
        rw [h1]; group
      rw [h3]; group
    rw [h2]
    have h4 := sqrt_one_sub_a0_mul (τ (p, x) * (E ((p, x), i))⁻¹ * (τ (p, x))⁻¹) (E' ((p, x), i))
    rw [re_conj, re_inv] at h4
    have h5 := sqrt_price r0 (hE ((p, x), i)).1 (hE ((p, x), i)).2
    have h6 := sqrt_price r0 (hE' ((p, x), i)).1 (hE' ((p, x), i)).2
    have h7 : 0 ≤ 1 - a0 ((τ (p, x) * (E ((p, x), i))⁻¹ * (τ (p, x))⁻¹) * E' ((p, x), i)) :=
      sub_nonneg.2 (abs_le.1 (abs_re_le _)).2
    rw [← Real.sqrt_le_sqrt_iff (by positivity), Real.sqrt_sq (by positivity)]
    linarith
  refine ⟨funext fun p => (key p).1, ?_⟩
  have D0 : 0 ≤ Cn * Λ ^ k * (5/2 * r) := by positivity
  obtain ⟨σ, m1, m2⟩ : ∃ σ : P → Bool, (∀ p, σ p = false → ∀ x, 1 - a0 (τ (p, x)) ≤ (Cn * Λ ^ k * (5/2 * r)) ^ 2) ∧
      ∀ p, σ p = true → ∀ x, 1 - a0 (mone * τ (p, x)) ≤ (Cn * Λ ^ k * (5/2 * r)) ^ 2 := by
    classical
    refine ⟨fun p => decide (¬ ∀ x, 1 - a0 (τ (p, x)) ≤ (Cn * Λ ^ k * (5/2 * r)) ^ 2), fun p hp => ?_, fun p hp => ?_⟩
    · exact not_not.1 (of_decide_eq_false hp)
    · exact (key p).2.resolve_left (of_decide_eq_true hp)
  refine ⟨σ, fun ⟨p, x⟩ => ?_⟩
  change 0 < a0 (sgnV σ (p, x) * τ (p, x)) ∧ ∀ a, |gn (sgnV σ (p, x) * τ (p, x)) a| ≤ _
  cases h1 : σ p
  · have e1 : sgnV (L := L) σ (p, x) = 1 := by unfold sgnV; simp only [h1, Bool.false_eq_true, if_false]
    rw [e1, one_mul]
    exact gn_small D0 hr (m1 p h1 x)
  · have e1 : sgnV (L := L) σ (p, x) = mone := by unfold sgnV; simp only [h1, if_true]
    rw [e1]
    exact gn_small D0 hr (m2 p h1 x)
end
end YMR110x
#print axioms YMR110x.dst_near
#print axioms YMR110x.gV_sgn
#print axioms YMR110x.sgn_disj
#print axioms YMR110x.stab_boxes
example : ∃ (Cn : ℝ) (k : ℕ), 0 < Cn ∧ ∀ (P : Type) (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (Λ : ℕ), (∀ i, L i ≤ Λ) →
    ∀ (s s' : P → Fin 2 → Bool) (τ : YMR110x.Vx P L → YMR110x.SU2) (E E' : YMR110x.Fd P L) (r : ℝ), 0 ≤ r → Cn * Λ ^ k * (5/2 * r) ≤ 1/2 →
      E ∈ YMR110x.small _ r → E' ∈ YMR110x.small _ r → YMR110x.gV τ (YMR110x.mulF E (YMR110x.flatF s)) = YMR110x.mulF E' (YMR110x.flatF s') → s = s' := by
  obtain ⟨Cn, k, h0, h⟩ := YMR110x.stabilizer
  exact ⟨Cn, k, h0, fun P L _ Λ hΛ s s' τ E E' r r0 hr hE hE' he => (YMR110x.stab_boxes h hΛ r0 h0.le hr hE hE' he).1⟩
