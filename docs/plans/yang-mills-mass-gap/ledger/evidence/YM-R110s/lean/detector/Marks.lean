import ExchangeWin
import PairColor
/-!
# YM-R110sd, Section 4: marks that are not constant along the line

If two neighboring links of the line carry the sign in different copies, the plaquette between them has the sign `-1` in both copies.
Then it is not possible that this plaquette is small in the field and in the marked field.

* `face_mark`: the plaquette between two marked links;  `far`: the two chords cannot both be small;
* **`const_of_chain`**: `Const` for a line whose links are connected by such plaquettes (`Chain`).
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YMR110sd
open YM YM.RG YM.Lattice YM.Wilson YM.Pairs MeasureTheory Set Function
open YM.Sheets (Q cen cen_zero cen_add cen_comm cen_sq a0_cen sg sg_one sg_zero)
open YM.Flats (std)
open YMR110x (a0)
open scoped BigOperators Classical

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {n : Side}

theorem std_s (A : C → ZMod 2) (e : Edge (Site n)) : (std n (pat A) e).s = 0 := by
  unfold std; split_ifs
  · exact pat_s A _
  · rfl

/-- The signs commute with the links of a field without translations of the copies. -/
theorem sk_comm (k : C) {g : (pairGroup C).El} (hg : (comp C g).s = 0) : g * Phi (sk k) 1 = Phi (sk k) 1 * g := by
  obtain ⟨y, w, rfl⟩ := Phi_surj g
  rw [comp_Phi] at hg
  rw [Phi_mul_one, Phi_one_mul, hg]
  congr 1
  funext c
  rw [sub_zero]
  exact (cen_comm _ _).symm

theorem sk_sq (k : C) : Phi (sk k) 1 * Phi (sk k) 1 = (1 : (pairGroup C).El) := by
  rw [Phi_one_mul, ← Phi_one]
  congr 1
  funext c
  exact cen_sq _

theorem face_eq (U : Config (pairGroup C) n) (x : Site n) (j : Axis) (hj : (0:Axis) < j) :
    faceValue U (x, ⟨(0, j), hj⟩) = U (x, 0) * U (x + step 0, j) * (U (x, j) * U (x + step j, 0))⁻¹ := by
  change travel U x (square 0 j) = _
  simp only [square, travel, Step.pos_read, Step.neg_read, Step.vec_pos, Step.vec_neg, mul_one, mul_inv_rev]
  have e1 : x + step 0 + step j + -step 0 = x + step j := by abel
  have e3 : x + step 0 + step j - step 0 = x + step j := by abel
  have e4 : x + step j - step j = x := by abel
  simp only [e1, e3, e4, mul_assoc]

/-- The plaquette between two marked links. -/
theorem face_mark {U V : Config (pairGroup C) n} (hU : ∀ e, (comp C (U e)).s = 0) {x : Site n} {j : Axis} (hj : (0:Axis) < j) {k k' : C}
    (h1 : V (x, 0) = Phi (sk k) 1 * U (x, 0)) (h2 : V (x + step j, 0) = Phi (sk k') 1 * U (x + step j, 0))
    (h3 : V (x + step 0, j) = U (x + step 0, j)) (h4 : V (x, j) = U (x, j)) :
    faceValue V (x, ⟨(0, j), hj⟩) = Phi (sk k) 1 * (Phi (sk k') 1 * faceValue U (x, ⟨(0, j), hj⟩)) := by
  have a1 : (Phi (sk k') 1 : (pairGroup C).El)⁻¹ = Phi (sk k') 1 := inv_eq_of_mul_eq_one_right (sk_sq k')
  have s0 : ∀ g h : (pairGroup C).El, (comp C g).s = 0 → (comp C h).s = 0 → (comp C (g * h)).s = 0 := fun g h h1 h2 => by
    rw [map_mul, mul_s, h1, h2, add_zero]
  have si : ∀ g : (pairGroup C).El, (comp C g).s = 0 → (comp C g⁻¹).s = 0 := fun g h1 => by
    rw [map_inv]; change -(comp C g).s = 0; rw [h1, neg_zero]
  have a2 := sk_comm k' (g := U (x, 0) * U (x + step 0, j) * (U (x + step j, 0))⁻¹) (s0 _ _ (s0 _ _ (hU _) (hU _)) (si _ (hU _)))
  rw [face_eq, face_eq, h1, h2, h3, h4]
  simp only [mul_inv_rev, a1]
  calc Phi (sk k) 1 * U (x, 0) * U (x + step 0, j) * ((U (x + step j, 0))⁻¹ * Phi (sk k') 1 * (U (x, j))⁻¹)
      = Phi (sk k) 1 * ((U (x, 0) * U (x + step 0, j) * (U (x + step j, 0))⁻¹) * Phi (sk k') 1) * (U (x, j))⁻¹ := by simp only [mul_assoc]
    _ = _ := by rw [a2]; simp only [mul_assoc]

theorem sk_same (k : C) : sk k k = cen 1 := by unfold sk dk; rw [if_pos rfl]
theorem sk_other {k c : C} (h : c ≠ k) : sk k c = 1 := by unfold sk dk; rw [if_neg h, cen_zero]

/-- A small element of the group lies in the identity component, and every copy is near 1. -/
theorem small_copies {g : (pairGroup C).El} {t : ℝ} (ht : t ^ 2 < 2) (h : (pairGroup C).chord g ≤ t) :
    ∃ w, g = Phi w 1 ∧ ∀ c, 1 - a0 (w c) ≤ Fintype.card C * t ^ 2 / 2 := by
  have h1 : (pairGroup C).chord g ^ 2 ≤ t ^ 2 := pow_le_pow_left₀ ((pairGroup C).chord_nonneg g) h 2
  rw [(pairGroup C).chord_price] at h1
  obtain ⟨y, w, rfl⟩ := Phi_surj g
  rw [price_Phi] at h1
  by_cases hy : y = 1
  · subst hy
    refine ⟨w, rfl, fun c => ?_⟩
    rw [if_pos rfl] at h1
    have hK : (0:ℝ) < Fintype.card C := by exact_mod_cast Fintype.card_pos
    have h2 : 1 - a0 (w c) ≤ ∑ c, (1 - a0 (w c)) :=
      Finset.single_le_sum (f := fun c => 1 - a0 (w c)) (fun c _ => by linarith [(abs_le.1 (YMR110x.abs_re_le (w c))).2]) (Finset.mem_univ c)
    have h3 : (∑ c, (1 - a0 (w c))) ≤ t ^ 2 / 2 * Fintype.card C := by
      rw [← div_le_iff₀ hK]; linarith
    linarith
  · rw [if_neg hy] at h1; linarith

/-- Signs in two different copies cannot be seen by nobody. -/
theorem far {g : (pairGroup C).El} {k k' : C} (hk : k ≠ k') {t ts : ℝ} (hc : Fintype.card C * (t ^ 2 + ts ^ 2) < 4)
    (h1 : (pairGroup C).chord g ≤ t) (h2 : (pairGroup C).chord (Phi (sk k) 1 * (Phi (sk k') 1 * g)) ≤ ts) : False := by
  have hne : Nontrivial C := ⟨k, k', hk⟩
  have hK : (2:ℝ) ≤ Fintype.card C := by exact_mod_cast Fintype.one_lt_card (α := C)
  have b1 : t ^ 2 < 2 := by nlinarith [sq_nonneg t, sq_nonneg ts]
  have b2 : ts ^ 2 < 2 := by nlinarith [sq_nonneg t, sq_nonneg ts]
  obtain ⟨w, rfl, hw⟩ := small_copies b1 h1
  obtain ⟨w', hw1, hw2⟩ := small_copies b2 h2
  rw [Phi_one_mul, Phi_one_mul] at hw1
  have h3 := congrFun (Phi_inj hw1).2 k
  change sk k k * (sk k' k * w k) = w' k at h3
  rw [sk_same, sk_other hk, one_mul] at h3
  have h4 := hw k
  have h5 := hw2 k
  rw [← h3, a0_cen, sg_one] at h5
  linarith

variable {X Y : Set (Site n)} {Γ : Finset (Edge (Site n))} {t ts : ℝ} {E : Config (pairGroup C) n → ℝ}

/-- The links of `Γ` have the direction 0, their ends are outside `Y`, and every function on `Γ` that has equal values on neighboring links is
constant. -/
structure Chain (X Y : Set (Site n)) (Γ : Finset (Edge (Site n))) : Prop where
  dir : ∀ e ∈ Γ, e.2 = 0
  inX : ∀ e ∈ Γ, inL X e
  out : ∀ e ∈ Γ, e.1 ∉ Y ∧ e.1 + step e.2 ∉ Y
  conn : ∀ (F : Γ → C), (∀ (x : Site n) (j : Axis), 0 < j → ∀ (h : (x, 0) ∈ Γ) (h' : (x + step j, 0) ∈ Γ), F ⟨_, h⟩ = F ⟨_, h'⟩) → ∃ k, F = fun _ => k

theorem touched_side {x : Site n} {j : Axis} (hj : (0:Axis) < j) (h : inL X (x, 0)) (h' : inL X (x + step j, 0)) :
    (touched ((x, ⟨(0, j), hj⟩) : Face (Per n)) : Set (Site n)) ⊆ X := by
  intro y hy
  have hy' : y ∈ visits x (square 0 j) := List.mem_toFinset.1 hy
  simp only [square, visits, Step.vec_pos, Step.vec_neg, List.mem_cons, List.not_mem_nil, or_false] at hy'
  obtain ⟨a, b⟩ := h
  obtain ⟨a', b'⟩ := h'
  change x ∈ X at a
  change x + step 0 ∈ X at b
  change x + step j ∈ X at a'
  change x + step j + step 0 ∈ X at b'
  rcases hy' with rfl | rfl | rfl | rfl | rfl
  · exact a
  · exact b
  · rwa [show x + step 0 + step j = x + step j + step 0 by abel]
  · rwa [show x + step 0 + step j + -step 0 = x + step j by abel]
  · rwa [show x + step 0 + step j + -step 0 + -step j = x by abel]

/-- **Marks that are not constant do not contribute.** -/
theorem const_of_chain (h : Chain (C := C) X Y Γ) (hc : Fintype.card C * (t ^ 2 + ts ^ 2) < 4) :
    Const (C := C) t ts X Y Γ E := by
  intro B u s hs hk
  have key : ∀ v, wt ts X E (move Y v (mark Γ s (Conf (std n (pat B)) u))) = 0 := by
    intro v
    by_contra hne
    have hsm : small ts X (move Y v (mark Γ s (Conf (std n (pat B)) u))) := by
      by_contra h1
      exact hne (by unfold wt ind; rw [if_neg h1, zero_mul])
    obtain ⟨k, hk'⟩ := h.conn s fun x j hj a a' => by
      by_contra hss
      have hU : ∀ e, (comp C (Conf (std n (pat B)) u e)).s = 0 := fun e => by unfold Conf; rw [comp_Phi]; exact std_s B e
      have oa := h.out _ a
      have oa' := h.out _ a'
      change x ∉ Y ∧ x + step 0 ∉ Y at oa
      change x + step j ∉ Y ∧ x + step j + step 0 ∉ Y at oa'
      have m : ∀ (e : Edge (Site n)), e.1 ∉ Y → move Y v (mark Γ s (Conf (std n (pat B)) u)) e = mark Γ s (Conf (std n (pat B)) u) e :=
        fun e he => if_neg fun hh => he hh.1
      have j0 : j ≠ 0 := fun h0 => absurd hj (by rw [h0]; exact lt_irrefl _)
      have m1 : ∀ (e : Edge (Site n)), e.2 ≠ 0 → mark Γ s (Conf (std n (pat B)) u) e = Conf (std n (pat B)) u e :=
        fun e he => dif_neg fun hh => he (h.dir e hh)
      have hf := face_mark (V := move Y v (mark Γ s (Conf (std n (pat B)) u))) hU hj (k := s ⟨_, a⟩) (k' := s ⟨_, a'⟩)
        ((m _ oa.1).trans (dif_pos a)) ((m _ oa'.1).trans (dif_pos a')) ((m _ oa.2).trans (m1 _ j0)) ((m _ oa.1).trans (m1 _ j0))
      have ht := touched_side hj (h.inX _ a) (h.inX _ a')
      have q1 := hs _ ht
      have q2 := hsm _ ht
      rw [hf] at q2
      exact far hss hc q1 q2
    exact hk k hk'
  unfold zz
  simp only [key, integral_zero]
end YMR110sd
#print axioms YMR110sd.const_of_chain
