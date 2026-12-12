import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 3200000

noncomputable section
namespace YMR212

/- In the differential expressions put p = cot θ, s = sin θ.
Then 1 + p² = csc² θ and p * s = cos θ. -/
theorem groundIdentity (l b c r p s : ℝ) (hc : b = (2*l+3)*c) :
    ((l+1)*p - c*r*s)^2 + (-(l+1)*(1+p^2) - c*r*p*s)
      + l*(l+2) + (1/4-c^2)*r^2*s^2 =
    l*(l+1)*(1+p^2) - 1 + r^2*s^2/4 - b*r*p*s := by
  rw [hc]
  ring

theorem partnerIdentity (l c r p s : ℝ) :
    ((l+1)*p - c*r*s)^2 - (-(l+1)*(1+p^2) - c*r*p*s)
      + l*(l+2) =
    (l+1)*(l+2)*(1+p^2) - 1 + (2*c*r)^2*s^2/4 - (2*l+1)/2*(2*c*r)*p*s := by
  ring

theorem tiltRange (l : ℕ) (b : ℝ) (hb : 0 ≤ b) (hu : b ≤ (2*(l:ℝ)+3)/2) :
    0 ≤ b/(2*(l:ℝ)+3) ∧ b/(2*(l:ℝ)+3) ≤ 1/2 ∧
    b = (2*(l:ℝ)+3)*(b/(2*(l:ℝ)+3)) := by
  have hd : 0 < 2*(l:ℝ)+3 := by positivity
  refine ⟨by positivity, (div_le_iff₀ hd).mpr (by linarith), ?_⟩
  field_simp

theorem remainderSign (c r s : ℝ) (hc : 0 ≤ c) (hu : c ≤ 1/2) :
    0 ≤ (1/4-c^2)*r^2*s^2 := by
  have : 0 ≤ 1/4-c^2 := by nlinarith
  positivity

theorem positiveRemainder (c r s : ℝ) (hc : 0 ≤ c) (hu : c < 1/2)
    (hr : 0 < r) (hs : 0 < s) : 0 < (1/4-c^2)*r^2*s^2 := by
  have : 0 < 1/4-c^2 := by nlinarith
  positivity

theorem nextTilt (l : ℕ) :
    0 ≤ (2*(l:ℝ)+1)/2 ∧ (2*(l:ℝ)+1)/2 < (2*((l+1:ℕ):ℝ)+3)/2 := by
  push_cast
  constructor <;> linarith [Nat.cast_nonneg (α := ℝ) l]

/- These are the two comparison premises furnished by min-max and the
single deletion. No spectral or domain argument is assumed of Lean. -/
variable (E : ℕ → ℕ → ℝ → ℝ → ℝ)
variable (ground : ∀ (l : ℕ) (r b : ℝ), 0 ≤ r → 0 ≤ b → b ≤ (2*(l:ℝ)+3)/2 →
  (l:ℝ)*(l+2) ≤ E l 0 r b ∧
  (0 < r → b < (2*(l:ℝ)+3)/2 → (l:ℝ)*(l+2) < E l 0 r b))
variable (deletion : ∀ (l j : ℕ) (r b : ℝ), 0 ≤ r → 0 ≤ b → b ≤ (2*(l:ℝ)+3)/2 →
  E (l+1) j (2*(b/(2*(l:ℝ)+3))*r) ((2*(l:ℝ)+1)/2) ≤ E l (j+1) r b ∧
  (0 < r → b < (2*(l:ℝ)+3)/2 →
  E (l+1) j (2*(b/(2*(l:ℝ)+3))*r) ((2*(l:ℝ)+1)/2) < E l (j+1) r b))

include ground deletion in
theorem radialBound (l j : ℕ) (r b : ℝ) (hr : 0 ≤ r) (hb : 0 ≤ b)
    (hu : b ≤ (2*(l:ℝ)+3)/2) :
    ((l:ℝ)+j)*(l+j+2) ≤ E l j r b ∧
    (0 < r → b < (2*(l:ℝ)+3)/2 → ((l:ℝ)+j)*(l+j+2) < E l j r b) := by
  induction j generalizing l r b with
  | zero => simpa using ground l r b hr hb hu
  | succ j ih =>
    obtain ⟨h1,h2⟩ := nextTilt l
    obtain ⟨h3,h4⟩ := deletion l j r b hr hb hu
    have h5 := (ih (l+1) (2*(b/(2*(l:ℝ)+3))*r) _ (by positivity) h1 h2.le).1
    have he : (l:ℝ) + (↑(j+1:ℕ) : ℝ) = (↑(l+1:ℕ) : ℝ) + j := by
      push_cast
      ring
    rw [he]
    exact ⟨le_trans h5 h3, fun h k => lt_of_le_of_lt h5 (h4 h k)⟩

include ground deletion in
theorem physicalTilt (l j : ℕ) (r : ℝ) (hr : 0 ≤ r) :
    ((l:ℝ)+j)*(l+j+2) ≤ E l j r (3/2) ∧
    (0 < r → 0 < l+j → ((l:ℝ)+j)*(l+j+2) < E l j r (3/2)) := by
  have h := radialBound E ground deletion l j r (3/2) hr (by norm_num)
    (by linarith [Nat.cast_nonneg (α := ℝ) l])
  refine ⟨h.1, ?_⟩
  intro hp hn
  by_cases h0 : l = 0
  · subst l
    cases j with
    | zero => omega
    | succ j =>
      have a := (deletion 0 j r (3/2) hr (by norm_num) (by norm_num)).1
      have d := (radialBound E ground deletion 1 j r (1/2) hr
        (by norm_num) (by norm_num)).2 hp (by norm_num)
      norm_num at a d ⊢
      convert lt_of_lt_of_le d a using 1
      ring
  · have hl : 0 < (l:ℝ) := by exact_mod_cast Nat.pos_of_ne_zero h0
    exact h.2 hp (by linarith)

#print axioms groundIdentity
#print axioms partnerIdentity
#print axioms tiltRange
#print axioms remainderSign
#print axioms positiveRemainder
#print axioms nextTilt
#print axioms radialBound
#print axioms physicalTilt

end YMR212
end
