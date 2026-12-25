import PiLimitPage
import FirstLevel
import LimitFinal
/-!
# YM-R110xo: the lowest mass from both sides also holds in the limit of zero spacing

`massLimit_of : TheoremMass K p a b → TheoremMassLimit K p a b` and `piLimit_of : TheoremPi → TheoremPiLimit`.  The hypothesis is the theorem
of YM-R110xu; the limit comes from `limit_of_boxes`, and its first level from `first_level`.
-/
set_option autoImplicit false
namespace OnePage
open Filter Topology

theorem massLimit_of {K p : ℕ} {a b : ℝ} (h : TheoremMass K p a b) : TheoremMassLimit K p a b := by
  obtain ⟨C, k, H⟩ := h
  refine ⟨C, k, fun β₀ => ?_⟩
  obtain ⟨b₀, P, d, β, h1, h2, h3, h4, h5, h6, h7, h8, h9⟩ := H (max β₀ 0)
  have hb : 0 ≤ b₀ := (le_max_right _ _).trans h1
  have hP : P ≠ 0 := by
    rintro rfl
    have := sq_nonneg (Real.log b₀)
    push_cast at h2
    linarith
  have hd : ∀ N, 1 ≤ d N := fun N => (Nat.one_le_pow N 3 (by norm_num)).trans (h5 N)
  have hl : ∀ N, P * d N ≠ 0 := fun N => Nat.mul_ne_zero hP (by have := hd N; omega)
  have hβ : ∀ N, 0 ≤ β N := fun N => by
    refine le_trans ?_ (h7 N)
    have := Real.log_nonneg (show (1:ℝ) ≤ d N by exact_mod_cast hd N)
    positivity
  obtain ⟨φ, hφ, hlim⟩ := limit_of_boxes (l := fun N => P * d N) (β := β) sortedExists hl hβ fun N => (h9 N).1
  refine ⟨b₀, P, d, β, (le_max_left _ _).trans h1, h2, h3, h4, h5, h6, h7, h8, h9, φ, hφ, hlim, fun ε hε r hr => ?_⟩
  have hex := fun n => ((h9 (φ n)).2 ε hε).1
  choose ι lam top hread using hex
  have hm := fun n => ((h9 (φ n)).2 ε hε).2 (ι n) (lam n) (top n) (hread n)
  exact first_level (fun n => hl (φ n)) hr hread (fun n => (hm n).1) fun n => (hm n).2

theorem piLimit_of (h : TheoremPi) : TheoremPiLimit := fun p hp η hη => by
  obtain ⟨K, hK, h'⟩ := h p hp η hη
  exact ⟨K, hK, massLimit_of h'⟩

end OnePage
#print axioms OnePage.massLimit_of
#print axioms OnePage.piLimit_of
