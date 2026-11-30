import Mathlib

namespace YMFormal
open scoped BigOperators

/-- Oppositely ordered observables have strictly negative covariance when a pair
with positive joint weight witnesses strict opposition. -/
theorem strict_opposite_covariance {ι : Type*} [Fintype ι] (p f g : ι → ℝ)
    (hn : ∀ i, 0 < p i) (hm : ∑ i, p i = 1)
    (hop : ∀ i j, (f i-f j)*(g i-g j) ≤ 0)
    (hs : ∃ i j, (f i-f j)*(g i-g j) < 0) :
    (∑ i, p i*f i*g i) < (∑ i, p i*f i)*(∑ j, p j*g j) := by
  classical
  obtain ⟨i, j, hij⟩ := hs
  have hnon (a b : ι) :
      p a * p b * ((f a - f b) * (g a - g b)) ≤ 0 :=
    mul_nonpos_of_nonneg_of_nonpos
      (mul_nonneg (hn a).le (hn b).le) (hop a b)
  have hD :
      (∑ a, ∑ b, p a * p b * ((f a - f b) * (g a - g b))) < 0 := by
    apply Finset.sum_neg'
    · intro a ha
      exact Finset.sum_nonpos fun b _ => hnon a b
    · refine ⟨i, Finset.mem_univ _, ?_⟩
      apply Finset.sum_neg'
      · intro b hb
        exact hnon i b
      · exact ⟨j, Finset.mem_univ _,
          mul_neg_of_pos_of_neg (mul_pos (hn i) (hn j)) hij⟩
  have hid :
      (∑ a, ∑ b, p a * p b * ((f a - f b) * (g a - g b))) =
        2 * ((∑ a, p a * f a * g a) -
          (∑ a, p a * f a) * (∑ b, p b * g b)) := by
    have e (a b : ι) :
        p a * p b * ((f a - f b) * (g a - g b)) =
          (p a * f a * g a) * p b - (p a * f a) * (p b * g b) -
            (p a * g a) * (p b * f b) + (p b * f b * g b) * p a := by
      ring
    simp_rw [e]
    simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib,
      ← Finset.mul_sum, ← Finset.sum_mul, hm, mul_one]
    ring
  nlinarith

end YMFormal
