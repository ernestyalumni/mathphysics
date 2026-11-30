import Mathlib

namespace YMFormal
open Finset
open scoped BigOperators

/-- A closed set of influential neighbors rules out every positive diagonal
reweighting. Only the indicated rows and entries need a positive lower bound. -/
theorem weighted_influence_floor {ι : Type*} [Fintype ι] [DecidableEq ι]
    (s : Finset ι) (hs : s.Nonempty) (neighbors : ι → Finset ι) (degree : ℕ)
    (C : ι → ι → ℝ) (η : ℝ) (hη : 0 ≤ η) (hn : ∀ i j, 0 ≤ C i j)
    (closed : ∀ i ∈ s, neighbors i ⊆ s)
    (count : ∀ i ∈ s, degree ≤ (neighbors i).card)
    (entry : ∀ i ∈ s, ∀ j ∈ neighbors i, η ≤ C i j)
    (w : ι → ℝ) (pos : ∀ i, 0 < w i) :
    ∃ i ∈ s, (degree:ℝ)*η*w i ≤ ∑ j, C i j*w j := by
  obtain ⟨i,hi,hmin⟩ := s.exists_min_image w hs
  refine ⟨i,hi,?_⟩
  calc
    _ ≤ ((neighbors i).card:ℝ)*η*w i := by
      exact mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_right (by exact_mod_cast count i hi) hη) (pos i).le
    _ = ∑ j ∈ neighbors i, η*w i := by simp; ring
    _ ≤ ∑ j ∈ neighbors i, C i j*w j := by
      exact Finset.sum_le_sum fun j hj =>
        mul_le_mul (entry i hi j hj) (hmin j (closed i hi hj)) (pos i).le (hn i j)
    _ ≤ _ := Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _) (by
      intro j _ _; exact mul_nonneg (hn i j) (pos j).le)

/-- The hemisphere bias is nondecreasing as a conditional exponential tilt
grows. An abstract two-sample covariance proof of nonnegative derivative
uses positive weights and an increasing response. -/
theorem monotone_pair_covariance {ι : Type*} [Fintype ι] (p x f : ι → ℝ)
    (hp : ∀ i, 0 ≤ p i) (norm : ∑ i, p i = 1)
    (order : ∀ i j, 0 ≤ (x i-x j)*(f i-f j)) :
    (∑ i, p i*x i)*(∑ j, p j*f j) ≤ ∑ i, p i*(x i*f i) := by
  have each (i j) : 0 ≤ p i*p j*((x i-x j)*(f i-f j)) :=
    mul_nonneg (mul_nonneg (hp i) (hp j)) (order i j)
  have total : 0 ≤ ∑ i, ∑ j, p i*p j*((x i-x j)*(f i-f j)) :=
    Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => each i j
  have rearr (i j) : p i*p j*((x i-x j)*(f i-f j)) =
    p i*(x i*f i)*p j - (p i*x i)*(p j*f j) - (p i*f i)*(p j*x j) + p i*(p j*(x j*f j)) := by ring
  simp_rw [rearr, Finset.sum_add_distrib, Finset.sum_sub_distrib, ←Finset.mul_sum,
    ←Finset.sum_mul] at total
  rw [norm] at total
  nlinarith

end YMFormal
