import Mathlib

namespace YMFormal
open scoped BigOperators

/-- Absolute errors add when multiplying moments of observables bounded by one. -/
theorem bounded_product_difference {ι : Type*} [DecidableEq ι] (s : Finset ι) (f g : ι → ℝ)
    (hf : ∀ i ∈ s, |f i| ≤ 1) (hg : ∀ i ∈ s, |g i| ≤ 1) :
    |(∏ i ∈ s, f i) - (∏ i ∈ s, g i)| ≤ ∑ i ∈ s, |f i - g i| := by
  have hprod : ∀ t : Finset ι, (∀ i ∈ t, |g i| ≤ 1) → |∏ i ∈ t, g i| ≤ 1 := by
    intro t
    induction t using Finset.induction_on with
    | empty =>
      intro _
      simp
    | @insert a t ha ih =>
      intro ht
      rw [Finset.prod_insert ha, abs_mul]
      simpa only [one_mul] using
        mul_le_mul (ht a (Finset.mem_insert_self a t))
          (ih (fun i hi => ht i (Finset.mem_insert_of_mem hi)))
          (abs_nonneg _) zero_le_one
  revert hf hg
  induction s using Finset.induction_on with
  | empty =>
    intro _ _
    simp
  | @insert a s ha ih =>
    intro hf hg
    simp only [Finset.prod_insert ha, Finset.sum_insert ha]
    have hfa : |f a| ≤ 1 := hf a (Finset.mem_insert_self a s)
    have hfs : ∀ i ∈ s, |f i| ≤ 1 := fun i hi => hf i (Finset.mem_insert_of_mem hi)
    have hgs : ∀ i ∈ s, |g i| ≤ 1 := fun i hi => hg i (Finset.mem_insert_of_mem hi)
    calc
      |f a * (∏ i ∈ s, f i) - g a * (∏ i ∈ s, g i)|
          = |f a * ((∏ i ∈ s, f i) - (∏ i ∈ s, g i)) + (f a - g a) * (∏ i ∈ s, g i)| := by
            congr 1; ring
      _ ≤ |f a * ((∏ i ∈ s, f i) - (∏ i ∈ s, g i))| + |(f a - g a) * (∏ i ∈ s, g i)| :=
        abs_add_le _ _
      _ = |f a| * |(∏ i ∈ s, f i) - (∏ i ∈ s, g i)| + |f a - g a| * |∏ i ∈ s, g i| := by
        rw [abs_mul, abs_mul]
      _ ≤ 1 * (∑ i ∈ s, |f i - g i|) + |f a - g a| * 1 :=
        add_le_add
          (mul_le_mul hfa (ih hfs hgs) (abs_nonneg _) zero_le_one)
          (mul_le_mul_of_nonneg_left (hprod s hgs) (abs_nonneg _))
      _ = |f a - g a| + ∑ i ∈ s, |f i - g i| := by ring

end YMFormal
