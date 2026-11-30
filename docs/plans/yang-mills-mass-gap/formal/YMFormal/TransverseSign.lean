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

/-- One pair bounds twice the finite covariance deficit, also for unnormalized weights. -/
theorem finite_covariance_witness {ι : Type*} [DecidableEq ι] (p f g : ι → ℝ) (s : Finset ι) (a b : ι)
    (ha : a ∈ s) (hb : b ∈ s)
    (h : ∀ i ∈ s, ∀ j ∈ s, 0 ≤ p i*p j*((f i-f j)*(g j-g i))) :
    p a*p b*((f a-f b)*(g b-g a)) ≤
      2*((∑ i ∈ s, p i*f i)*(∑ j ∈ s, p j*g j)-
         (∑ i ∈ s, p i)*(∑ j ∈ s, p j*f j*g j)) := by
  calc
    p a * p b * ((f a - f b) * (g b - g a))
        ≤ ∑ j ∈ s, p a * p j * ((f a - f j) * (g j - g a)) :=
          Finset.single_le_sum (fun j hj => h a ha j hj) hb
    _ ≤ ∑ i ∈ s, ∑ j ∈ s, p i * p j * ((f i - f j) * (g j - g i)) :=
          Finset.single_le_sum (fun i hi => Finset.sum_nonneg fun j hj => h i hi j hj) ha
    _ = 2 * ((∑ i ∈ s, p i * f i) * (∑ j ∈ s, p j * g j) -
          (∑ i ∈ s, p i) * (∑ j ∈ s, p j * f j * g j)) := by
          have h4 :
              2 * ((∑ i ∈ s, p i * f i) * (∑ j ∈ s, p j * g j) -
                (∑ i ∈ s, p i) * (∑ j ∈ s, p j * f j * g j)) =
              (∑ i ∈ s, p i * f i) * (∑ j ∈ s, p j * g j) +
                (∑ i ∈ s, p i * g i) * (∑ j ∈ s, p j * f j) -
                (∑ i ∈ s, p i) * (∑ j ∈ s, p j * f j * g j) -
                (∑ i ∈ s, p i * f i * g i) * (∑ j ∈ s, p j) := by
            ring
          rw [h4]
          simp_rw [Finset.sum_mul, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
          refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
          ring

/-- A fixed positive deficit on all finite truncations survives the countable limit. -/
theorem countable_covariance_margin (p f g : ℕ → ℝ) (t : ℝ) (ht : 0 < t)
    (hp : Summable p) (hf : Summable (fun i => p i*f i))
    (hg : Summable (fun i => p i*g i)) (hfg : Summable (fun i => p i*f i*g i))
    (hn : ∑' i, p i = 1)
    (hb : ∀ n : ℕ, 2 ≤ n → t ≤
      (∑ i ∈ Finset.range n, p i*f i)*(∑ i ∈ Finset.range n, p i*g i)-
      (∑ i ∈ Finset.range n, p i)*(∑ i ∈ Finset.range n, p i*f i*g i)) :
    (∑' i, p i*f i*g i) < (∑' i, p i*f i)*(∑' i, p i*g i) := by
  have hlim := (hf.hasSum.tendsto_sum_nat.mul hg.hasSum.tendsto_sum_nat).sub
    (hp.hasSum.tendsto_sum_nat.mul hfg.hasSum.tendsto_sum_nat)
  have hle : t ≤ (∑' i, p i*f i)*(∑' i, p i*g i) -
      (∑' i, p i)*(∑' i, p i*f i*g i) := by
    apply ge_of_tendsto hlim
    filter_upwards [Filter.eventually_ge_atTop 2] with n hn2
    exact hb n hn2
  rw [hn] at hle
  linarith

/-- A single strict pair suffices for the countable covariance sign. The two
indices are the trivial and fundamental labels in the Wilson character sum. -/
theorem strict_countable_opposite_covariance (p f g : ℕ → ℝ)
    (hp : Summable p) (hf : Summable (fun i => p i * f i))
    (hg : Summable (fun i => p i * g i))
    (hfg : Summable (fun i => p i * f i * g i)) (hn : ∑' i, p i = 1)
    (h : ∀ i j, 0 ≤ p i * p j * ((f i - f j) * (g j - g i)))
    (hw : 0 < p 0 * p 1 * ((f 0 - f 1) * (g 1 - g 0))) :
    (∑' i, p i * f i * g i) < (∑' i, p i * f i) * (∑' i, p i * g i) := by
  apply countable_covariance_margin p f g _ (half_pos hw) hp hf hg hfg hn
  intro n hn2
  have h0 : 0 ∈ Finset.range n := Finset.mem_range.mpr (by omega)
  have h1 : 1 ∈ Finset.range n := Finset.mem_range.mpr (by omega)
  have hfinite := finite_covariance_witness p f g (Finset.range n) 0 1 h0 h1
    (fun i _ j _ => h i j)
  linarith

end YMFormal
