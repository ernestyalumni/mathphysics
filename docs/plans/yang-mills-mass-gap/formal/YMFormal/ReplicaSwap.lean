import Mathlib

namespace YMFormal

/-- The squared Hellinger discrepancy for a pair and its exchanged endpoints. -/
noncomputable def swapDiscrepancy (x y : ℝ) : ℝ := (x - y)^2 / (x^2 + y^2)

theorem swapDiscrepancy_mem_unit {x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    0 ≤ swapDiscrepancy x y ∧ swapDiscrepancy x y ≤ 1 := by
  unfold swapDiscrepancy
  constructor
  · positivity
  · rw [div_le_one (by positivity)]
    nlinarith [mul_pos hx hy]

/-- A finite involution converts the overlap deficit into the mean of a bounded statistic.
The weight of observation i is proportional to a(i)^2. -/
theorem swapDiscrepancy_sum {ι : Type*} [Fintype ι] (σ : ι ≃ ι)
    (hinv : ∀ i, σ (σ i) = i) (a : ι → ℝ) (h : ∀ i, 0 < a i) :
    ∑ i, a i ^ 2 * swapDiscrepancy (a i) (a (σ i)) =
      (∑ i, a i ^ 2) - ∑ i, a i * a (σ i) := by
  classical
  let f := fun i => a i ^ 2 * swapDiscrepancy (a i) (a (σ i))
  have localId (i : ι) :
      f i + f (σ i) = a i ^ 2 + a (σ i) ^ 2 - 2 * (a i * a (σ i)) := by
    simp only [f, hinv, swapDiscrepancy]
    rw [add_comm (a (σ i) ^ 2) (a i ^ 2)]
    have hd : 0 < a i ^ 2 + a (σ i) ^ 2 := add_pos_of_pos_of_nonneg (pow_pos (h i) 2) (sq_nonneg _)
    field_simp
    ring
  have equal := Finset.sum_congr (s₁ := Finset.univ) rfl (fun i _ => localId i)
  simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum] at equal
  have permF := Equiv.sum_comp σ f
  have permA := Equiv.sum_comp σ (fun i => a i ^ 2)
  change ∑ i, f i = _
  linarith

/-- Integrating out a finite fiber increases the Hellinger affinity. -/
theorem replica_affinity_le_marginals {ι κ : Type*} [Fintype ι] [Fintype κ]
    (p q : ι → κ → ℝ) (hp : ∀ i j, 0 ≤ p i j) (hq : ∀ i j, 0 ≤ q i j) :
    (∑ i, ∑ j, Real.sqrt (p i j) * Real.sqrt (q i j)) ≤
    ∑ i, Real.sqrt (∑ j, p i j) * Real.sqrt (∑ j, q i j) := by
  exact Finset.sum_le_sum fun i _ =>
    Real.sum_sqrt_mul_sqrt_le Finset.univ (hp i) (hq i)

/-- The logarithmic deficit of classical affinity is controlled by relative entropy. -/
theorem replica_affinity_entropy {ι : Type*} [Fintype ι]
    (p q : ι → ℝ) (hp : ∀ i, 0 < p i) (hq : ∀ i, 0 < q i) (hn : ∑ i, p i = 1) :
    -2 * Real.log (∑ i, p i * Real.sqrt (q i / p i)) ≤
        ∑ i, p i * Real.log (p i / q i) := by
  have hj : (∑ i, p i * Real.log (Real.sqrt (q i / p i))) ≤
      Real.log (∑ i, p i * Real.sqrt (q i / p i)) := by
    apply strictConcaveOn_log_Ioi.concaveOn.le_map_sum
    · exact fun i _ => (hp i).le
    · simpa using hn
    · exact fun i _ => Real.sqrt_pos.2 (div_pos (hq i) (hp i))
  have heq : -2 * (∑ i, p i * Real.log (Real.sqrt (q i / p i))) =
      ∑ i, p i * Real.log (p i / q i) := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Real.log_sqrt (div_nonneg (hq i).le (hp i).le),
      Real.log_div (hp i).ne' (hq i).ne', Real.log_div (hq i).ne' (hp i).ne']
    ring
  linarith

/-- Expansion of the squared norm of a finite matrix applied to a vector. -/
theorem replica_gram_expansion {ι κ : Type*} [Fintype ι] [Fintype κ]
    (a : ι → κ → ℝ) (v : κ → ℝ) :
    (∑ i, (∑ j, a i j * v j)^2) =
      ∑ p : κ × κ, (v p.1 * v p.2) * (∑ i, a i p.1 * a i p.2) := by
  rw [Fintype.sum_prod_type]
  simp_rw [sq, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun i _ => ?_
  ring

/-- Any normalized product witness bounds the four-copy overlap, including for rectangular arrays. -/
theorem replica_product_overlap {ι κ : Type*} [Fintype ι] [Fintype κ]
    (a : ι → κ → ℝ) (u : ι → ℝ) (v : κ → ℝ)
    (hu : ∑ i, u i ^ 2 = 1) (hv : ∑ j, v j ^ 2 = 1) :
    (∑ i, u i * (∑ j, a i j * v j))^4 ≤
      ∑ p : κ × κ, (∑ i, a i p.1 * a i p.2)^2 := by
  let w := fun i => ∑ j, a i j * v j
  let c := fun p : κ × κ => ∑ i, a i p.1 * a i p.2
  let z := fun p : κ × κ => v p.1 * v p.2
  have hz : ∑ p, z p ^ 2 = 1 := by
    simp only [z, Fintype.sum_prod_type, mul_pow, ← Finset.mul_sum, hv, mul_one]
  have h1 := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ u w
  rw [hu, one_mul] at h1
  have h2 := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ z c
  rw [hz, one_mul] at h2
  have hexp : ∑ i, w i ^ 2 = ∑ p, z p * c p := replica_gram_expansion a v
  rw [← hexp] at h2
  calc
    _ = ((∑ i, u i * w i)^2)^2 := by ring
    _ ≤ (∑ i, w i^2)^2 := pow_le_pow_left₀ (sq_nonneg _) h1 2
    _ ≤ _ := h2

/-- For normalized positive amplitudes, twice the classical relative entropy to any
normalized product law bounds the negative log purity. Take the product of marginals
to obtain the mutual-information criterion. -/
theorem replica_purity_le_twice_information {ι κ : Type*} [Fintype ι] [Fintype κ]
    [Nonempty ι] [Nonempty κ] (a : ι → κ → ℝ) (u : ι → ℝ) (v : κ → ℝ)
    (ha : ∀ i j, 0 < a i j) (hu : ∀ i, 0 < u i) (hv : ∀ j, 0 < v j)
    (hn : ∑ p : ι × κ, (a p.1 p.2)^2 = 1)
    (hu₂ : ∑ i, u i ^ 2 = 1) (hv₂ : ∑ j, v j ^ 2 = 1) :
    -Real.log (∑ p : κ × κ, (∑ i, a i p.1 * a i p.2)^2) ≤
      2 * ∑ p : ι × κ, (a p.1 p.2)^2 *
        Real.log ((a p.1 p.2)^2 / (u p.1 * v p.2)^2) := by
  let b := ∑ i, u i * (∑ j, a i j * v j)
  have hb : 0 < b := by
    apply Finset.sum_pos
    · intro i _
      exact mul_pos (hu i) (Finset.sum_pos (fun j _ => mul_pos (ha i j) (hv j)) Finset.univ_nonempty)
    · exact Finset.univ_nonempty
  have he := replica_affinity_entropy (fun p : ι × κ => (a p.1 p.2)^2)
    (fun p => (u p.1 * v p.2)^2) (fun p => pow_pos (ha ..) 2)
    (fun p => pow_pos (mul_pos (hu _) (hv _)) 2) hn
  have hw (p : ι × κ) :
      (a p.1 p.2)^2 * Real.sqrt ((u p.1 * v p.2)^2 / (a p.1 p.2)^2) =
      u p.1 * (a p.1 p.2 * v p.2) := by
    rw [← div_pow, Real.sqrt_sq (div_nonneg (mul_pos (hu _) (hv _)).le (ha ..).le)]
    field_simp [(ha p.1 p.2).ne']
  have hsum : (∑ p : ι × κ, (a p.1 p.2)^2 *
      Real.sqrt ((u p.1 * v p.2)^2 / (a p.1 p.2)^2)) = b := by
    simp_rw [hw]
    rw [Fintype.sum_prod_type]
    simp only [← Finset.mul_sum, b]
  change -2 * Real.log (∑ p : ι × κ, (a p.1 p.2)^2 *
    Real.sqrt ((u p.1 * v p.2)^2 / (a p.1 p.2)^2)) ≤ _ at he
  rw [hsum] at he
  have hpower : b^4 ≤ _ := replica_product_overlap a u v hu₂ hv₂
  have hlog := Real.log_le_log (pow_pos hb 4) hpower
  rw [Real.log_pow] at hlog
  norm_num at hlog
  linarith only [he, hlog]

/-- A normalized positive likelihood ratio with bounded log oscillation has small
relative entropy. Here f is log(reference density / true density) under the true law. -/
theorem replica_conditional_entropy_oscillation {Ω : Type*} [MeasurableSpace Ω]
    (μ : MeasureTheory.Measure Ω) [MeasureTheory.IsProbabilityMeasure μ] (f : Ω → ℝ)
    (a b : ℝ) (hab : a ≤ b) (hm : AEMeasurable f μ)
    (hb : ∀ᵐ ω ∂μ, f ω ∈ Set.Icc a b)
    (hn : (∫ ω, Real.exp (f ω) ∂μ) = 1) :
    -(∫ ω, f ω ∂μ) ≤ (b-a)^2/8 := by
  have h := (ProbabilityTheory.hasSubgaussianMGF_of_mem_Icc hm hb).mgf_le 1
  have split (x y : ℝ) : Real.exp (x-y) = Real.exp x * Real.exp (-y) := by
    rw [Real.exp_sub, Real.exp_neg, div_eq_mul_inv]
  simp only [ProbabilityTheory.mgf, one_mul, split, MeasureTheory.integral_mul_const, hn] at h
  have hlog := Real.exp_le_exp.mp h
  norm_num [Real.norm_eq_abs, abs_of_nonneg (sub_nonneg.mpr hab)] at hlog
  linarith

end YMFormal
