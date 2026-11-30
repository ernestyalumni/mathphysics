import Mathlib

namespace YMFormal
open MeasureTheory Finset
open scoped BigOperators

/-- Each left-force component may be conditioned on its own complement.
All these terms can be evaluated on the same underlying draw. -/
theorem split_conditional_observer {Ω ι : Type*} [mΩ : MeasurableSpace Ω] [Fintype ι]
    (μ : Measure Ω) [IsFiniteMeasure μ] (m : ι → MeasurableSpace Ω)
    (hm : ∀ i, m i ≤ mΩ) (g : ι → Ω → ℝ) (hg : ∀ i, Integrable (g i) μ) :
    (∫ ω, ∑ i, (μ[g i | m i]) ω ∂μ) = ∫ ω, ∑ i, g i ω ∂μ := by
  rw [integral_finsetSum _ (fun i _ => integrable_condExp),
    integral_finsetSum _ (fun i _ => hg i)]
  exact sum_congr rfl fun i _ => integral_condExp (hm i)

/-- Independent interiors with different fixed complements need separate
within-replica covariances in the conditionally integrated force product. -/
theorem distinct_bridge_force {ι κ : Type*} [Fintype ι] [Fintype κ]
    (p : ι → ℝ) (q : κ → ℝ) (X Y : ι → ℝ) (U V : κ → ℝ)
    (hp : ∑ i, p i = 1) (hq : ∑ j, q j = 1) :
    (∑ i, ∑ j, p i*q j*(X i-U j)*(Y i-V j)) =
      ((∑ i, p i*X i)-(∑ j, q j*U j))*((∑ i, p i*Y i)-(∑ j, q j*V j)) +
      ((∑ i, p i*X i*Y i)-(∑ i, p i*X i)*(∑ i, p i*Y i)) +
      ((∑ j, q j*U j*V j)-(∑ j, q j*U j)*(∑ j, q j*V j)) := by
  have expand (i : ι) (j : κ) :
      p i*q j*(X i-U j)*(Y i-V j) =
        p i*X i*Y i*q j - p i*X i*(q j*V j) -
        p i*Y i*(q j*U j) + p i*(q j*U j*V j) := by ring
  simp_rw [expand,Finset.sum_add_distrib,Finset.sum_sub_distrib,← Finset.mul_sum,hq,mul_one]
  simp_rw [← Finset.sum_mul,hp,one_mul]
  ring

end YMFormal
