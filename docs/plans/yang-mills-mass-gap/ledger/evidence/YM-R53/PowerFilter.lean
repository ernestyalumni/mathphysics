import OpenMoments
import Mathlib.Analysis.SpecificLimits.Basic

set_option autoImplicit false
noncomputable section
namespace YM.Independent.FiniteTransfer
open Filter Finset
open scoped BigOperators Topology

/-- At fixed finite spectrum with normalized top weight, increasing open time
extracts the leading thermal fraction when the boundary overlaps its eigenspace.
No uniform overlap or convergence time is asserted. -/
theorem filter_limit {ι : Type*} [Fintype ι] (w v : ι → ℝ) (range : ∀ i, 0≤w i ∧ w i≤1)
    (n : ℕ) (top : 0<∑ i, if w i=1 then v i else 0) (z : 0<∑ i,w i^n) :
    Tendsto (fun s : ℕ => (∑ i,v i*w i^(s+n)) / ((∑ i,v i*w i^s)*(∑ i,w i^n))) atTop
      (𝓝 (1/(∑ i,w i^n))) := by
  classical
  let m := ∑ i, if w i=1 then v i else 0
  have lim (k : ℕ) : Tendsto (fun s : ℕ => ∑ i,v i*w i^(s+k)) atTop (𝓝 m) := by
    apply tendsto_finsetSum
    intro i _
    by_cases h : w i=1
    · simp [h]
    · have power := tendsto_pow_atTop_nhds_zero_of_lt_one (range i).1 (lt_of_le_of_ne (range i).2 h)
      simpa only [pow_add,mul_zero,zero_mul,if_neg h] using
        ((power.mul_const (w i^k)).const_mul (v i))
  have mx : m≠0 := top.ne'
  have den : m*(∑ i,w i^n)≠0 := mul_ne_zero mx z.ne'
  have out := (lim n).div ((lim 0).mul_const (∑ i,w i^n)) den
  have eq : m/(m*(∑ i,w i^n))=1/(∑ i,w i^n) := by field_simp
  simpa only [Nat.add_zero,eq,Pi.div_def,Pi.mul_def] using out

#print axioms filter_limit
end YM.Independent.FiniteTransfer
end
