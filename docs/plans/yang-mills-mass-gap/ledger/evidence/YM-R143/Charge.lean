import Gram

/-!
Distinct characters of measure-preserving transformations remove
all off-diagonal entries of the independent Gram average.
-/
set_option autoImplicit false
set_option maxHeartbeats 1000000
noncomputable section
namespace YMR143

open Filter Matrix MeasureTheory
open scoped Classical BigOperators Topology Matrix.Norms.Frobenius ComplexConjugate

variable {α ι : Type*} [Fintype α] [Fintype ι]
variable {S : Type*} [TopologicalSpace S] [CompactSpace S] [MeasurableSpace S]
  [OpensMeasurableSpace S] {ν : Measure S} [IsFiniteMeasure ν]
  {W : S → Matrix α ι ℂ} {w : S → ℝ}


theorem compact_integrable {E : Type*} [NormedAddCommGroup E] {f : S → E}
    (hf : Continuous f) : Integrable f ν :=
  hf.integrable_of_hasCompactSupport (HasCompactSupport.of_compactSpace _)

omit [Fintype ι] [CompactSpace S] [MeasurableSpace S] [OpensMeasurableSpace S] in
theorem gram_cont (h : Continuous W) : Continuous (fun x => gram (W x)) := by
  unfold gram
  fun_prop

omit [Fintype ι] [CompactSpace S] [MeasurableSpace S] [OpensMeasurableSpace S] in
theorem gram_entry (h : Continuous W) (i j : ι) :
    Continuous (fun x => gram (W x) i j) := by
  exact (continuous_apply_apply i j).comp (gram_cont h)

omit [CompactSpace S] [IsFiniteMeasure ν] in
theorem invariant_cancel {f : S → ℂ} (c : Continuous f) (t : S → S)
    (ht : MeasurePreserving t ν ν) {ζ : ℂ} (hne : ζ ≠ 1)
    (twist : ∀ x, f (t x) = ζ * f x) :
    ∫ x, f x ∂ν = 0 := by
  have eq := integral_map (f := f) ht.aemeasurable
    (by rw [ht.map_eq]; exact c.aestronglyMeasurable)
  rw [ht.map_eq] at eq
  simp_rw [twist,integral_const_mul] at eq
  have res : (ζ-1) * (∫ x, f x ∂ν) = 0 := by
    rw [sub_mul,one_mul,← eq,sub_self]
  exact (mul_eq_zero.mp res).resolve_left (sub_ne_zero.mpr hne)

/-- A different symmetry may be chosen for every pair of distinct columns. -/
structure Charges (ν : Measure S) (w : S → ℝ) (W : S → Matrix α ι ℂ) : Prop where
  weight : Continuous w
  fields : Continuous W
  unit : ∀ x i, gram (W x) i i = 1
  phase : ∀ i j, i ≠ j → ∃ (t : S → S) (ζ : ℂ),
    MeasurePreserving t ν ν ∧ ζ ≠ 1 ∧ (∀ x, w (t x) = w x) ∧
    ∀ x, gram (W (t x)) i j = ζ * gram (W x) i j

namespace Charges
variable (h : Charges ν w W)

omit [Fintype ι] [CompactSpace S] [IsFiniteMeasure ν] in
include h in
theorem average (i j : ι) :
    (∫ x, gram (W x) i j * (w x : ℂ) ∂ν) =
      if i = j then Complex.ofReal (∫ x, w x ∂ν) else 0 := by
  split
  · subst j
    simp only [h.unit,one_mul,integral_complex_ofReal]
  · rename_i ne
    obtain ⟨t,ζ,ht,hn,hw,hg⟩ := h.phase i j ne
    refine invariant_cancel ((gram_entry h.fields i j).mul (Complex.continuous_ofReal.comp h.weight)) t ht hn ?_
    intro x
    simp only [hg,hw,mul_assoc]

include h in
theorem single (x : S) :
    (∫ y, overlap (W x) (W y) * w y ∂ν) =
      (Fintype.card ι : ℝ) * (∫ y, w y ∂ν) := by
  let f := fun i j y => gram (W x) i j * (gram (W y) j i * (w y : ℂ))
  have hi (i j) : Integrable (f i j) ν := by
    exact compact_integrable
      (continuous_const.mul ((gram_entry h.fields j i).mul (Complex.continuous_ofReal.comp h.weight)))
  have hs (i) : Integrable (fun y => ∑ j, f i j y) ν :=
    integrable_finsetSum _ fun j _ => hi i j
  have hall : Integrable (fun y => ∑ i, ∑ j, f i j y) ν :=
    integrable_finsetSum _ fun i _ => hs i
  have e (y) : overlap (W x) (W y) * w y = (∑ i, ∑ j, f i j y).re := by
    simp only [f,overlap,Matrix.trace,diag_apply,mul_apply,← Complex.re_mul_ofReal,
      Finset.sum_mul,mul_assoc]
  simp_rw [e]
  rw [show (∫ y, (∑ i, ∑ j, f i j y).re ∂ν) =
        (∫ y, ∑ i, ∑ j, f i j y ∂ν).re from integral_re hall]
  rw [integral_finsetSum _ fun i _ => hs i]
  have inner (i) : (∫ y, ∑ j, f i j y ∂ν) = Complex.ofReal (∫ y, w y ∂ν) := by
    rw [integral_finsetSum _ fun j _ => hi i j]
    simp only [f,integral_const_mul,h.average]
    simp [h.unit]
  rw [Complex.re_sum]
  simp only [inner,Complex.ofReal_re,Finset.sum_const,Finset.card_univ,nsmul_eq_mul]

end Charges
#print axioms gram_cont
#print axioms gram_entry
#print axioms invariant_cancel
#print axioms Charges.average
#print axioms Charges.single
end YMR143
end
