import RawWilson
import Strip

/-!
The actual raw seed is the frequent comparison of two ordinary
periodic Haar integrals, at a common coupling and representation.
Its positive-side extension on zero lengths is made explicit here.
-/
set_option autoImplicit false
set_option maxHeartbeats 1000000
noncomputable section
namespace YMR143

open Filter Matrix MeasureTheory
open scoped Classical BigOperators Topology Matrix.Norms.Frobenius ComplexConjugate

open YM YM.Lattice YM.Slice YM.GraphWilson
namespace Wilson

def ordinary (H : Gauge) (β : ℝ) (t N : ℕ) : ℝ :=
  let d := natDims (YMR134.rectangle t N N N)
  ∫ U : Spatial d → H.El, Real.exp (-β * ∑ x, ∑ i, ∑ j, if i < j then
    (1 - (H.mat (loop U x i j)).trace.re / H.repDim) else 0)
    ∂(Measure.pi fun _ : Spatial d => H.probHaar)

theorem ordinary_eq (H : Gauge) (β : ℝ) (t N : ℕ) :
    ordinary H β t N = YMR134.wilson H β t N N N := rfl

abbrev X (H : Gauge) (β : ℝ) (m : ℕ) := ordinary H β m (2*m)
abbrev Y (H : Gauge) (β : ℝ) (m : ℕ) := ordinary H β (2*m) (2*m)

theorem raw_as_integrals {Γ : Type*} (F : Filter Γ) (H : Gauge)
    (β : Γ → ℝ) (m : Γ → ℕ) :
    YMR134S.RawSeed F H β m ↔
      ∃ᶠ r in F, 0 ≤ β r ∧ 50 * X H (β r) (m r)^2 ≤ 53 * Y H (β r) (m r) := Iff.rfl

def cube (m : ℕ) := natDims (YMR134.rectangle (2*m) (2*m) (2*m) (2*m))
abbrev Field (H : Gauge) (m : ℕ) := FullField (cube m) H
abbrev SliceAt (H : Gauge) (m : ℕ) := Spatial (lengths (cube m) 0) → H.El
abbrev base (H : Gauge) (m : ℕ) := linksLaw (lengths (cube m) 0) H

def first (H : Gauge) (m : ℕ) (U : Field H m) : SliceAt H m :=
  (cutting (cube m) 0 U).1 ⟨0,((cube m) 0).property⟩

def mid (H : Gauge) (m : ℕ) (U : Field H m) : SliceAt H m :=
  (cutting (cube m) 0 U).1 ⟨m, by
    change m < max 1 (2*m)
    omega⟩

theorem first_cont (H : Gauge) (m : ℕ) : Continuous (first H m) := by
  unfold first cutting
  fun_prop

theorem mid_cont (H : Gauge) (m : ℕ) : Continuous (mid H m) := by
  unfold mid cutting
  fun_prop

theorem long_pos (H : Gauge) (β : ℝ) (m : ℕ) : 0 < Y H β m :=
  realBox_pos (cube m) H β

abbrev Label := Fin 2 × Fin 2 × Fin 2
abbrev Coord := Fin 2 × Fin 2
def count (a : Label) := a.1.val + a.2.1.val + a.2.2.val

theorem count_average : second count = 3 := by
  norm_num [second,count,Fintype.sum_prod_type,Fin.sum_univ_two]

#print axioms ordinary_eq
#print axioms raw_as_integrals
#print axioms first_cont
#print axioms mid_cont
#print axioms long_pos
#print axioms count_average
end Wilson
end YMR143
end
