import SliceWords

/-!
First, pair and reflected words on a spatial graph. The same quadrature
labels, including repeated tags, are used in every factor.
-/
set_option autoImplicit false
set_option maxHeartbeats 650000
noncomputable section
namespace YMR134S

open Filter Matrix YM YM.GraphWilson YM.TimeKernel
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

open YM.Lattice
variable {I : Type*} [Fintype I] [LinearOrder I] {H : Gauge} {d : I → Side}

def oneOrder (β : ℝ) (h : ℕ) (A : SlicePulse d H) : List (SlicePulse d H) :=
  A :: List.replicate h (step d H β)

def twoOrder (β : ℝ) (t h : ℕ) (A B : SlicePulse d H) : List (SlicePulse d H) :=
  let W := step d H β
  A.flip :: (List.replicate t W ++ (B :: List.replicate h W))

def fourOrder (β : ℝ) (t r h : ℕ) (A B : SlicePulse d H) : List (SlicePulse d H) :=
  let W := step d H β
  let gap := List.replicate t W
  B.flip :: (gap ++ (A :: (List.replicate r W ++
    (A.flip :: (gap ++ (B :: List.replicate h W))))))

theorem read_one (β : ℝ) (h j : ℕ) (A : SlicePulse d H) :
    ((oneOrder β h A).map (tag j)).prod = tag j A * (graphSample d H β j)^h := by
  simp only [oneOrder, List.map_cons, List.map_replicate, List.prod_cons,
    List.prod_replicate, tag_step]

theorem read_two (β : ℝ) (t h j : ℕ) (A B : SlicePulse d H) :
    let W := graphSample d H β j
    ((twoOrder β t h A B).map (tag j)).prod = (tag j A)ᴴ * W^t * tag j B * W^h := by
  simp only [twoOrder, List.map_cons, List.map_append, List.map_replicate, List.prod_cons,
    List.prod_append, List.prod_replicate, tag_step, tag_flip, Matrix.mul_assoc]

theorem read_four (β : ℝ) (t r h j : ℕ) (A B : SlicePulse d H) :
    let W := graphSample d H β j
    ((fourOrder β t r h A B).map (tag j)).prod =
      (tag j B)ᴴ * W^t * tag j A * W^r * (tag j A)ᴴ * W^t * tag j B * W^h := by
  simp only [fourOrder, List.map_cons, List.map_append, List.map_replicate, List.prod_cons,
    List.prod_append, List.prod_replicate, tag_step, tag_flip, Matrix.mul_assoc]

#print axioms read_one
#print axioms read_two
#print axioms read_four
end YMR134S
end
