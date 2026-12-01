import GraphHeat

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.GraphWilson
open Function Set Filter MeasureTheory Lattice Wilson Slice TimeKernel Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder
variable {I : Type*} [Fintype I] [LinearOrder I] {G : Gauge}
abbrev Vertex (d : I → Side) := (i : I) → Per (d i)
abbrev Spatial (d : I → Side) := Vertex d × I
def next {d : I → Side} (x : Vertex d) (i : I) : Vertex d := x+Pi.single i 1
def dest {d : I → Side} (p : Spatial d) : Vertex d := next p.1 p.2

def loop {d : I → Side} (X : Spatial d → G.El) (x : Vertex d) (i j : I) : G.El :=
  X (x,i)*X (next x i,j)*(X (next x j,i))⁻¹*(X (x,j))⁻¹

def spaceEnergy {d : I → Side} (X : Spatial d → G.El) : ℝ :=
  ∑ x,∑ i,∑ j, if i<j then G.price (loop X x i j) else 0

def halfWeight {d : I → Side} (β : ℝ) (X : Spatial d → G.El) := Real.exp (-β*spaceEnergy X/2)

theorem torus_invariant {d : I → Side} (X : Spatial d → G.El) (u : Vertex d → G.El) :
    spaceEnergy (paint Prod.fst dest X u)=spaceEnergy X := by
  have commute (x : Vertex d) (i j : I) : next (next x i) j=next (next x j) i := by unfold next; abel
  have cell (x : Vertex d) (i j : I) : loop (paint Prod.fst dest X u) x i j = u x*loop X x i j*(u x)⁻¹ := by
    simp [loop,paint,dest,commute x j i,mul_assoc]
  simp only [spaceEnergy,cell,G.price_conj]

@[fun_prop] theorem half_cont (d : I → Side) (β : ℝ) : Continuous (halfWeight (G:=G) (d:=d) β) := by
  have term (x : Vertex d) (i j : I) : Continuous (fun X : Spatial d → G.El =>
      if i<j then G.price (loop X x i j) else 0) := by
    by_cases h : i<j <;> simp only [h,ite_true,ite_false] <;> first | exact continuous_const | unfold loop; fun_prop
  have en : Continuous (spaceEnergy (d:=d) (G:=G)) :=
    continuous_finsetSum _ fun x _ => continuous_finsetSum _ fun i _ => continuous_finsetSum _ fun j _ => term x i j
  unfold halfWeight
  fun_prop

theorem torus_positive (d : I → Side) {β : ℝ} (bp : 0≤β) :
    NNKernel (gaugeHeat (G:=G) (Prod.fst : Spatial d → Vertex d) dest β (halfWeight β)) := by
  apply graph_step_positive _ _ bp
  · exact half_cont d β
  · intro X u
    simp only [halfWeight,torus_invariant]

/-- On a cubic transverse slice, the graph kernel equals the pinned original
Wilson kernel, with the identical spatial endpoint weight and temporal Haar law. -/
theorem pinned_graph {n : Side} (a : Axis) (β : ℝ) (X Y : Leaf G a n) :
    gaugeHeat (Prod.fst : Tile a n → Row a n) (fun p => forward a p.1 p.2) β (evenPart a β) X Y=heat a β X Y := by
  unfold gaugeHeat heat
  apply integral_congr_ae
  filter_upwards with u
  rw [weight_second a β X Y u]
  change bareStep β (evenPart a β) X (repaint a Y u)=_
  simp [bareStep,Slice.weight,transition,connect,mul_assoc]

#print axioms half_cont
#print axioms torus_invariant
#print axioms torus_positive
#print axioms pinned_graph
end YM.GraphWilson
end
