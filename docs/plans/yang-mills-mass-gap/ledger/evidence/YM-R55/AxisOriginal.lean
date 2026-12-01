import AxisEnergy
import Rectangular

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Function Set MeasureTheory Lattice Slice TimeKernel Extraction.Banks
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius
variable {G : Gauge} {n : Side}

theorem uniform_potential (a : Axis) (X : Leaf G a n) :
    spaceEnergy (d:=fun _ : Flat a => n) X=potential a X := by
  unfold spaceEnergy potential
  rw [Fintype.sum_prod_type]
  apply Finset.sum_congr rfl
  intro x _
  classical
  let f := fun p : Flat a × Flat a => G.price (loop (d:=fun _ : Flat a => n) X x p.1 p.2)
  let g := fun p : Flat a × Flat a => if p.1 < p.2 then f p else 0
  change (∑ i,∑ j,g (i,j))=∑ p : Pair a,f p.val
  rw [←Fintype.sum_prod_type g]
  unfold g
  rw [←Finset.sum_filter]
  exact Finset.sum_subtype (p:=fun p : Flat a × Flat a => p.1.val < p.2.val) _ (fun x => by simp) f

theorem uniform_graph (a : Axis) (β : ℝ) (t : ℕ) :
    graphPart (G:=G) (fun _ : Flat a => n) β t=stripPartition (G:=G) (n:=n) a β t := by
  rw [rectangular_cycle,strip_closed]
  have wt : halfWeight (G:=G) (d:=fun _ : Flat a => n) β=evenPart (G:=G) (n:=n) a β := by
    funext x; simp only [halfWeight,evenPart,uniform_potential]
  have hk : transfer (fun _ : Flat a => n) G β=heat (G:=G) (n:=n) a β := by
    funext x y
    unfold transfer
    rw [wt]
    exact pinned_graph a β x y
  rw [hk]
  rfl

theorem original_cube (a : Axis) (β : ℝ) :
    boxPart (fun _ => n) G β=(Wilson.partition G n β:ℂ) := by
  rw [box_axis _ a,show lengths (fun _ => n) a=(fun _ => n) from rfl,uniform_graph,strip_cube]

#print axioms uniform_potential
#print axioms uniform_graph
#print axioms original_cube
end YM.GraphWilson
end
