import WilsonDyadic

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Function Set MeasureTheory Lattice YMFormal
open scoped Topology BigOperators Classical
variable {G : Gauge}

def rotateVertex (d : Axis → Side) (σ : Equiv.Perm Axis) : Vertex d ≃ Vertex (d ∘ σ) :=
  Equiv.piCongrLeft' (fun i => Per (d i)) σ.symm

theorem rotate_next (d : Axis → Side) (σ : Equiv.Perm Axis) (x : Vertex d) (i : Axis) :
    rotateVertex d σ (next x i)=next (rotateVertex d σ x) (σ.symm i) := by
  funext j
  change x (σ j)+Pi.single (M:=fun k => Per (d k)) i (1 : Per (d i)) (σ j) =
    x (σ j)+Pi.single (M:=fun k => Per (d (σ k))) (σ.symm i) 1 j
  by_cases h : j=σ.symm i
  · subst j
    have hit (k : Axis) (h : k=i) : Pi.single (M:=fun j => Per (d j)) i 1 k=1 := by subst k; simp
    simp [hit _ (σ.apply_symm_apply i)]
  · have ne : σ j ≠ i := fun e => h (σ.eq_symm_apply.mpr e)
    simp [Pi.single_eq_of_ne h,Pi.single_eq_of_ne ne]

def rotateEdge (d : Axis → Side) (σ : Equiv.Perm Axis) : Spatial d ≃ Spatial (d ∘ σ) :=
  Equiv.prodCongr (rotateVertex d σ) σ.symm

def rotateField (d : Axis → Side) (σ : Equiv.Perm Axis) (U : FullField (d ∘ σ) G) : FullField d G :=
  fun e => U (rotateEdge d σ e)

theorem rotated_loop (d : Axis → Side) (σ : Equiv.Perm Axis) (U : FullField (d ∘ σ) G)
    (x : Vertex d) (i j : Axis) :
    loop (rotateField d σ U) x i j=loop U (rotateVertex d σ x) (σ.symm i) (σ.symm j) := by
  simp only [loop,rotateField,rotateEdge,Equiv.prodCongr_apply,Prod.map,rotate_next]

theorem symmetric_pair_sum (f : Axis → Axis → ℝ) (sym : ∀ i j,f i j=f j i) :
    2*(∑ i,∑ j,if i<j then f i j else 0)=∑ i,∑ j,if i=j then 0 else f i j := by
  have split (i j : Axis) : (if i=j then 0 else f i j)=
      (if i<j then f i j else 0)+(if j < i then f j i else 0) := by
    rcases lt_trichotomy i j with h|h|h
    · simp [h,h.ne,h.not_gt]
    · subst j; simp
    · simp [h,h.ne',h.not_gt,sym j i]
  simp_rw [split,Finset.sum_add_distrib]
  rw [Finset.sum_comm (f:=fun i j : Axis => if j < i then f j i else 0)]
  ring

theorem rotate_energy (d : Axis → Side) (σ : Equiv.Perm Axis) (U : FullField (d ∘ σ) G) :
    spaceEnergy (rotateField d σ U)=spaceEnergy U := by
  have cell (x : Vertex d) :
      (∑ i,∑ j,if i<j then G.price (loop (rotateField d σ U) x i j) else 0)=
      (∑ i,∑ j,if i<j then G.price (loop U (rotateVertex d σ x) i j) else 0) := by
    let f := fun i j => G.price (loop U (rotateVertex d σ x) i j)
    have sym (i j : Axis) : f i j=f j i := loop_price_swap _ _ j i
    have tr := symmetric_pair_sum (fun i j => f (σ.symm i) (σ.symm j)) (fun i j => sym _ _)
    have base := symmetric_pair_sum f sym
    have reindex : (∑ i,∑ j,if i=j then 0 else f (σ.symm i) (σ.symm j))=
        ∑ i,∑ j,if i=j then 0 else f i j := by
      let g := fun i j => if i=j then (0:ℝ) else f i j
      have inner (i : Axis) := σ.symm.sum_comp (fun j => g (σ.symm i) j)
      have outer := σ.symm.sum_comp (fun i => ∑ j,g i j)
      simp only [g,Equiv.apply_eq_iff_eq] at inner outer
      simp_rw [inner]; exact outer
    simp only [rotated_loop]
    change (∑ i,∑ j,if i<j then f (σ.symm i) (σ.symm j) else 0)=(∑ i,∑ j,if i<j then f i j else 0)
    linarith [tr.trans (reindex.trans base.symm)]
  unfold spaceEnergy
  simp_rw [cell]
  exact (rotateVertex d σ).sum_comp (fun x => ∑ i,∑ j,if i<j then G.price (loop U x i j) else 0)

theorem rotated_box (d : Axis → Side) (σ : Equiv.Perm Axis) (G : Gauge) (β : ℝ) :
    realBox (d ∘ σ) G β=realBox d G β := by
  let e : FullField (d ∘ σ) G ≃* FullField d G := {
    toFun := rotateField d σ
    invFun := fun U i => U ((rotateEdge d σ).symm i)
    left_inv := fun U => by funext i; simp [rotateField]
    right_inv := fun U => by funext i; simp [rotateField]
    map_mul' := fun _ _ => rfl }
  letI : Measure.IsHaarMeasure (fullLaw d G) := by constructor
  letI : Measure.IsHaarMeasure (fullLaw (d ∘ σ) G) := by constructor
  have ce : Continuous (rotateField d σ (G:=G)) := by unfold rotateField; fun_prop
  have m : MeasurePreserving (rotateField d σ) (fullLaw (d ∘ σ) G) (fullLaw d G) :=
    MonoidHom.measurePreserving (f:=e.toMonoidHom) ce e.surjective (by simp)
  let w := fun U : FullField d G => Real.exp (-β*spaceEnergy U)
  have cw : Continuous w := by
    have eq : w=halfWeight (G:=G) (d:=d) (2*β) := by
      funext U; unfold w halfWeight; congr 1; ring
    rw [eq]; exact half_cont d _
  have pull := integral_map (f:=w) m.aemeasurable (by rw [m.map_eq]; exact cw.aestronglyMeasurable)
  rw [m.map_eq] at pull
  change (∫ U,w U ∂fullLaw d G)=(∫ U,w (rotateField d σ U) ∂fullLaw (d ∘ σ) G) at pull
  unfold realBox
  simpa only [w,rotate_energy] using pull.symm

theorem short_isotropic (G : Gauge) (β : ℝ) (n : ℕ) (a b : Axis) :
    shortCost (logBox G β) n a=shortCost (logBox G β) n b := by
  let σ := Equiv.swap a b
  have eq : natDims (shortBox n b)=natDims (shortBox n a) ∘ σ := by
    funext i
    have iff : σ i=a ↔ i=b := by rw [←show σ b=a from Equiv.swap_apply_right a b]; exact σ.injective.eq_iff
    simp [natDims,shortBox,Function.comp_apply,iff]
  simp only [shortCost_eq,logBox,eq,rotated_box]

#print axioms rotate_next
#print axioms rotated_loop
#print axioms symmetric_pair_sum
#print axioms rotate_energy
#print axioms rotated_box
#print axioms short_isotropic
end YM.GraphWilson
end
