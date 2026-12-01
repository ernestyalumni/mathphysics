import GraphCollision

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Function Set Filter MeasureTheory Lattice Slice
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

abbrev lengths (d : Axis → Side) (a : Axis) : Flat a → Side := fun i => d i.1
abbrev Clock (d : Axis → Side) (a : Axis) := Fin (d a).val
abbrev RowAt (d : Axis → Side) (a : Axis) := Vertex (lengths d a)
abbrev SliceFields (d : Axis → Side) (a : Axis) (G : Gauge) :=
  (Clock d a → Spatial (lengths d a) → G.El) × (Clock d a → RowAt d a → G.El)
abbrev FullField (d : Axis → Side) (G : Gauge) := Spatial d → G.El

def siteCut (d : Axis → Side) (a : Axis) : Vertex d ≃ Clock d a × RowAt d a :=
  (Equiv.piSplitAt a (fun i => Per (d i))).trans
    (Equiv.prodCongr (ZMod.finEquiv (d a).val).symm.toEquiv (Equiv.refl _))

def vertexAt (d : Axis → Side) (a : Axis) (t : Clock d a) (v : RowAt d a) :=
  (siteCut d a).symm (t,v)

@[simp] theorem vertexAt_time (d : Axis → Side) (a : Axis) (t : Clock d a) (v : RowAt d a) :
    vertexAt d a t v a=ZMod.finEquiv (d a).val t := by simp [vertexAt,siteCut]
@[simp] theorem vertexAt_space (d : Axis → Side) (a : Axis) (t : Clock d a) (v : RowAt d a) (i : Flat a) :
    vertexAt d a t v i.val=v i := by simp [vertexAt,siteCut,i.property]

theorem next_space (d : Axis → Side) (a : Axis) (t : Clock d a) (v : RowAt d a) (i : Flat a) :
    next (vertexAt d a t v) i.val=vertexAt d a t (next v i) := by
  funext j
  rcases eq_or_ne j a with h|h
  · subst j
    simp [next,Pi.single_eq_of_ne (Ne.symm i.property)]
  · change next _ _ (⟨j,h⟩ : Flat a).val=vertexAt d a t (next v i) (⟨j,h⟩ : Flat a).val
    rw [vertexAt_space]
    by_cases e : (⟨j,h⟩ : Flat a)=i
    · subst i; simp [next,vertexAt,siteCut,h]
    · have ne : j≠i.val := fun he => e (Subtype.ext he)
      simp [next,vertexAt,siteCut,h,ne,e]

theorem next_time (d : Axis → Side) (a : Axis) (t : Clock d a) (v : RowAt d a) :
    next (vertexAt d a t v) a=vertexAt d a (finRotate _ t) v := by
  funext j
  rcases eq_or_ne j a with h|h
  · subst j; simp [next,finRotate_apply]
  · change next _ _ (⟨j,h⟩ : Flat a).val=vertexAt d a (finRotate _ t) v (⟨j,h⟩ : Flat a).val
    simp [next,vertexAt,siteCut,h]

def cutting (d : Axis → Side) (a : Axis) {G : Gauge} (U : FullField d G) : SliceFields d a G :=
  (fun t p => U (vertexAt d a t p.1,p.2.val), fun t v => U (vertexAt d a t v,a))

def sewing (d : Axis → Side) (a : Axis) {G : Gauge} (F : SliceFields d a G) : FullField d G :=
  fun p => let tv := siteCut d a p.1
           if h : p.2=a then F.2 tv.1 tv.2 else F.1 tv.1 (tv.2,⟨p.2,h⟩)

@[simp] theorem cut_at (d : Axis → Side) (a : Axis) (t : Clock d a) (v : RowAt d a) :
    siteCut d a (vertexAt d a t v)=(t,v) := Equiv.apply_symm_apply _ _

def fieldCut (d : Axis → Side) (a : Axis) (G : Gauge) : FullField d G ≃* SliceFields d a G where
  toFun := cutting d a
  invFun := sewing d a
  left_inv U := by
    funext p
    rcases p with ⟨x,i⟩
    have h : vertexAt d a (siteCut d a x).1 (siteCut d a x).2=x := (siteCut d a).symm_apply_apply x
    by_cases e : i=a <;> simp [cutting,sewing,e,h]
  right_inv F := by
    apply Prod.ext
    · funext t p; simp [cutting,sewing,p.2.property]
    · funext t v; simp [cutting,sewing]
  map_mul' _ _ := rfl

abbrev fullLaw (d : Axis → Side) (G : Gauge) := linksLaw d G
abbrev cutLaw (d : Axis → Side) (a : Axis) (G : Gauge) :=
  (Measure.pi fun _ : Clock d a => linksLaw (lengths d a) G).prod
    (Measure.pi fun _ : Clock d a => vertexLaw (lengths d a) G)

theorem cut_volume (d : Axis → Side) (a : Axis) (G : Gauge) :
    MeasurePreserving (cutting d a) (fullLaw d G) (cutLaw d a G) := by
  let X := Clock d a → Spatial (lengths d a) → G.El
  let Y := Clock d a → RowAt d a → G.El
  letI : BorelSpace X := by dsimp [X]; infer_instance
  letI : BorelSpace Y := by dsimp [Y]; infer_instance
  letI : BorelSpace (SliceFields d a G) := by change BorelSpace (X × Y); infer_instance
  letI : MeasurableMul X := by dsimp [X]; infer_instance
  letI : MeasurableMul Y := by dsimp [Y]; infer_instance
  letI : Measure.IsHaarMeasure (fullLaw d G) := by constructor
  letI : Measure.IsHaarMeasure (linksLaw (lengths d a) G) := by constructor
  letI : Measure.IsHaarMeasure (vertexLaw (lengths d a) G) := by constructor
  letI : Measure.IsHaarMeasure (Measure.pi fun _ : Clock d a => linksLaw (lengths d a) G) := by constructor
  letI : Measure.IsHaarMeasure (Measure.pi fun _ : Clock d a => vertexLaw (lengths d a) G) := by constructor
  letI : Measure.IsHaarMeasure (cutLaw d a G) := by exact Measure.prod.instIsHaarMeasure (G:=X) (H:=Y) _ _
  apply MonoidHom.measurePreserving (f := (fieldCut d a G).toMonoidHom) _ (fieldCut d a G).surjective (by simp)
  change Continuous (cutting d a (G:=G))
  unfold cutting
  fun_prop

#print axioms next_space
#print axioms next_time
#print axioms fieldCut
#print axioms cut_volume
end YM.GraphWilson
end
