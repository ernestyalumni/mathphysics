import SlabLayout
import Rectangular

set_option autoImplicit false
set_option synthInstance.maxHeartbeats 150000
set_option maxHeartbeats 1500000
noncomputable section
namespace YM.BinningReview
open Function MeasureTheory Lattice Slice TimeKernel Extraction.Banks
open scoped Topology BigOperators Classical
variable {G : Gauge} {n : Side} (a : Axis) {b k : ℕ}

abbrev Raw (G : Gauge) (a : Axis) (n : Side) (b k : ℕ) :=
  Fields b k (Leaf G a n) (Thread G a n)
abbrev Cut (G : Gauge) (a : Axis) (n : Side) (b k : ℕ) :=
  Arena b k (Leaf G a n) (Thread G a n)
abbrev inputLaw (G : Gauge) (a : Axis) (n : Side) (b k : ℕ) :=
  (Measure.pi fun _ : Fin (b*(k+1)) => trans n G a).prod
    (Measure.pi fun _ : Fin (b*(k+1)) => threads n G a)
abbrev endpointLaw (G : Gauge) (a : Axis) (n : Side) (b : ℕ) :=
  Measure.pi fun _ : Fin b => trans n G a
abbrev factorsLaw (G : Gauge) (a : Axis) (n : Side) (b k : ℕ) :=
  Measure.pi fun _ : Fin b => middle n a G k
abbrev dividedLaw (G : Gauge) (a : Axis) (n : Side) (b k : ℕ) :=
  (endpointLaw G a n b).prod (factorsLaw G a n b k)

theorem cut_preserving (G : Gauge) (n : Side) (b k : ℕ) :
    MeasurePreserving (cut : Raw G a n b k → Cut G a n b k)
      (inputLaw G a n b k) (dividedLaw G a n b k) := by
  let e : Raw G a n b k ≃* Cut G a n b k := {
    toFun := cut
    invFun := join
    left_inv := join_cut
    right_inv := cut_join
    map_mul' _ _ := rfl }
  have ce : Continuous (cut : Raw G a n b k → Cut G a n b k) := by unfold cut; fun_prop
  letI : MeasurableMul (Fin k → Leaf G a n) := by infer_instance
  letI : MeasurableMul (Fin (k+1) → Thread G a n) := by infer_instance
  letI : MeasurableMul (LinksIn k G a n) := by unfold LinksIn; infer_instance
  letI : Measure.IsHaarMeasure (inputLaw G a n b k) := by exact Measure.prod.instIsHaarMeasure ..
  letI : Measure.IsHaarMeasure (dividedLaw G a n b k) := by exact Measure.prod.instIsHaarMeasure ..
  exact MonoidHom.measurePreserving (f:=e.toMonoidHom) ce e.surjective (by simp)

def block (β : ℝ) (k : ℕ) (x y : Leaf G a n) : ℂ :=
  testB β (m:=k) (fun _ => 1) x y

abbrev weightC (β : ℝ) (x y : Leaf G a n) (u : Thread G a n) : ℂ := (Slice.weight a β x y u : ℝ)

/-- The original strip action integrated with a weight depending only on its marked slices. -/
def weighted (β : ℝ) (k : ℕ) (H : (Fin b → Leaf G a n) → ℂ) : ℂ :=
  ∫ p : Raw G a n b k, H (cut p).1 * ((Real.exp (-β*stripEnergy a p.1 p.2) : ℝ) : ℂ)
    ∂inputLaw G a n b k

private lemma ring_original (β : ℝ) (p : Raw G a n b k) :
    ((Real.exp (-β*stripEnergy a p.1 p.2) : ℝ) : ℂ) = ringFrame (weightC a β) p := by
  rw [strip_integrand, Complex.ofReal_prod]
  rfl

private lemma slab_eval (β : ℝ) (x y : Leaf G a n) (u : LinksIn k G a n) :
    slabFrame (weightC a β) x y u = evaluated β (fun _ => 1) (seed x y u) := by
  simp only [evaluated,one_mul]
  rfl

theorem weighted_slabs (β : ℝ) (k : ℕ) (H : (Fin b → Leaf G a n) → ℂ) (hm : Measurable H)
    (hb : ∃ c : ℝ,∀ p,‖H p‖≤c) :
    weighted a β k H =
      ∫ x, H x * (∏ i,block a β k (x i) (x (finRotate _ i))) ∂endpointLaw G a n b := by
  let F := fun p : Cut G a n b k => ∏ i, evaluated β (m:=k) (fun _ => 1)
    (seed (p.1 i) (p.1 (finRotate _ i)) (p.2 i))
  have fc : Continuous F := by
    apply continuous_finsetProd; intro i _
    let z := fun p : Cut G a n b k => ((p.1 i,p.1 (finRotate _ i)),p.2 i)
    exact (eval_cont β _ continuous_const).comp (seed_cont.comp (show Continuous z by unfold z; fun_prop))
  let W := fun p : Cut G a n b k => H p.1 * F p
  have wi : Integrable W (dividedLaw G a n b k) := by
    obtain ⟨c,hc⟩ := hb
    apply (fc.integrable_of_hasCompactSupport (μ:=dividedLaw G a n b k) (HasCompactSupport.of_compactSpace _)).bdd_mul
    · exact (hm.comp measurable_fst).aestronglyMeasurable
    · exact Filter.Eventually.of_forall fun p => hc p.1
  have mp := cut_preserving a G n b k
  calc
    weighted a β k H = ∫ p : Raw G a n b k, W (cut p) ∂inputLaw G a n b k := by
      apply integral_congr_ae; filter_upwards with p
      simp only [W,F,ring_original a]
      rw [←join_cut p,ring_join,cut_join]
      simp only [slab_eval a]
    _ = ∫ p,W p ∂dividedLaw G a n b k := by
      have eq := integral_map (f:=W) mp.aemeasurable (by rw [mp.map_eq]; exact wi.aestronglyMeasurable)
      rw [mp.map_eq] at eq
      exact eq.symm
    _ = _ := by
      rw [integral_prod W wi]
      apply integral_congr_ae; filter_upwards with x
      unfold W F
      simp only [integral_const_mul]
      congr 1
      exact integral_fintype_prod_eq_prod (μ:=fun _ : Fin b => middle n a G k)
        (fun i v => evaluated β (fun _ => 1) (seed (x i) (x (finRotate b i)) v))

#print axioms cut_preserving
#print axioms weighted_slabs
end YM.BinningReview
