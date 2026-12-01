import BoxBounds
import Mathlib.Probability.Moments.SubGaussian

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Set Function Filter MeasureTheory ProbabilityTheory Lattice
open scoped Topology BigOperators Classical NNReal
variable {G : Gauge}

theorem edge_mean {V : Type*} [Fintype V] (src dst : V) (different : src≠dst) (X Y : G.El) :
    (∫ u : V → G.El,G.price (X*u dst*Y⁻¹*(u src)⁻¹) ∂Measure.pi (fun _ => G.probHaar))=
      ∫ g,G.price g ∂G.probHaar := by
  let μ := Measure.pi fun _ : V => G.probHaar
  let p := fun u : V → G.El => (u src,u dst)
  let f := fun v : G.El × G.El => G.price (X*v.2*Y⁻¹*v.1⁻¹)
  have fc : Continuous f := by unfold f; fun_prop
  have fi := fc.integrable_of_hasCompactSupport (μ:=G.probHaar.prod G.probHaar) (HasCompactSupport.of_compactSpace _)
  have indep := iIndepFun_pi (μ:=fun _ : V => G.probHaar) (X:=fun _ => id) (fun _ => aemeasurable_id)
  have pair := (indep.indepFun different).map_prod_eq_prod_map_map (measurable_pi_apply src).aemeasurable (measurable_pi_apply dst).aemeasurable
  change μ.map p=(μ.map (fun u => u src)).prod (μ.map (fun u => u dst)) at pair
  rw [(measurePreserving_eval (fun _ : V => G.probHaar) src).map_eq,(measurePreserving_eval (fun _ : V => G.probHaar) dst).map_eq] at pair
  have mp : AEMeasurable p μ := by unfold p; fun_prop
  have pull := integral_map (f:=f) mp (by rw [pair]; exact fi.aestronglyMeasurable)
  rw [pair,integral_prod _ fi] at pull
  change (∫ u,f (p u) ∂μ)=_
  rw [←pull]
  have inner (u : G.El) : (∫ v,f (u,v) ∂G.probHaar)=∫ g,G.price g ∂G.probHaar := by
    unfold f
    calc
      _=∫ v,G.price (v*(Y⁻¹*u⁻¹)) ∂G.probHaar := by
        simpa only [mul_assoc] using integral_mul_left_eq_self (μ:=G.probHaar) (fun v => G.price (v*(Y⁻¹*u⁻¹))) X
      _=_ := integral_mul_right_eq_self _ _
  simp [inner]

theorem across_mean {I : Type*} [Fintype I] [LinearOrder I] {d : I → Side}
    (free : ∀ e : Spatial d,e.1≠dest e) (X Y : Spatial d → G.El) :
    (∫ u,priceAcross X Y u ∂vertexLaw d G)=Fintype.card (Spatial d)*(∫ g,G.price g ∂G.probHaar) := by
  unfold priceAcross
  rw [integral_finsetSum]
  · simp only [edge_mean _ _ (free _)]; simp
  · intro e _
    apply Continuous.integrable_of_hasCompactSupport _ (HasCompactSupport.of_compactSpace _)
    fun_prop

theorem centered_budget {Ω : Type*} [MeasurableSpace Ω] (μ : Measure Ω) [IsProbabilityMeasure μ]
    (S : Ω → ℝ) (hs : AEMeasurable S μ) {E : ℝ} (ep : 0≤E) (bounds : ∀ x,S x∈Icc 0 (2*E)) (β : ℝ) :
    let m := ∫ x,S x ∂μ
    Real.exp (-β*m)≤(∫ x,Real.exp (-β*S x) ∂μ) ∧
      (∫ x,Real.exp (-β*S x) ∂μ)≤Real.exp (-β*m)*Real.exp ((β*E)^2/2) := by
  let m := ∫ x,S x ∂μ
  let D := fun x => S x-m
  have h := hasSubgaussianMGF_of_mem_Icc (μ:=μ) hs (Eventually.of_forall bounds)
  have hi := h.integrable_exp_mul (-β)
  have upper := h.mgf_le (-β)
  change (∫ x,Real.exp (-β*D x) ∂μ)≤_ at upper
  have width : ((↑((‖2*E-0‖₊/2)^2 : ℝ≥0):ℝ))=E^2 := by
    simp [Real.norm_eq_abs,abs_of_nonneg ep]
  rw [width] at upper
  have sint := Integrable.of_mem_Icc 0 (2*E) hs (Eventually.of_forall bounds)
  have di : Integrable D μ := sint.sub (integrable_const m)
  have mean : (∫ x,(-β)*D x+1 ∂μ)=1 := by
    rw [integral_add (di.const_mul (-β)) (integrable_const _),integral_const_mul]
    simp [D,integral_sub sint (integrable_const m),m]
  have lower : 1≤∫ x,Real.exp (-β*D x) ∂μ := by
    rw [←mean]
    exact integral_mono (((sint.sub (integrable_const m)).const_mul _).add (integrable_const _)) hi
      (fun x => Real.add_one_le_exp _)
  have split : (∫ x,Real.exp (-β*S x) ∂μ)=Real.exp (-β*m)*(∫ x,Real.exp (-β*D x) ∂μ) := by
    rw [←integral_const_mul]
    apply integral_congr_ae
    filter_upwards with x
    rw [←Real.exp_add]; congr 1; unfold D; ring
  change Real.exp (-β*m)≤_ ∧ _≤_
  rw [split]
  constructor
  · simpa using mul_le_mul_of_nonneg_left lower (Real.exp_pos (-β*m)).le
  · apply mul_le_mul_of_nonneg_left _ (Real.exp_pos (-β*m)).le
    rw [show (β*E)^2/2=E^2*(-β)^2/2 by ring]
    exact upper

#print axioms edge_mean
#print axioms across_mean
#print axioms centered_budget
end YM.GraphWilson
end
