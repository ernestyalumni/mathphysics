import YM.Slice.Ordered

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.GraphWilson
open Function Set Filter MeasureTheory Analysis Lattice TimeKernel
open scoped Topology BigOperators Matrix.Norms.Frobenius ComplexOrder
variable {S E : Type*} [Fintype E] [Fintype S] {G : Gauge}

def paint (src dst : E → S) (X : E → G.El) (u : S → G.El) : E → G.El := fun e =>
  u (src e)*X e*(u (dst e))⁻¹

def bareStep (β : ℝ) (W : (E → G.El) → ℝ) (X Y : E → G.El) : ℂ :=
  ((W X*Real.exp (-β*∑ e,G.price (X e*(Y e)⁻¹))*W Y:ℝ):ℂ)

def gaugeHeat (src dst : E → S) (β : ℝ) (W : (E → G.El) → ℝ) (X Y : E → G.El) : ℂ :=
  ∫ u,bareStep β W X (paint src dst Y u) ∂(Measure.pi fun _ : S => G.probHaar)

omit [Fintype E] [Fintype S] in
theorem paint_comp (src dst : E → S) (X : E → G.El) (u v : S → G.El) :
    paint src dst (paint src dst X v) u=paint src dst X (u*v) := by
  ext1 e
  simp [paint,mul_assoc]

omit [Fintype S] in
theorem simultaneous_step (src dst : E → S) (β : ℝ) (W : (E → G.El) → ℝ)
    (inv : ∀ X u,W (paint src dst X u)=W X) (X Y : E → G.El) (u : S → G.El) :
    bareStep β W (paint src dst X u) (paint src dst Y u)=bareStep β W X Y := by
  have link (e : E) : G.price (paint src dst X u e*(paint src dst Y u e)⁻¹)=G.price (X e*(Y e)⁻¹) := by
    rw [←G.price_conj (u (src e)) (X e*(Y e)⁻¹)]
    congr 1
    simp [paint,mul_assoc]
  simp only [bareStep,inv,link]

private lemma overlap (G : Gauge) : NNKernel fun (x y : G.El) => (((G.mat x * star (G.mat y)).trace.re : ℝ) : ℂ) := by
  let A (i j : Fin G.repDim) (u : G.El) := (((G.mat u i j).re : ℝ) : ℂ)
  let B (i j : Fin G.repDim) (u : G.El) := (((G.mat u i j).im : ℝ) : ℂ)
  let K (i j : Fin G.repDim) (x y) := star (A i j x)*A i j y+star (B i j x)*B i j y
  have he i j : NNKernel (K i j) := (NNKernel.gram (A i j)).plus (NNKernel.gram (B i j))
  convert NNKernel.adds (fun (i : Fin G.repDim) x y => ∑ j,K i j x y) Finset.univ
    (fun i _ => NNKernel.adds (K i) Finset.univ (fun j _ => he i j)) using 1
  ext1 x; ext1 y
  simp [Matrix.trace,Matrix.mul_apply,Matrix.star_eq_conjTranspose,Complex.mul_re,K,A,B]

theorem bare_positive {β : ℝ} (bp : 0≤β) (W : (E → G.El) → ℝ) : NNKernel (bareStep β W) := by
  let T (X Y : E → G.El) := ∑ e,(G.mat (X e)*star (G.mat (Y e))).trace.re
  have p : NNKernel (fun X Y => (T X Y:ℂ)) := by
    simp_rw [T,Complex.ofReal_sum]
    exact NNKernel.adds (fun (e : E) (X Y : E → G.El) => (((G.mat (X e)*star (G.mat (Y e))).trace.re : ℝ):ℂ)) Finset.univ fun e _ => (overlap G).titled (fun X : E → G.El => X e)
  let c := β/G.repDim
  have cp : 0≤c := div_nonneg bp (by positivity)
  have exp := (p.scaled (show 0≤(c:ℂ) by exact_mod_cast cp)).exp
  let z := Real.exp (-β*Fintype.card E)
  have hp := ((NNKernel.one (X:=E → G.El)).scaled (show 0≤(z:ℂ) by dsimp [z]; positivity)).times
    ((NNKernel.gram (fun X => (W X:ℂ))).times exp)
  convert hp using 1
  funext X Y
  have cost : (∑ e,G.price (X e*(Y e)⁻¹))=Fintype.card E-T X Y/G.repDim := by
    simp [Gauge.price,T,Finset.sum_sub_distrib,Finset.sum_div]
  rw [bareStep,cost,show -β*((Fintype.card E:ℝ)-T X Y/G.repDim) = -β*Fintype.card E+c*T X Y by dsimp [c]; ring,
    Real.exp_add]
  simp [z,Complex.ofReal_exp]
  ring

/-- One temporal gauge per vertex, even when several incident edges share it. -/
theorem graph_step_positive (src dst : E → S) {β : ℝ} (bp : 0≤β) (W : (E → G.El) → ℝ)
    (wc : Continuous W) (inv : ∀ X u,W (paint src dst X u)=W X) :
    NNKernel (gaugeHeat src dst β W) := by
  let μ := Measure.pi fun _ : S => G.probHaar
  let B := bareStep β W
  have eq (X Y : E → G.El) : gaugeHeat src dst β W X Y =
      ∫ u,∫ v,B (paint src dst X u) (paint src dst Y v) ∂μ ∂μ := by
    have inner (u : S → G.El) : (∫ v,B (paint src dst X u) (paint src dst Y v) ∂μ)=gaugeHeat src dst β W X Y := by
      rw [←integral_mul_left_eq_self (μ:=μ) (fun v => B (paint src dst X u) (paint src dst Y v)) u]
      unfold gaugeHeat
      apply integral_congr_ae
      filter_upwards with v
      rw [←paint_comp]
      exact simultaneous_step src dst β W inv X (paint src dst Y v) u
    simp_rw [inner]
    simp [μ]
  rw [show gaugeHeat src dst β W=_ from funext fun x => funext fun y => eq x y]
  letI : @BorelSpace (S → G.El) (MetricSpace.toPseudoMetricSpace (α := S → G.El)).toUniformSpace.toTopologicalSpace (inferInstance : MeasurableSpace _) := (inferInstance : BorelSpace (S → G.El))
  letI : @SecondCountableTopology (S → G.El) (MetricSpace.toPseudoMetricSpace (α := S → G.El)).toUniformSpace.toTopologicalSpace := (inferInstance : SecondCountableTopology (S → G.El))
  letI : @CompactSpace (S → G.El) (MetricSpace.toPseudoMetricSpace (α := S → G.El)).toUniformSpace.toTopologicalSpace := (inferInstance : CompactSpace (S → G.El))
  apply NNKernel.accumulate μ (g:=paint src dst) (bare_positive bp W)
  intro x y
  unfold bareStep paint
  fun_prop

#print axioms paint_comp
#print axioms simultaneous_step
#print axioms bare_positive
#print axioms graph_step_positive
end YM.GraphWilson
end
