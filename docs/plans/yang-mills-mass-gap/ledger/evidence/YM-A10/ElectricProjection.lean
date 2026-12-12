import ElectricRemainder
import OrbitSeparation

/-!
Project a positive kernel depending on the electric score to the vertex
gauge quotient. Projection and simultaneous seam invariance preserve
the inequality given by the two labels of an orbit.
-/
set_option autoImplicit false
set_option maxHeartbeats 700000
noncomputable section
namespace YM.GraphWilson.Seam
open Function Filter Set MeasureTheory YM.Lattice Analysis
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ComplexOrder

variable {G : Gauge} {I : Type*} [Fintype I] [LinearOrder I] {d : I → Side}

def ceiling (d : I → Side) : ℝ := 2 * Fintype.card (Spatial d)

def reward (X Y : Spatial d → G.El) (u : Vertex d → G.El) :=
  ceiling d - priceAcross X Y u

theorem score_paint (X Y : Spatial d → G.El) (u : Vertex d → G.El) :
    score X (paint Prod.fst dest Y u) = reward X Y u := by
  simp [score, reward, ceiling, priceAcross, paint, mul_assoc, Finset.sum_sub_distrib, mul_comm]

theorem score_both (X Y : Spatial d → G.El) (u : Vertex d → G.El) :
    score (paint Prod.fst dest X u) (paint Prod.fst dest Y u) = score X Y := by
  refine Finset.sum_congr rfl fun e _ => ?_
  rw [← G.price_conj (u e.1) (X e * (Y e)⁻¹)]
  simp [paint, mul_assoc]

theorem reward_nonneg (X Y : Spatial d → G.El) (u : Vertex d → G.El) : 0 ≤ reward X Y u := by
  rw [← score_paint]
  exact score_nonneg _ _

theorem reward_cont (X Y : Spatial d → G.El) : Continuous (reward X Y) := by
  unfold reward priceAcross
  fun_prop

def averaged (F : ℝ → ℝ) (X Y : Spatial d → G.El) :=
  ∫ u, F (reward X Y u) ∂vertexLaw d G

theorem average_flip (a : Minus G) (k : I) (F : ℝ → ℝ) (X Y : Spatial d → G.El) :
    averaged F (flip a k X) (flip a k Y) = averaged F X Y := by
  simp only [averaged, reward, flip_across]

theorem averaging_identity (F : ℝ → ℝ) (X Y : Spatial d → G.El) :
    (averaged F X Y : ℂ) =
      ∫ u, ∫ v, (F (score (paint Prod.fst dest X u) (paint Prod.fst dest Y v)) : ℂ)
      ∂vertexLaw d G ∂vertexLaw d G := by
  have row (u : Vertex d → G.El) :
      (∫ v, (F (score (paint Prod.fst dest X u) (paint Prod.fst dest Y v)) : ℂ) ∂vertexLaw d G) =
        (averaged F X Y : ℂ) := by
    rw [← integral_mul_left_eq_self (μ := vertexLaw d G)
      (fun v => (F (score (paint Prod.fst dest X u) (paint Prod.fst dest Y v)) : ℂ)) u]
    unfold averaged
    rw [← integral_complex_ofReal]
    apply integral_congr_ae
    filter_upwards with v
    rw [← paint_comp, score_both, score_paint]
  simp_rw [row]
  simp

theorem averaged_positive (G : Gauge) (d : I → Side) (F : ℝ → ℝ) (hf : Continuous F)
    (h : NNKernel (fun X Y : Spatial d → G.El => (F (score X Y) : ℂ))) :
    NNKernel fun X Y : Spatial d → G.El => (averaged F X Y : ℂ) := by
  simp_rw [averaging_identity]
  let : @BorelSpace (Vertex d → G.El)
      (MetricSpace.toPseudoMetricSpace (α := Vertex d → G.El)).toUniformSpace.toTopologicalSpace
      (inferInstance : MeasurableSpace _) := (inferInstance : BorelSpace (Vertex d → G.El))
  let : @CompactSpace (Vertex d → G.El)
      (MetricSpace.toPseudoMetricSpace (α := Vertex d → G.El)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : CompactSpace (Vertex d → G.El))
  let : @SecondCountableTopology (Vertex d → G.El)
      (MetricSpace.toPseudoMetricSpace (α := Vertex d → G.El)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : SecondCountableTopology (Vertex d → G.El))
  apply NNKernel.accumulate (vertexLaw d G) (g := paint Prod.fst dest) h
  intro X Y
  unfold score paint
  fun_prop

private theorem pair_order {A : Type*} (B : A → A → ℝ)
    (h : NNKernel (fun x y => (B x y : ℂ))) (x y : A)
    (h1 : B y y = B x x) (h2 : B x y = B y x) :
    B y x ≤ B x x := by
  have hq := (Complex.nonneg_iff.mp (h.positivity ![x,y] ![1,-1])).1
  simp [Fin.sum_univ_two, h1, h2] at hq
  linarith

theorem average_order (a : Minus G) (k : I) (d : I → Side) (F : ℝ → ℝ) (hf : Continuous F)
    (h : NNKernel (fun X Y : Spatial d → G.El => (F (score X Y) : ℂ))) :
    averaged F (flip a k (1 : Spatial d → G.El)) 1 ≤ averaged F (1 : Spatial d → G.El) 1 := by
  refine pair_order (averaged F) (averaged_positive G d F hf h) _ _ (average_flip a k F _ _) ?_
  simpa only [flip_involutive a k _] using
    (average_flip a k F (flip a k (1 : Spatial d → G.El)) 1)

theorem strict_moment (a : Minus G) (k : I) (d : I → Side) :
    ∃ n : ℕ, averaged (fun r => r ^ n) (flip a k (1 : Spatial d → G.El)) 1 <
      averaged (fun r => r ^ n) (1 : Spatial d → G.El) 1 := by
  let : Measure.IsHaarMeasure (vertexLaw d G) := by constructor
  apply moment_of_max (vertexLaw d G) (reward 1 1) (reward (flip a k 1) 1)
    (reward_cont _ _) (reward_cont _ _) (reward_nonneg _ _) (reward_nonneg _ _) 1
  intro u
  simp only [reward]
  have h0 : priceAcross (1 : Spatial d → G.El) 1 1 = 0 := by simp [priceAcross]
  rw [h0, sub_zero]
  exact sub_lt_self _ (separated a k u)

#print axioms averaging_identity
#print axioms average_order
#print axioms strict_moment
end YM.GraphWilson.Seam
end
