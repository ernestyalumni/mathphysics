import Binding
import Fold

/-!
The finite two-color gate follows if the geometric midpoint cut, center
action, common alignment and local increments are realized. These inputs
are explicit on the native full-field and spatial-slice spaces.
-/
set_option autoImplicit false
set_option maxHeartbeats 1000000
noncomputable section
namespace YMR143

open Filter Matrix MeasureTheory
open scoped Classical BigOperators Topology Matrix.Norms.Frobenius ComplexConjugate

open YM YM.Lattice YM.Slice YM.GraphWilson
namespace Wilson

variable {H : Gauge} {β ε : ℝ} {m : ℕ}

/-- The unmarked chain with m-1 interior spatial slices. -/
def kernel (H : Gauge) (β : ℝ) (m : ℕ) (x y : SliceAt H m) : ℝ :=
  (Fold.chain (base H m) (transfer (lengths (cube m) 0) H β) (m-1) x y).re

theorem kernel_cont (H : Gauge) (β : ℝ) (m : ℕ) :
    Continuous (fun p : SliceAt H m × SliceAt H m => kernel H β m p.1 p.2) := by
  let _ : @CompactSpace (SliceAt H m) (MetricSpace.toPseudoMetricSpace
      (α := SliceAt H m)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : CompactSpace (SliceAt H m))
  let _ : @BorelSpace (SliceAt H m) (MetricSpace.toPseudoMetricSpace
      (α := SliceAt H m)).toUniformSpace.toTopologicalSpace (inferInstance : MeasurableSpace _) :=
    (inferInstance : BorelSpace (SliceAt H m))
  let _ : @SecondCountableTopology (SliceAt H m) (MetricSpace.toPseudoMetricSpace
      (α := SliceAt H m)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : SecondCountableTopology (SliceAt H m))
  exact Complex.continuous_re.comp (Fold.chain_cont (base H m)
    (T := transfer (lengths (cube m) 0) H β) (transfer_cont β) (m-1))

theorem kernel_minor (H : Gauge) (hb : 0 ≤ β) (m : ℕ) (x y : SliceAt H m) :
    kernel H β m x y ^ 2 ≤ kernel H β m x x * kernel H β m y y := by
  let _ : @CompactSpace (SliceAt H m) (MetricSpace.toPseudoMetricSpace
      (α := SliceAt H m)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : CompactSpace (SliceAt H m))
  let _ : @BorelSpace (SliceAt H m) (MetricSpace.toPseudoMetricSpace
      (α := SliceAt H m)).toUniformSpace.toTopologicalSpace (inferInstance : MeasurableSpace _) :=
    (inferInstance : BorelSpace (SliceAt H m))
  let _ : @SecondCountableTopology (SliceAt H m) (MetricSpace.toPseudoMetricSpace
      (α := SliceAt H m)).toUniformSpace.toTopologicalSpace :=
    (inferInstance : SecondCountableTopology (SliceAt H m))
  have nn := Fold.chain_nn (base H m)
    (T := transfer (lengths (cube m) 0) H β) (transfer_cont β)
    (torus_positive (lengths (cube m) 0) hb) (m-1)
  exact Fold.real_minor nn x y

/-- The probability identity and the geometric cut are for arbitrary
continuous tests. The price bound enters through individual increments
in Paths. Construction of these objects remains a paper step. -/
structure Model (H : Gauge) (β : ℝ) (m : ℕ) (ε : ℝ) where
  length_pos : 0 < m
  P : Measure (Field H m)
  normalized : IsProbabilityMeasure P
  density : ∀ f : Field H m → ℝ, Continuous f →
    Y H β m * (∫ U, f U ∂P) =
      ∫ U, f U * Real.exp (-β * spaceEnergy U) ∂fullLaw (cube m) H
  diagonal : short (base H m) (kernel H β m) = X H β m
  cut : ∀ F : SliceAt H m × SliceAt H m → ℝ, Continuous F →
    (∫ U, F (first H m U,mid H m U) * Real.exp (-β * spaceEnergy U) ∂fullLaw (cube m) H) =
      ∫ p, F p * kernel H β m p.1 p.2 ^ 2 ∂(base H m).prod (base H m)
  W : SliceAt H m → Matrix Coord Label ℂ
  B : Field H m → Matrix Coord Label ℂ
  phases : Charges (base H m) (fun a => kernel H β m a a) W
  continuous_B : Continuous B
  aligned : ∀ U, gram (B U) = gram (W (mid H m U))
  steps : Paths P (W ∘ first H m) B m count ε

namespace Model
variable (D : Model H β m ε)

theorem midpoint (hb : 0 ≤ β) : Midpoint (base H m) (kernel H β m) D.P (first H m) (mid H m) (Y H β m) := by
  refine ⟨kernel_cont H β m,kernel_minor H hb m,?_⟩
  intro F c
  have h : Continuous (fun U => F (first H m U,mid H m U)) :=
    c.comp ((first_cont H m).prodMk (mid_cont H m))
  exact (D.density _ h).trans (D.cut _ c)

include D in
theorem lower (hb : 0 ≤ β) :
    2 * (max 0 (1 - 12*((m:ℝ)^4*ε)))^2 ≤ (X H β m)^2 / Y H β m := by
  let _ : IsProbabilityMeasure D.P := D.normalized
  have h := strip_bound (D.midpoint hb) (long_pos H β m) D.phases
    (first_cont H m) D.continuous_B D.aligned D.steps
  rw [D.diagonal,count_average] at h
  have ratio : (Fintype.card Label:ℝ) / (Fintype.card Coord:ℝ) = 2 := by
    norm_num [Label,Coord]
  rw [ratio,show 4 * (3:ℝ) * (m:ℝ)^4 * ε = 12*((m:ℝ)^4*ε) by ring] at h
  exact h

include D in
theorem necessary (hb : 0 ≤ β) (seed : 50 * (X H β m)^2 ≤ 53 * Y H β m) :
    (1-Real.sqrt (53/100))/12 ≤ (m:ℝ)^4*ε :=
  residue_obstruction (D.lower hb) (long_pos H β m) seed

end Model

theorem excludes_raw {Γ : Type*} {F : Filter Γ} {b e : Γ → ℝ} {t : Γ → ℕ}
    (late : ∀ᶠ r in F, 0 ≤ b r → Nonempty (Model H (b r) (t r) (e r)))
    (small : ∀ᶠ r in F, (t r:ℝ)^4*e r < (1-Real.sqrt (53/100))/12) :
    ¬ YMR134S.RawSeed F H b t := by
  rw [raw_as_integrals]
  intro seed
  exact seed (by
    filter_upwards [late,small] with r model tiny
    rintro ⟨pos,s⟩
    obtain ⟨D⟩ := model pos
    exact not_le.mpr tiny (D.necessary pos s))

theorem excludes_fast {Γ : Type*} {F : Filter Γ} {b e : Γ → ℝ} {t : Γ → ℕ}
    (late : ∀ᶠ r in F, 0 ≤ b r → Nonempty (Model H (b r) (t r) (e r)))
    (rate : Tendsto (fun r => (t r:ℝ)^4*e r) F (𝓝 0)) :
    ¬ YMR134S.RawSeed F H b t := by
  have root : Real.sqrt (53/100) < 1 := by
    nlinarith [Real.sq_sqrt (show (0:ℝ) ≤ 53/100 by norm_num)]
  have pos : 0 < (1-Real.sqrt (53/100))/12 := by linarith
  exact excludes_raw late (rate.eventually (gt_mem_nhds pos))

#print axioms kernel_cont
#print axioms kernel_minor
#print axioms Model.midpoint
#print axioms Model.lower
#print axioms Model.necessary
#print axioms excludes_raw
#print axioms excludes_fast
end Wilson
end YMR143
end
