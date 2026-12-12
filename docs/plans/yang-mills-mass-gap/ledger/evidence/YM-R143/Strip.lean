import Midpoint
import Average
import Paths

/-!
The finite strip inequality for a kernel cut with separated characters
and a common collection of transported columns. The inputs include
the midpoint law and a local telescoping representation for each column.
The geometric attachment of these inputs to Wilson fields is on paper.
-/
set_option autoImplicit false
set_option maxHeartbeats 1000000
noncomputable section
namespace YMR143

open Filter Matrix MeasureTheory
open scoped Classical BigOperators Topology Matrix.Norms.Frobenius ComplexConjugate

variable {α ι : Type*} [Fintype α] [Fintype ι]
variable {S : Type*} [TopologicalSpace S] [CompactSpace S] [SecondCountableTopology S]
  [MeasurableSpace S] [BorelSpace S] {ν : Measure S} [IsFiniteMeasure ν]
  {Ω : Type*} [TopologicalSpace Ω] [CompactSpace Ω]
  [MeasurableSpace Ω] [OpensMeasurableSpace Ω] {P : Measure Ω} [IsProbabilityMeasure P]
  {W : S → Matrix α ι ℂ} {L : S → S → ℝ} {x y : Ω → S} {Y : ℝ}
  {B : Ω → Matrix α ι ℂ} {m : ℕ} {ℓ : ι → ℕ} {ε : ℝ}


theorem strip_bound [Nonempty α] [Nonempty ι]
    (h : Midpoint ν L P x y Y) (hy : 0 < Y)
    (q : Charges ν (fun a => L a a) W)
    (cx : Continuous x) (cb : Continuous B)
    (aligned : ∀ u, gram (B u) = gram (W (y u)))
    (steps : Paths P (W ∘ x) B m ℓ ε) :
    (Fintype.card ι:ℝ) / (Fintype.card α:ℝ) * (max 0 (1-4*second ℓ*(m:ℝ)^4*ε))^2 ≤
      (short ν L)^2 / Y := by
  have ca : Continuous (W ∘ x) := q.fields.comp cx
  have ho : Integrable (fun u => overlap ((W ∘ x) u) (B u)) P :=
    compact_integrable (Complex.continuous_re.comp
      (((gram_cont ca).matrix_mul (gram_cont cb)).matrix_trace))
  have dv (u) (i) : gram (B u) i i = 1 := by rw [aligned u]; exact q.unit _ _
  have low := integrated_overlap (A := W ∘ x) (fun u i => q.unit (x u) i) dv
    (cost_integrable ca cb) ho (total_bound steps ca cb)
  have high := independent_overlap h q
  have eq (u) : overlap ((W ∘ x) u) (B u) = overlap (W (x u)) (W (y u)) := by
    rw [overlap,aligned]
    rfl
  simp_rw [eq] at low
  exact ratio_rule (by positivity) (by positivity) hy high low

theorem residue_obstruction {X Y η : ℝ} (low : 2 * (max 0 (1-12*η))^2 ≤ X^2/Y)
    (hy : 0 < Y) (seed : 50 * X^2 ≤ 53 * Y) :
    (1-Real.sqrt (53/100))/12 ≤ η := by
  have h : X^2/Y ≤ 53/50 := by rw [div_le_div_iff₀ hy (by norm_num : (0:ℝ)<50)]; linarith
  have p : max 0 (1-12*η) ≤ Real.sqrt (53/100) := by
    apply (le_of_sq_le_sq _ (Real.sqrt_nonneg _))
    rw [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 53/100)]
    linarith only [low,h]
  linarith only [le_max_right 0 (1-12*η),p]

#print axioms strip_bound
#print axioms residue_obstruction
end YMR143
end
