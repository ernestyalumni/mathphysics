import Charge

/-!
Compare the long-box overlap to the independent diagonal average,
using a pointwise two-point minor of the real transfer kernel.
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
  {Ω : Type*} [MeasurableSpace Ω] {P : Measure Ω}
  {W : S → Matrix α ι ℂ} {L : S → S → ℝ} {x y : Ω → S} {Y : ℝ}


/-- The first argument is the product spatial Haar measure.
The final identity holds for every continuous endpoint test. -/
structure Midpoint (ν : Measure S) (L : S → S → ℝ) (P : Measure Ω)
    (x y : Ω → S) (Y : ℝ) : Prop where
  cont : Continuous (fun p : S × S => L p.1 p.2)
  minor : ∀ a b : S, L a b ^ 2 ≤ L a a * L b b
  pair : ∀ F : S × S → ℝ, Continuous F →
    Y * (∫ u, F (x u, y u) ∂P) = ∫ p, F p * L p.1 p.2 ^ 2 ∂ν.prod ν

def short (ν : Measure S) (L : S → S → ℝ) := ∫ a, L a a ∂ν

variable (h : Midpoint ν L P x y Y) (q : Charges ν (fun a => L a a) W)

include h in
theorem independent_bound {F : S × S → ℝ} (hf : Continuous F) (nn : ∀ p, 0 ≤ F p) :
    Y * (∫ u, F (x u, y u) ∂P) ≤
    ∫ a, (∫ b, F (a,b) * L b b ∂ν) * L a a ∂ν := by
  have c : Continuous (fun a => L a a) :=
    h.cont.comp (continuous_id.prodMk continuous_id)
  have i : Integrable (fun p : S × S => F p * L p.2 p.2 * L p.1 p.1) (ν.prod ν) :=
    compact_integrable ((hf.mul (c.comp continuous_snd)).mul (c.comp continuous_fst))
  rw [h.pair F hf]
  calc
    _ ≤ ∫ p, F p * L p.2 p.2 * L p.1 p.1 ∂ν.prod ν := by
      apply integral_mono (compact_integrable (hf.mul (h.cont.pow 2))) i
      intro p
      change F p * L p.1 p.2 ^ 2 ≤ F p * L p.2 p.2 * L p.1 p.1
      rw [mul_assoc,mul_comm (L p.2 p.2)]
      exact mul_le_mul_of_nonneg_left (h.minor _ _) (nn p)
    _ = _ := by
      rw [integral_prod _ i]
      simp_rw [integral_mul_const]

include h q in
theorem independent_overlap :
    Y * (∫ u, overlap (W (x u)) (W (y u)) ∂P) ≤
      (Fintype.card ι : ℝ) * (short ν L)^2 := by
  let F := fun p : S × S => overlap (W p.1) (W p.2)
  have cf : Continuous F := by
    have c := gram_cont q.fields
    exact Complex.continuous_re.comp
      (((c.comp continuous_fst).matrix_mul (c.comp continuous_snd)).matrix_trace)
  have ub := independent_bound h cf (fun p => overlap_nn _ _)
  unfold F at ub
  simp_rw [q.single] at ub
  rw [integral_const_mul] at ub
  exact ub.trans_eq (by unfold short; ring)

#print axioms independent_bound
#print axioms independent_overlap
end YMR143
end
