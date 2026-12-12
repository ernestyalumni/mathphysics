import Charge

/-!
For each column take a telescoping sum of mixed-plaquette increments.
The same increment may recur. Independence is never needed.
-/
set_option autoImplicit false
set_option maxHeartbeats 1000000
noncomputable section
namespace YMR143

open Filter Matrix MeasureTheory
open scoped Classical BigOperators Topology Matrix.Norms.Frobenius ComplexConjugate

variable {α ι : Type*} [Fintype α] [Fintype ι]
variable {Ω : Type*} [TopologicalSpace Ω] [CompactSpace Ω]
  [MeasurableSpace Ω] [OpensMeasurableSpace Ω]
  {P : Measure Ω} [IsProbabilityMeasure P]
  {A B : Ω → Matrix α ι ℂ} {m : ℕ} {ℓ : ι → ℕ} {ε : ℝ}


def size2 (v : α → ℂ) := ∑ a, ‖v a‖ ^ 2

theorem vector_path {p : ℕ} {v : α → ℂ} (s : Fin p → α → ℂ)
    (tel : ∀ a, v a = ∑ j, s j a) :
    size2 v ≤ (p:ℝ) * ∑ j, size2 (s j) := by
  unfold size2
  rw [Finset.sum_comm (f := fun j a => ‖s j a‖ ^ 2),Finset.mul_sum]
  refine Finset.sum_le_sum fun a _ => ?_
  rw [tel a]
  apply (pow_le_pow_left₀ (norm_nonneg _) (norm_sum_le Finset.univ (fun j => s j a)) 2).trans
  have cs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun _ : Fin p => (1:ℝ))
    (fun j => ‖s j a‖)
  simpa only [one_mul,one_pow,Finset.sum_const,Finset.card_univ,nsmul_eq_mul,mul_one,
    Fintype.card_fin] using cs

/-- The displacement of each column is a sum of increments. The cost
assumption is local to a single increment before any summation. -/
def Paths (P : Measure Ω) (A B : Ω → Matrix α ι ℂ) (m : ℕ) (ℓ : ι → ℕ) (ε : ℝ) : Prop :=
  ∀ i, ∃ s : Fin (2*m^2*ℓ i) → Ω → α → ℂ,
    (∀ u a, A u a i - B u a i = ∑ j, s j u a) ∧
    (∀ j, Integrable (fun u => size2 (s j u)) P) ∧
    ∀ j, (∫ u, size2 (s j u) ∂P) ≤ 2*ε

def column (U V : Matrix α ι ℂ) (i : ι) := size2 fun a => U a i - V a i

theorem sum_column (U V : Matrix α ι ℂ) :
    norm2 (U-V) = ∑ i, column U V i := by
  simp only [norm2,Matrix.sub_apply,column,size2]
  exact Finset.sum_comm

omit [Fintype ι] [CompactSpace Ω] [MeasurableSpace Ω] [OpensMeasurableSpace Ω] in
theorem column_cont (ca : Continuous A) (cb : Continuous B) (i : ι) :
    Continuous (fun u => column (A u) (B u) i) := by
  unfold column size2
  refine continuous_finsetSum _ fun a _ => ?_
  exact (((continuous_apply_apply a i).comp ca).sub ((continuous_apply_apply a i).comp cb)).norm.pow 2

theorem cost_integrable (ca : Continuous A) (cb : Continuous B) :
    Integrable (fun u => norm2 (A u-B u)) P := by
  simp_rw [sum_column]
  exact integrable_finsetSum _ fun i _ => compact_integrable (column_cont ca cb i)

omit [Fintype ι] in
theorem column_bound (path : Paths P A B m ℓ ε) (ca : Continuous A) (cb : Continuous B)
    (i : ι) : (∫ u, column (A u) (B u) i ∂P) ≤ 8*(m:ℝ)^4*ε*(ℓ i:ℝ)^2 := by
  obtain ⟨s,tel,hi,hcost⟩ := path i
  let p := 2*m^2*ℓ i
  have sum : Integrable (fun u => ∑ j, size2 (s j u)) P :=
    integrable_finsetSum _ fun j _ => hi j
  calc
    _ ≤ ∫ u, (p:ℝ) * ∑ j, size2 (s j u) ∂P := by
      apply integral_mono (compact_integrable (column_cont ca cb i)) (sum.const_mul (p:ℝ))
      intro u
      exact vector_path (v := fun a => A u a i - B u a i) (fun j => s j u) (tel u)
    _ ≤ (p:ℝ) * ∑ _j : Fin p, 2*ε := by
      rw [integral_const_mul,integral_finsetSum _ fun j _ => hi j]
      exact mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun j _ => hcost j) (Nat.cast_nonneg _)
    _ = _ := by
      simp only [Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul,p]
      push_cast
      ring

def second (ℓ : ι → ℕ) := (∑ i, (ℓ i:ℝ)^2) / (Fintype.card ι:ℝ)

theorem total_bound [Nonempty ι] (path : Paths P A B m ℓ ε)
    (ca : Continuous A) (cb : Continuous B) :
    (∫ u, norm2 (A u-B u) ∂P) ≤
    2*(Fintype.card ι:ℝ)*(4*second ℓ*(m:ℝ)^4*ε) := by
  simp_rw [sum_column]
  rw [integral_finsetSum _ fun i _ => compact_integrable (column_cont ca cb i)]
  apply (Finset.sum_le_sum fun i _ => column_bound path ca cb i).trans_eq
  rw [← Finset.mul_sum,second]
  have nonzero : (Fintype.card ι:ℝ) ≠ 0 := by positivity
  field_simp
  ring

#print axioms vector_path
#print axioms sum_column
#print axioms column_cont
#print axioms cost_integrable
#print axioms column_bound
#print axioms total_bound
end YMR143
end
