import Chronological
import Native

/-!
One finite choice of basis, all source matrices and both shifts. The
spectral premise is exactly YMR134.Margin. The inputs about sources are
estimates on chronological trace ratios in the original matrix basis.
-/
set_option autoImplicit false
set_option maxHeartbeats 600000
noncomputable section
namespace YMR134S

open Matrix Unitary YM.Independent.FiniteTransfer
open scoped Topology BigOperators Classical ComplexOrder

variable {ι : Type*} {s m n : ℕ} {K : MatrixAt s} {q z ε : ℝ}

/-- In particular the ratios used below never rely on division by zero. -/
theorem trace_nonzero (h : YMR134.Margin K m (2*n) q z) : (K^(2*n)).trace ≠ 0 := by
  obtain ⟨U,w,o,L,_,ho,limits,hK,_,_⟩ := h
  have nn : 0 ≤ oddsTail w o (2*n) :=
    Finset.sum_nonneg fun i _ => pow_nonneg (limits i).1 _
  change ((L⁻¹ : ℝ) : ℂ) • K = conjStarAlgAut ℂ _ U (diagHeat w) at hK
  have mass : ((((L⁻¹ : ℝ) : ℂ) • K)^(2*n)).trace =
      ((1 + oddsTail w o (2*n) : ℝ) : ℂ) := by
    rw [hK, normalized_spectral_trace, split_top w o ho]
  intro he
  rw [smul_pow, trace_smul, he, smul_zero] at mass
  exact Complex.ofReal_ne_zero.mpr (by positivity) mass.symm

/-- The upper bound J on the real reflected ratios is fixed independently
of the approximation error. A two-sided estimate is sufficient. -/
structure Controls (D : Slabs ι s m n) (K : MatrixAt s)
    (μ : ι → ℂ) (G : ι → ι → Bool → ℂ) (J : ι → ι → Bool → ℝ) (ε : ℝ) : Prop where
  mean : ∀ i, dist (D.mean K i) (μ i) < ε
  pair : ∀ i j u, dist (D.pair K i j u) (G i j u) < ε
  four : ∀ i j u, (D.four K i j u).re ≤ J i j u

def meanBound (G : ι → ι → Bool → ℂ) (i : ι) := ‖G i i false‖ + 1
def pairBound (J : ι → ι → Bool → ℝ) (i j : ι) (u : Bool) := max 0 (J i j u)

theorem near_bound {x X : ℂ} (tiny : ε ≤ 1) (near : dist x X < ε) : x.re ≤ ‖X‖ + 1 := by
  have h := dist_triangle x X 0
  simp only [dist_zero_right] at h
  linarith [Complex.re_le_norm x]

theorem controls_of_close {D : Slabs ι s m n} (μ : ι → ℂ)
    (G R : ι → ι → Bool → ℂ) (tiny : ε ≤ 1)
    (h₁ : ∀ i, dist (D.mean K i) (μ i) < ε)
    (h₂ : ∀ i j u, dist (D.pair K i j u) (G i j u) < ε)
    (h₄ : ∀ i j u, dist (D.four K i j u) (R i j u) < ε) :
    Controls D K μ G (fun i j u => ‖R i j u‖ + 1) ε :=
  ⟨h₁, h₂, fun i j u => near_bound tiny (h₄ i j u)⟩

theorem error_bound {x v t B : ℝ} (ht : 0 ≤ t) (he : t ≤ ε)
    (h : v ≤ t*x) (hu : x ≤ B) (hb : 0 ≤ B) : v ≤ ε*B :=
  h.trans ((mul_le_mul_of_nonneg_left hu ht).trans (mul_le_mul_of_nonneg_right he hb))

theorem row_from_margin {μ : ι → ℂ} {G : ι → ι → Bool → ℂ} {J : ι → ι → Bool → ℝ}
    (D : Slabs ι s m n) (h : YMR134.Margin K m (2*n) q z)
    (tail : 9*z^2/16 ≤ ε) (tiny : ε ≤ 1) (obs : Controls D K μ G J ε) :
    Nonempty (SourceRow ι μ G (meanBound G) (pairBound J) ε q) := by
  obtain ⟨U,w,o,L,lp,ho,limits,hK,gate,weight⟩ := h
  have nn (i) := (limits i).1
  have low : 0 ≤ oddsTail w o (2*n) :=
    Finset.sum_nonneg fun i _ => pow_nonneg (nn i) _
  have high : oddsTail w o (2*n) ≤ ε := weight.le.trans tail
  have nz : L⁻¹ ≠ 0 := inv_ne_zero lp.ne'
  change ((L⁻¹ : ℝ) : ℂ) • K = conjStarAlgAut ℂ _ U (diagHeat w) at hK
  refine ⟨{ size := s, D := D.coords U L⁻¹, w := w, o := o, t := m,
            weight := ⟨ho,nn,gate⟩, p := D.mean K, pair := D.pair K,
            meanNear := obs.mean, pairNear := obs.pair, meanErr := ?_, pairErr := ?_ }⟩
  · intro i
    exact error_bound low high (D.mean_variance K U L⁻¹ nz w o ho nn hK i)
      (near_bound tiny (obs.pair i i false)) (by unfold meanBound; positivity)
  · intro i j u
    exact error_bound low high (D.pair_variance K U L⁻¹ nz w o ho nn hK i j u)
      ((obs.four i j u).trans (le_max_right _ _)) (le_max_left _ _)

#print axioms trace_nonzero
#print axioms controls_of_close
#print axioms row_from_margin
end YMR134S
end
