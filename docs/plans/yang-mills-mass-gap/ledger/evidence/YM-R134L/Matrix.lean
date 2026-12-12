import Limits

set_option autoImplicit false
set_option maxHeartbeats 1200000

noncomputable section
namespace YMR134
open Real Finset Set Filter
open scoped Topology

/-! A common sequence of sampled finite positive semidefinite kernels
on each transverse box is enough. No choice of a common dimension, common
eigenbasis, top multiplicity or normalization is an input. -/

open Matrix Unitary
open scoped ComplexOrder

abbrev Kernel (ι : Type*) := Matrix ι ι ℂ

def diag {ι : Type*} [DecidableEq ι] (w : ι → ℝ) : Kernel ι :=
  diagonal fun i => (w i : ℂ)

/-- Direct diagonalization as in R42 and R43. -/
theorem psd_trace {ι : Type*} [Fintype ι] [DecidableEq ι]
    {K : Kernel ι} (p : K.PosSemidef) (m : ℕ) :
    (K ^ m).trace = (moment p.isHermitian.eigenvalues m : ℂ) := by
  let U := p.isHermitian.eigenvectorUnitary
  let w := p.isHermitian.eigenvalues
  have dec : K = conjStarAlgAut ℂ _ U (diag w) := p.isHermitian.spectral_theorem
  calc
    _ = ((conjStarAlgAut ℂ _ U (diag w)) ^ m).trace := by rw [←dec]
    _ = ((diag w)^m).trace := by
      rw [← map_pow,conjStarAlgAut_apply,trace_mul_cycle,Unitary.coe_star_mul_self,one_mul]
    _ = _ := by
      simp only [diag,diagonal_pow,trace_diagonal,Pi.pow_apply,← Complex.ofReal_pow,
        ← Complex.ofReal_sum]
      rfl

structure Samples (f : ℕ → ℝ) where
  size : ℕ → ℕ
  K : (q : ℕ) → Kernel (Fin (size q))
  psd : ∀ q, (K q).PosSemidef
  tends : ∀ t : ℕ, 0 < t →
    Tendsto (fun q => (((K q)^t).trace).re) atTop (𝓝 (f t))

def Transfers (Z : BoxLog) : Prop :=
  ∀ b c d : ℕ, 0 < b → 0 < c → 0 < d → Nonempty (Samples (axis Z b c d))

def PositiveBoxes (Z : BoxLog) : Prop :=
  ∀ a b c d : ℕ, 0 < a → 0 < b → 0 < c → 0 < d → 0 < Z a b c d

def logBox (Z : BoxLog) : BoxLog := fun a b c d => log (Z a b c d)

variable {Z : BoxLog}

theorem Symmetry.logBox (S : Symmetry Z) : Symmetry (YMR134.logBox Z) := by
  constructor
  · intro a b c d ha hb hc hd
    exact congrArg Real.log (S.swap a b c d ha hb hc hd)
  · intro a b c d ha hb hc hd
    exact congrArg Real.log (S.cycle a b c d ha hb hc hd)

theorem Samples.moments {f : ℕ → ℝ} (Q : Samples f) (pos : ∀ k, 0 < k → 0 < f k) :
    MomentLimit (fun t => log (f t)) := by
  refine ⟨Q.size, fun q => (Q.psd q).isHermitian.eigenvalues,
    fun q => (Q.psd q).eigenvalues_nonneg, ?_⟩
  intro k hk
  rw [Real.exp_log (pos k hk)]
  simpa only [psd_trace (Q.psd _) _,Complex.ofReal_re] using Q.tends k hk

theorem Transfers.moments (T : Transfers Z) (p : PositiveBoxes Z) :
    AxisMoments (logBox Z) := by
  intro b c d hb hc hd
  obtain ⟨Q⟩ := T b c d hb hc hd
  exact Q.moments (fun a ha => p a b c d ha hb hc hd)

/-- All-integer growth at fixed coupling from the positive transfer and
permutation hypotheses, with the actual partition values. -/
theorem psd_growth (p : PositiveBoxes Z) (S : Symmetry Z) (T : Transfers Z)
    {m n : ℕ} (hm : 128 ≤ m) (hmn : m ≤ n)
    (seed : 2 * log (Z m (2*m) (2*m) (2*m)) - log (Z (2*m) (2*m) (2*m) (2*m)) ≤ 1/18) :
    17 * (2 * log (Z n (2*n) (2*n) (2*n)) - log (Z (2*n) (2*n) (2*n) (2*n))) ≤
      (17 * (2 * log (Z m (2*m) (2*m) (2*m)) -
        log (Z (2*m) (2*m) (2*m) (2*m)))) ^ ((n : ℝ) / m) :=
  rectangle_growth classic S.logBox (T.moments p) hm hmn seed

/-- Large-volume growth at fixed coupling from the positive transfer and
permutation hypotheses, with the actual partition values. -/
theorem psd_growth_wide (p : PositiveBoxes Z) (S : Symmetry Z) (T : Transfers Z)
    {m n : ℕ} (hm : 512 ≤ m) (hmn : m ≤ n)
    (seed : 2 * log (Z m (2*m) (2*m) (2*m)) - log (Z (2*m) (2*m) (2*m) (2*m)) ≤ 1/17) :
    (1699/100) * (2 * log (Z n (2*n) (2*n) (2*n)) - log (Z (2*n) (2*n) (2*n) (2*n))) ≤
      ((1699/100) * (2 * log (Z m (2*m) (2*m) (2*m)) -
        log (Z (2*m) (2*m) (2*m) (2*m)))) ^ ((n : ℝ) / m) :=
  rectangle_growth wide S.logBox (T.moments p) hm hmn seed

#print axioms psd_growth_wide
#print axioms psd_trace
#print axioms psd_growth

end YMR134
end
