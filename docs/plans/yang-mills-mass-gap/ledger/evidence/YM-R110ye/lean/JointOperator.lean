import JointImplies
import OperatorMain
/-!
# YM-R110ye: the transfer operator on the lattices of the joint theorem

`JointPage.lean` speaks about families of numbers whose power sums are the partition functions.  `OperatorPage.lean` (YM-R110yg, by `claude-mac-a`)
has the statements about the operator itself: `OperatorGap` (the transfer operator of a sector on `L²` of a time slice is symmetric, positive and
compact, it has a Hilbert basis of eigenvectors, these numbers are its eigenvalues, the largest one is simple, all others are at most `ρ` times it)
and `OperatorSpectrum` (its spectrum is this eigenvalue `a` and a part of `[0, ρ a]`).

**`joint_operator`** puts the two together.  Its hypotheses are clauses of `TheoremJoint`, word for word, and `0 ≤ β 0`, which one gets with
`β₀ = 0` or any larger `β₀`.  Conclusion: on **every** lattice of the sequence, in both sectors and on every circle of at least 6 units, the
transfer operator has both properties with `ρ = exp (-1.3 / l)`, `l = P * d N`.

This file was written after the registered run of the packet (`audit/`) and is not in its list; it was compiled and checked by itself.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory

/-- **The transfer operator on every lattice of the joint theorem.** -/
theorem joint_operator {a b : ℝ} {P : ℕ} {d : ℕ → ℕ} {β σ : ℕ → ℝ} {μ : ℕ → Measure ZField} (h0 : 0 ≤ β 0) (hd : ∀ N, 3 ^ N ≤ d N)
    (hw : ∀ N, |β N - β 0 - 11 / (3 * Real.pi ^ 2) * Real.log (d N)| ≤ Real.log (d N) / 10 ^ 6)
    (hl : ∀ N, OnLattice a b (P * d N) (β N) (σ N) (μ N)) (N : ℕ) (ε : ℝ) (hε : ε = 1 ∨ ε = -1) (y : ℕ) (hy : 6 * (P * d N) ≤ y) :
    OperatorGap (P * d N) (β N) ε y (Real.exp (-(13/10) / ((P * d N : ℕ) : ℝ))) ∧
      OperatorSpectrum (P * d N) (β N) ε y (Real.exp (-(13/10) / ((P * d N : ℕ) : ℝ))) := by
  have l0 : P * d N ≠ 0 := (Nat.lt_of_lt_of_le Nat.zero_lt_one (tensionBox_side (hl N).flux)).ne'
  have d1 : (1 : ℝ) ≤ d N := by exact_mod_cast (Nat.one_le_pow N 3 (by norm_num)).trans (hd N)
  have b0 : 0 ≤ β N := by
    have h1 := coupling_low (hd N) (hw N)
    have h2 : 0 ≤ Real.log (d N : ℝ) := Real.log_nonneg d1
    linarith
  exact ⟨box_operator _ _ l0 b0 (hl N).box ε hε y hy, box_spectrum _ _ l0 b0 (hl N).box ε hε y hy⟩

end OnePage
#print axioms OnePage.joint_operator
