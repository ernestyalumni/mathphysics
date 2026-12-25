import Transfer
import KernelOp
/-!
# YM-R110yg, part 4: the transfer operator of a sector of electric flux

For the box with the sides `(x, y, l, l)`, the coupling `β ≥ 0` and the sector `ε = 1` or `ε = -1`: the operator on `L²` of the fields of one
time slice with the kernel `half (ker β) flip ε` exists.  It is symmetric and compact and has a Hilbert basis of eigenvectors, and the
sum of the `(m+2)`-th powers of its eigenvalues is the partition function of the sector on the box with the time `m + 2`.

This is `spec_half` (`Transfer.lean`) with `kernel_operator` in place of `trace_formula`; it joins `ker_good`, `half_good`, `loop_half` and
`Z_slices`.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open MeasureTheory Filter Topology Set
open scoped InnerProductSpace

variable {β ε : ℝ}

/-- **The transfer operator of the sector `ε`**, with its eigenvalues and the partition functions. -/
theorem sector_operator (hβ : 0 ≤ β) (hε : ε = 1 ∨ ε = -1) (y l : ℕ) [NeZero y] [NeZero l] :
    ∃ T : Lp ℝ 2 (spm ![y, l, l]) →L[ℝ] Lp ℝ 2 (spm ![y, l, l]),
      KernelOp (spm ![y, l, l]) (half (ker β) flip ε) T ∧
      (∀ f g : Lp ℝ 2 (spm ![y, l, l]), ⟪T f, g⟫_ℝ = ⟪f, T g⟫_ℝ) ∧ IsCompactOperator T ∧
      ∃ (ι : Type) (b : HilbertBasis ι ℝ (Lp ℝ 2 (spm ![y, l, l]))) (lam : ι → ℝ),
        (∀ j, T (b j) = lam j • b j) ∧ (∀ j, 0 ≤ lam j) ∧ (Summable fun j => lam j ^ 2) ∧
        ∀ m : ℕ, HasSum (fun j => lam j ^ (m+2)) ((Z (bx (m+2) y l) false β + ε * Z (bx (m+2) y l) true β) / 2) := by
  have h := ker_good (M := ![y, l, l]) hβ
  obtain ⟨T, hT, hs, hc, ι, b, lam, hb, h1, h2, h3⟩ := kernel_operator (half_good h flip_mp flip_flip ker_flip hε)
  refine ⟨T, hT, hs, hc, ι, b, lam, hb, h1, h2, fun m => ?_⟩
  have h4 : (Z (bx (m+2) y l) false β + ε * Z (bx (m+2) y l) true β) / 2 = loop (spm ![y, l, l]) (half (ker β) flip ε) m := by
    rw [loop_half h flip_mp flip_flip ker_flip hε m, Z_sd, Z_sd, Z_slices hβ, Z_slices hβ]; rfl
  rw [h4]; exact h3 m
end YMR110x
#print axioms YMR110x.sector_operator
