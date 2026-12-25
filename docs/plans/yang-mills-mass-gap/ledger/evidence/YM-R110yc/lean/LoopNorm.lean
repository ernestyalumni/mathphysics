import WinGap
/-!
# YM-R110yc: a number `q` above the largest eigenvalue bounds all powers

* `eig_le`: if the traces of the powers of a kernel are at most `c q ^ (m+2)` for all `m`, or at most `q ^ (m+2)` for one `m`, every
  eigenvalue is at most `q`;
* `form_le`: then `|∫ φ (T^n φ)| ≤ q ^ n ∫ φ²` for every bounded measurable `φ` and every `n`.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x.Loop
open MeasureTheory Filter Topology Set YMR110x YMR110x.Win
open scoped InnerProductSpace ENNReal

section Hilbert
variable {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- An operator with eigenvalues between 0 and `q` has the norm at most `q`. -/
theorem norm_le_q {ι : Type} (b : HilbertBasis ι ℝ E) (T : E →L[ℝ] E) (lam : ι → ℝ) (hb : ∀ j, T (b j) = lam j • b j)
    (hs : (T : E →ₗ[ℝ] E).IsSymmetric) (hpos : ∀ j, 0 ≤ lam j) {q : ℝ} (hq : 0 ≤ q) (hle : ∀ j, lam j ≤ q) (v : E) :
    ‖T v‖ ≤ q * ‖v‖ := by
  have hc : ∀ j, ⟪T v, b j⟫_ℝ = lam j * ⟪v, b j⟫_ℝ := by
    intro j
    have h1 : ⟪T v, b j⟫_ℝ = ⟪v, T (b j)⟫_ℝ := hs v (b j)
    rw [h1, hb, real_inner_smul_right]
  have h1 := b.hasSum_inner_mul_inner (T v) (T v)
  have h2 := (b.hasSum_inner_mul_inner v v).mul_left (q^2)
  have h3 : ∀ j, ⟪T v, b j⟫_ℝ * ⟪b j, T v⟫_ℝ ≤ q^2 * (⟪v, b j⟫_ℝ * ⟪b j, v⟫_ℝ) := by
    intro j
    rw [real_inner_comm (T v) (b j), hc, real_inner_comm v (b j)]
    have h4 : lam j ^ 2 ≤ q^2 := pow_le_pow_left₀ (hpos j) (hle j) 2
    have h5 : 0 ≤ ⟪v, b j⟫_ℝ ^ 2 := sq_nonneg _
    nlinarith [mul_le_mul_of_nonneg_right h4 h5]
  have h6 := hasSum_le h3 h1 h2
  rw [real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq] at h6
  have h7 : 0 ≤ q * ‖v‖ := mul_nonneg hq (norm_nonneg _)
  have h8 : ‖T v‖^2 ≤ (q * ‖v‖)^2 := by rw [mul_pow]; exact h6
  exact (abs_le_of_sq_le_sq' h8 h7).2
end Hilbert

/-- If `x ^ (m+2) ≤ c q ^ (m+2)` for all `m`, then `x ≤ q`. -/
theorem le_of_pows {x q c : ℝ} (hx : 0 ≤ x) (hq : 0 ≤ q) (h : ∀ m : ℕ, x ^ (m+2) ≤ c * q ^ (m+2)) : x ≤ q := by
  rcases hq.eq_or_lt with h0 | h0
  · have h1 : x ^ 2 ≤ c * q ^ 2 := h 0
    rw [← h0, zero_pow two_ne_zero, mul_zero] at h1
    rw [← h0]
    exact ((pow_eq_zero_iff two_ne_zero).1 (le_antisymm h1 (sq_nonneg x))).le
  · by_contra hlt
    rw [not_le] at hlt
    have h1 : 1 < x / q := (one_lt_div h0).2 hlt
    obtain ⟨n, hn⟩ := pow_unbounded_of_one_lt c h1
    have h2 := h n
    have h3 : (x/q)^(n+2) ≤ c := by
      rw [div_pow, div_le_iff₀ (pow_pos h0 _)]; exact h2
    have h4 : (x/q)^n ≤ (x/q)^(n+2) := pow_le_pow_right₀ h1.le (by omega)
    linarith

variable {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {k : Ω → Ω → ℝ} {C : ℝ}

/-- A bound for the traces of the powers of the kernel. -/
def TraceLe (μ : Measure Ω) (k : Ω → Ω → ℝ) (q : ℝ) : Prop :=
  (∃ m : ℕ, loop μ k m ≤ q ^ (m+2)) ∨ ∃ c : ℝ, ∀ m : ℕ, loop μ k m ≤ c * q ^ (m+2)

/-- **The quadratic form of the powers.** -/
theorem form_le [MeasurableSpace.CountablyGenerated Ω] (h : GoodKernel μ k C) {q : ℝ} (hq : 0 ≤ q) (hT : TraceLe μ k q)
    {φ : Ω → ℝ} (hφ : BM φ) (n : ℕ) : |∫ u, φ u * (op μ k)^[n] φ u ∂μ| ≤ q^n * ∫ u, φ u ^ 2 ∂μ := by
  obtain ⟨ι, b, lam, hb, h0, -, hsum⟩ := h.eigen
  have one : ∀ (m : ℕ) (j : ι), lam j ^ (m+2) ≤ loop μ k m := fun m j =>
    le_hasSum (hsum m) j fun i _ => pow_nonneg (h0 i) _
  have hle : ∀ j, lam j ≤ q := by
    intro j
    rcases hT with ⟨m, hm⟩ | ⟨c, hc⟩
    · exact (pow_le_pow_iff_left₀ (h0 j) hq (by omega : m+2 ≠ 0)).1 ((one m j).trans hm)
    · exact le_of_pows (h0 j) hq fun m => (one m j).trans (hc m)
  have h1 := h.iter_BM hφ n
  rw [int_toL hφ h1, h.iter_class hφ n]
  have h2 : ‖(h.opL^n) (toL μ φ)‖ ≤ q^n * ‖toL μ φ‖ :=
    pow_norm_le h.opL hq (norm_le_q b h.opL lam hb h.opL_symm h0 hq hle) n _
  have h3 : ∫ u, φ u ^ 2 ∂μ = ‖toL μ φ‖^2 := by
    rw [← real_inner_self_eq_norm_sq, ← int_toL hφ hφ]
    exact integral_congr_ae (Eventually.of_forall fun u => by change φ u ^ 2 = φ u * φ u; ring)
  rw [h3]
  calc |⟪toL μ φ, (h.opL^n) (toL μ φ)⟫_ℝ| ≤ ‖toL μ φ‖ * ‖(h.opL^n) (toL μ φ)‖ := abs_real_inner_le_norm _ _
    _ ≤ ‖toL μ φ‖ * (q^n * ‖toL μ φ‖) := mul_le_mul_of_nonneg_left h2 (norm_nonneg _)
    _ = q^n * ‖toL μ φ‖^2 := by ring
end YMR110x.Loop
#print axioms YMR110x.Loop.form_le
