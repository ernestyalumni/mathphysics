import OperatorCheck
import SectorOp
import OpSpectrum
import InfiniteDecay
/-!
# YM-R110yg: the transfer operator on `L²` of a time slice, the proofs

* `sector_gap`: on a lattice with `OneBox`, for a sector and a circle `y ≥ 6 l`: the operator of `sector_operator`, the family of its
  eigenvalues as a family of `Reads`, the gap from `gap_of_cost`, and the consequences for the operator (`pos_of_basis`, `simple_top`,
  `gap_norm`).
* **`box_operator : BoxOperator`** and **`box_spectrum : BoxSpectrum`**, the two statements of `OperatorPage.lean`.

Nothing is estimated here.  The partition function of the box with the time 2 is positive because `OneBox` gives the strip of the
criterion (`strip_of_box`); so the operator has an eigenvalue that is not zero, and the largest one exists (`top_exists`).
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory
open scoped InnerProductSpace

variable {l : ℕ} {β : ℝ}

/-- The transfer operator of a sector on a lattice with `OneBox`: everything that `OperatorGap` says. -/
theorem sector_gap (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) {ε : ℝ} (hε : ε = 1 ∨ ε = -1) {y : ℕ} (hy : 6 * l ≤ y)
    [NeZero y] [NeZero l] :
    ∃ T : Lp ℝ 2 (sliceMeasure y l) →L[ℝ] Lp ℝ 2 (sliceMeasure y l),
      IsKernelOp (sliceMeasure y l) (sectorKernel (y := y) (l := l) β ε) T ∧
      (∀ f g : Lp ℝ 2 (sliceMeasure y l), ⟪T f, g⟫_ℝ = ⟪f, T g⟫_ℝ) ∧
      (∀ f : Lp ℝ 2 (sliceMeasure y l), 0 ≤ ⟪f, T f⟫_ℝ) ∧
      IsCompactOperator T ∧
      ∃ (ι : Type) (b : HilbertBasis ι ℝ (Lp ℝ 2 (sliceMeasure y l))) (lam : ι → ℝ) (top : ι),
        (∀ j, T (b j) = lam j • b j) ∧
        Reads (Abox l ε β) y lam top ∧
        (∀ j, j ≠ top → lam j ≤ Real.exp (-(13/10) / l) * lam top) ∧
        (∀ f : Lp ℝ 2 (sliceMeasure y l), T f = lam top • f → f = ⟪b top, f⟫_ℝ • b top) ∧
        ∀ f : Lp ℝ 2 (sliceMeasure y l), ⟪b top, f⟫_ℝ = 0 → ‖T f‖ ≤ Real.exp (-(13/10) / l) * lam top * ‖f‖ := by
  obtain ⟨T, hT, hs, hc, ι, b, lam, hb, h1, h2, h3⟩ := YMR110x.sector_operator hβ hε y l
  obtain ⟨hS, hk⟩ := strip_of_box hl hβ hbox hε
  have hl1 : 1 ≤ l := Nat.one_le_iff_ne_zero.2 hl
  have hy2 : 2 ≤ y := by omega
  -- the partition functions of the sector are the sums of the powers of the eigenvalues
  have h3' : ∀ x, 2 ≤ x → HasSum (fun j => lam j ^ x) (YMR110x.Abox l ε β x y) := by
    intro x hx
    obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hx
    rw [YMR110x.Abox_eq]; exact h3 m
  -- the partition function of the box with the time 2 is positive
  obtain ⟨ι', lam', top', hr'⟩ := hS.spec y hy2
  have hpos : 0 < YMR110x.Abox l ε β 2 y := by
    rw [hr'.2 2 le_rfl]
    exact lt_of_lt_of_le (pow_pos hr'.1.top_pos 2) (le_hasSum hr'.1.summable.hasSum top' fun i _ => sq_nonneg (lam' i))
  -- so one eigenvalue is not zero, and there is a largest one
  obtain ⟨j0, hj0⟩ : ∃ j, lam j ≠ 0 := by
    by_contra hc0
    push Not at hc0
    have h4 : (fun j => lam j ^ 2) = fun _ => (0:ℝ) := funext fun j => by rw [hc0 j]; norm_num
    have h5 := h3' 2 le_rfl
    rw [h4] at h5
    exact hpos.ne' (h5.unique hasSum_zero)
  obtain ⟨top, ht⟩ := YMR110x.top_exists h1 h2 hj0
  have hr : YMR110x.Reads (YMR110x.Abox l ε β) y lam top := ⟨ht, fun x hx => (h3' x hx).tsum_eq.symm⟩
  -- the gap
  have hgap : ∀ j, j ≠ top → lam j ≤ Real.exp (-(13/10) / l) * lam top := fun j hj =>
    YMR110x.gap_of_cost hS hl1 hk hy hr hj
  have hρ0 : 0 ≤ Real.exp (-(13/10) / (l:ℝ)) * lam top := mul_nonneg (Real.exp_pos _).le ht.top_pos.le
  have hlt : ∀ j, j ≠ top → lam j < lam top := fun j hj =>
    lt_of_le_of_lt (hgap j hj) (by nlinarith [rate_lt_one hl, ht.top_pos])
  exact ⟨T, hT, hs, fun f => YMR110x.pos_of_basis b hs hb h1 f, hc, ι, b, lam, top, hb, (reads_iff _ _ _ _).2 hr, hgap,
    fun f hf => YMR110x.simple_top b hs hb hlt hf, fun f hf => YMR110x.gap_norm b hs hb h1 hρ0 hgap hf⟩

/-- **The transfer operator has a simple largest eigenvalue and the gap `exp (-1.3 / l)`**, on every lattice with `OneBox`. -/
theorem box_operator : BoxOperator := by
  unfold BoxOperator
  intro l β hl hβ hbox ε hε y hy
  have hy0 : y ≠ 0 := by
    have hl1 : 1 ≤ l := Nat.one_le_iff_ne_zero.2 hl
    omega
  haveI : NeZero l := ⟨hl⟩
  haveI : NeZero y := ⟨hy0⟩
  unfold OperatorGap
  exact ⟨hl, hy0, sector_gap hl hβ hbox hε hy⟩

/-- **The spectrum of the transfer operator**: a simple eigenvalue `a > 0`, and nothing else above `exp (-1.3 / l) a`. -/
theorem box_spectrum : BoxSpectrum := by
  unfold BoxSpectrum
  intro l β hl hβ hbox ε hε y hy
  have hy0 : y ≠ 0 := by
    have hl1 : 1 ≤ l := Nat.one_le_iff_ne_zero.2 hl
    omega
  haveI : NeZero l := ⟨hl⟩
  haveI : NeZero y := ⟨hy0⟩
  obtain ⟨T, hT, hs, hp, hc, ι, b, lam, top, hb, hr, hgap, hsimple, hnorm⟩ := sector_gap hl hβ hbox hε hy
  have ht0 : 0 < lam top := hr.1.1
  unfold OperatorSpectrum
  refine ⟨hl, hy0, ⟨T, hT⟩, fun T' hT' => ?_⟩
  have e : T' = T := YMR110x.KernelOp.unique ((isKernelOp_iff _ _ _).1 hT') ((isKernelOp_iff _ _ _).1 hT)
  rw [e]
  refine ⟨lam top, b top, ht0, ?_, hb top, fun f hf => ⟨_, hsimple f hf⟩, ?_⟩
  · intro h0
    have h1 := b.orthonormal.1 top
    rw [h0, norm_zero] at h1
    exact zero_ne_one h1
  · exact YMR110x.spectrum_subset b hc hs hb hr.1.2.1 (mul_nonneg (Real.exp_pos _).le ht0.le) hgap
end OnePage
#print axioms OnePage.box_operator
#print axioms OnePage.box_spectrum
