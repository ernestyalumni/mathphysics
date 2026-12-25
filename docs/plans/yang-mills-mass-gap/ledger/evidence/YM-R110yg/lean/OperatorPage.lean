import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.Analysis.InnerProductSpace.l2Space
import Mathlib.Analysis.Normed.Operator.Compact.Basic
import Mathlib.Algebra.Algebra.Spectrum.Basic
import InfinitePage
/-!
# YM-R110yg: the transfer operator on `L²` of a time slice, the statement on one page

This page continues `OnePage.lean`, `ClusterPage.lean` (`Place`) and `InfinitePage.lean` (`OneBox`) and uses their definitions.

In all earlier pages the "eigenvalues of the transfer matrix" are families of numbers whose power sums are the partition functions
(`Reads`), and no operator occurs.  This page states the theorem about the operator itself.

* `SliceField y l`: the links inside one time slice of the box `(x, y, l, l)`;  `sliceMeasure y l`: Haar measure on them, total mass 1.
* `transferKernel β V W`: the kernel of the transfer matrix between the slices `V` and `W`: the square roots of the weights of the plaquettes
  inside the two slices, times the integral over the links between the slices of the weight of the plaquettes between them.
* `centerFlip`: the center symmetry of the direction 1;  `sectorKernel β ε`: the kernel of the transfer matrix in the sector `ε = 1` (no
  electric flux in the direction 1) or `ε = -1` (one unit of flux).
* `IsKernelOp μ k T`: `T` is the operator with the kernel `k` on `L²(μ)`.  There is at most one.
* `OperatorGap l β ε y ρ`: the operator `T` of the sector exists; it is symmetric, positive and compact; it has a Hilbert basis of
  eigenvectors whose eigenvalues `lam` are a family of the kind `Reads (Abox l ε β) y lam top`; all `lam j` with `j ≠ top` are at most
  `ρ * lam top`; the eigenvalue `lam top` is simple; and `‖T f‖ ≤ ρ * lam top * ‖f‖` for `f` orthogonal to the eigenvector of `top`.
* `OperatorSpectrum l β ε y ρ`: for the operator `T` of the sector there is a simple eigenvalue `a > 0`, and every other point of the
  spectrum of `T` lies in `[0, ρ a]`.
* `BoxOperator`, `BoxSpectrum`: both hold with `ρ = exp (-1.3 / l)` on every circle `y ≥ 6 l` of a lattice with `OneBox l β`.  These are
  statements about one lattice; with `OneBox` on every lattice of a sequence (small-torus theorem, joint theorem) they hold on each of them.

**What the statements do not say.**
* Nothing new about the theory.  It is the gap of the small-torus theorem in the language of operators: the two small directions stay a
  torus of side `l` with a twist, and the gap comes from this twist.  Nothing is said about `ℝ⁴`.
* `T` acts on all square integrable functions of the links of a slice, gauge invariant or not.
* The operator of the sector `ε` vanishes on the functions of the other sector.  So `0` belongs to its spectrum, and "every other point
  of the spectrum" includes `0`.
* Nothing about the limit of zero lattice spacing.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory
open scoped InnerProductSpace

/-- The matrix `-1`. -/
def minusOne : SU2 := ⟨-1, by
  rw [Matrix.mem_specialUnitaryGroup_iff, Matrix.mem_unitaryGroup_iff]
  constructor
  · simp
  · rw [Matrix.det_neg]; simp⟩

section Slice
variable {y l : ℕ}

/-- The links inside one time slice: a matrix for every link `(s, i)`, the link from the place `s` in the direction `i` of the slice.
The directions 0, 1, 2 of the slice are the directions 1, 2, 3 of the box. -/
abbrev SliceField (y l : ℕ) := Place y l × Fin 3 → SU2

/-- The unit vector of the slice in the direction `i`. -/
def sliceStep (i : Fin 3) : Place y l := Pi.single i 1

/-- The product of the four matrices around the plaquette of the slice at `s` in the plane `(i, j)`. -/
def slicePlaq (V : SliceField y l) (s : Place y l) (i j : Fin 3) : SU2 :=
  V (s,i) * V (s + sliceStep i, j) * (V (s + sliceStep j, i))⁻¹ * (V (s,j))⁻¹

/-- The twist of the small torus, whose two directions are the directions 1 and 2 of the slice. -/
def sliceSign (s : Place y l) (i j : Fin 3) : ℝ := if i = 1 ∧ j = 2 ∧ s 1 = -1 ∧ s 2 = -1 then -1 else 1

/-- The gauge transformation of a slice by `g`. -/
def sliceGauge (g : Place y l → SU2) (V : SliceField y l) : SliceField y l := fun p => g p.1 * V p * (g (p.1 + sliceStep p.2))⁻¹

/-- The center symmetry of the direction 1 of the box, which is the direction 0 of the slice: it changes the sign of the links of this
direction that leave the layer `x₁ = -1`. -/
def centerFlip (V : SliceField y l) : SliceField y l :=
  (fun p => if p.2 = 0 ∧ p.1 0 = -1 then minusOne else 1 : SliceField y l) * V

/-- The sides of a slice are not zero. -/
instance place_ne (y l : ℕ) [hy : NeZero y] [hl : NeZero l] (i : Fin 3) : NeZero ((![y, l, l] : Fin 3 → ℕ) i) := by
  fin_cases i
  · exact hy
  · exact hl
  · exact hl

variable [NeZero y] [NeZero l]

/-- The plaquettes inside a slice: the part of the action of one slice that contains no link between two slices. -/
def inside (V : SliceField y l) : ℝ :=
  ∑ s : Place y l, ∑ i, ∑ j, if i < j then 1 - sliceSign s i j * a0 (slicePlaq V s i j) else 0

/-- The plaquettes between the slices `V` and `W`, when every link between the two slices is the unit matrix. -/
def between (V W : SliceField y l) : ℝ := ∑ p : Place y l × Fin 3, (1 - a0 (W p * (V p)⁻¹))

/-- Haar measure on the fields of a slice, with the total mass 1. -/
def sliceMeasure (y l : ℕ) [NeZero y] [NeZero l] : Measure (SliceField y l) := Measure.pi fun _ => haar

/-- **The kernel of the transfer matrix.**  The links between two slices are integrated; they act on the second slice as a gauge
transformation. -/
def transferKernel (β : ℝ) (V W : SliceField y l) : ℝ :=
  Real.exp (-(β/2) * inside V) * Real.exp (-(β/2) * inside W) *
    ∫ g : Place y l → SU2, Real.exp (-β * between V (sliceGauge g W)) ∂(Measure.pi fun _ => haar)

/-- The kernel of the transfer matrix in the sector `ε = 1` or `ε = -1` of electric flux in the direction 1. -/
def sectorKernel (β ε : ℝ) (V W : SliceField y l) : ℝ := (transferKernel β V W + ε * transferKernel β V (centerFlip W)) / 2

end Slice

/-- `T` is the operator with the kernel `k` on the square integrable functions: `(T f) u = ∫ k u v * f v` for almost every `u`.
(An element of `Lp ℝ 2 μ` is a class of functions that agree almost everywhere.  Two operators with this property are equal.) -/
def IsKernelOp {Ω : Type} [MeasurableSpace Ω] (μ : Measure Ω) (k : Ω → Ω → ℝ) (T : Lp ℝ 2 μ →L[ℝ] Lp ℝ 2 μ) : Prop :=
  ∀ f : Lp ℝ 2 μ, T f =ᵐ[μ] fun u => ∫ v, k u v * f v ∂μ

/-- **The transfer operator of the sector `ε` on the circle `y` has a simple largest eigenvalue and the gap `ρ`.**  `lam j` are its
eigenvalues with multiplicity, `b j` the eigenvectors, `top` the index of the largest eigenvalue. -/
def OperatorGap (l : ℕ) (β ε : ℝ) (y : ℕ) (ρ : ℝ) : Prop :=
  ∃ (hl : l ≠ 0) (hy : y ≠ 0),
    haveI : NeZero l := ⟨hl⟩
    haveI : NeZero y := ⟨hy⟩
    ∃ T : Lp ℝ 2 (sliceMeasure y l) →L[ℝ] Lp ℝ 2 (sliceMeasure y l),
      IsKernelOp (sliceMeasure y l) (sectorKernel (y := y) (l := l) β ε) T ∧
      (∀ f g : Lp ℝ 2 (sliceMeasure y l), ⟪T f, g⟫_ℝ = ⟪f, T g⟫_ℝ) ∧
      (∀ f : Lp ℝ 2 (sliceMeasure y l), 0 ≤ ⟪f, T f⟫_ℝ) ∧
      IsCompactOperator T ∧
      ∃ (ι : Type) (b : HilbertBasis ι ℝ (Lp ℝ 2 (sliceMeasure y l))) (lam : ι → ℝ) (top : ι),
        (∀ j, T (b j) = lam j • b j) ∧
        Reads (Abox l ε β) y lam top ∧
        (∀ j, j ≠ top → lam j ≤ ρ * lam top) ∧
        (∀ f : Lp ℝ 2 (sliceMeasure y l), T f = lam top • f → f = ⟪b top, f⟫_ℝ • b top) ∧
        ∀ f : Lp ℝ 2 (sliceMeasure y l), ⟪b top, f⟫_ℝ = 0 → ‖T f‖ ≤ ρ * lam top * ‖f‖

/-- **The spectrum of the transfer operator of the sector `ε` on the circle `y`**: the operator exists, it has a simple eigenvalue
`a > 0`, and every other point of its spectrum lies between `0` and `ρ a`. -/
def OperatorSpectrum (l : ℕ) (β ε : ℝ) (y : ℕ) (ρ : ℝ) : Prop :=
  ∃ (hl : l ≠ 0) (hy : y ≠ 0),
    haveI : NeZero l := ⟨hl⟩
    haveI : NeZero y := ⟨hy⟩
    (∃ T : Lp ℝ 2 (sliceMeasure y l) →L[ℝ] Lp ℝ 2 (sliceMeasure y l),
      IsKernelOp (sliceMeasure y l) (sectorKernel (y := y) (l := l) β ε) T) ∧
    ∀ T : Lp ℝ 2 (sliceMeasure y l) →L[ℝ] Lp ℝ 2 (sliceMeasure y l),
      IsKernelOp (sliceMeasure y l) (sectorKernel (y := y) (l := l) β ε) T →
        ∃ (a : ℝ) (Ω : Lp ℝ 2 (sliceMeasure y l)), 0 < a ∧ Ω ≠ 0 ∧ T Ω = a • Ω ∧
          (∀ f : Lp ℝ 2 (sliceMeasure y l), T f = a • f → ∃ c : ℝ, f = c • Ω) ∧
          spectrum ℝ T ⊆ insert a (Set.Icc 0 (ρ * a))

/-- **One box is enough, for the operator**: on a lattice with the inequality `OneBox`, in both sectors and on every circle `y ≥ 6 l`,
the transfer operator has a simple largest eigenvalue and the gap `exp (-1.3 / l)`. -/
def BoxOperator : Prop :=
  ∀ (l : ℕ) (β : ℝ), l ≠ 0 → 0 ≤ β → OneBox l β → ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ y : ℕ, 6 * l ≤ y →
    OperatorGap l β ε y (Real.exp (-(13/10) / l))

/-- **One box is enough, for the spectrum**: on a lattice with the inequality `OneBox`, in both sectors and on every circle `y ≥ 6 l`,
the spectrum of the transfer operator is a simple eigenvalue `a > 0` and a part of `[0, exp (-1.3 / l) a]`. -/
def BoxSpectrum : Prop :=
  ∀ (l : ℕ) (β : ℝ), l ≠ 0 → 0 ≤ β → OneBox l β → ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ y : ℕ, 6 * l ≤ y →
    OperatorSpectrum l β ε y (Real.exp (-(13/10) / l))

end OnePage
