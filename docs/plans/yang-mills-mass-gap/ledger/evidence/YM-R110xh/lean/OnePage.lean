import Box
/-!
# YM-R110x: the statement of Theorem 1 on one page

Every definition that the statement `OnePage.Theorem1` uses, apart from those of Mathlib, in the order in which a reader
needs them.  Nothing else is needed to know what the theorem says.  (`Box.lean` is imported only for the facts that make
`Measure.haarMeasure ⊤` meaningful on SU(2): it is a compact topological group with its Borel σ-algebra.)

`OnePageCheck.lean` proves `OnePage.Theorem1 ↔ YM.Sheets.Theorem1`, the statement of `Main.lean`.

The theorem is about SU(2) lattice gauge theory on periodic boxes with the sides `(x, y, l, l)`: two long directions and
a small torus with an 't Hooft twist.  It is not a statement about `ℝ⁴`.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology

/-- The group SU(2): unitary 2 × 2 complex matrices with determinant 1. -/
abbrev SU2 := Matrix.specialUnitaryGroup (Fin 2) ℂ

/-- Haar measure on SU(2) with total mass 1. -/
def haar : Measure SU2 := Measure.haarMeasure ⊤

/-- Half the trace, a real number between -1 and 1. -/
def a0 (u : SU2) : ℝ := (u.1.trace).re / 2

/-- The sites of the periodic lattice with the sides `L 0, L 1, L 2, L 3`. -/
abbrev Box (L : Fin 4 → ℕ) := ∀ i, ZMod (L i)

/-- A lattice gauge field: a matrix for every link `(x, i)`, the link from the site `x` in the direction `i`. -/
abbrev Field (L : Fin 4 → ℕ) := Box L × Fin 4 → SU2

variable {L : Fin 4 → ℕ}

/-- The unit vector in the direction `i`. -/
def e (i : Fin 4) : Box L := Pi.single i 1

/-- The product of the four matrices around the plaquette at `x` in the plane `(i, j)`. -/
def plaq (U : Field L) (x : Box L) (i j : Fin 4) : SU2 :=
  U (x,i) * U (x + e i, j) * (U (x + e j, i))⁻¹ * (U (x,j))⁻¹

/-- The 't Hooft twist.  For `b = false`: the sign -1 on one plaquette of the plane of the two small directions (2, 3) for
every position in the two long directions.  For `b = true`: in addition on one plaquette of the plane of the two long
directions (0, 1) for every position in the small ones. -/
def sign (b : Bool) (x : Box L) (i j : Fin 4) : ℝ :=
  if (i = 2 ∧ j = 3 ∧ x 2 = -1 ∧ x 3 = -1) ∨ (b = true ∧ i = 0 ∧ j = 1 ∧ x 0 = -1 ∧ x 1 = -1) then -1 else 1

/-- The Wilson action with the twist: the sum over all plaquettes of `1 - sign * a0`. -/
def action [∀ i, NeZero (L i)] (b : Bool) (U : Field L) : ℝ :=
  ∑ x : Box L, ∑ i, ∑ j, if i < j then 1 - sign b x i j * a0 (plaq U x i j) else 0

/-- The partition function at the Wilson coupling `β`: the integral of `exp (-β action)` over all fields. -/
def Z (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (b : Bool) (β : ℝ) : ℝ :=
  ∫ U : Field L, Real.exp (-β * action b U) ∂(Measure.pi fun _ => haar)

/-- The sides `(x, y, l, l)`: two long directions and the small torus. -/
def bx (x y l : ℕ) : Fin 4 → ℕ := ![x, y, l, l]

instance bx_ne (x y l : ℕ) [hx : NeZero x] [hy : NeZero y] [hl : NeZero l] (i : Fin 4) : NeZero (bx x y l i) := by
  fin_cases i
  · exact hx
  · exact hy
  · exact hl
  · exact hl

/-- The partition function of the sector `ε = 1` or `ε = -1` of electric flux in the second long direction, on the box
`(x, y, l, l)`: half of `Z` without the second twist plus `ε` times `Z` with it.  (It is 0 if a side is 0.) -/
def Abox (l : ℕ) (ε β : ℝ) (x y : ℕ) : ℝ :=
  if h : x ≠ 0 ∧ y ≠ 0 ∧ l ≠ 0 then
    haveI : NeZero x := ⟨h.1⟩
    haveI : NeZero y := ⟨h.2.1⟩
    haveI : NeZero l := ⟨h.2.2⟩
    (Z (bx x y l) false β + ε * Z (bx x y l) true β) / 2
  else 0

/-- `lam` is the spectrum of the transfer matrix on the circle of length `y`: nonnegative numbers with summable squares, a
positive largest one `lam top`, and the partition function of the box with the time `x` is the sum of their `x`-th powers,
for every `x ≥ 2`. -/
def Reads (F : ℕ → ℕ → ℝ) (y : ℕ) {ι : Type} (lam : ι → ℝ) (top : ι) : Prop :=
  (0 < lam top ∧ (∀ j, 0 ≤ lam j) ∧ (∀ j, lam j ≤ lam top) ∧ Summable fun j => lam j ^ 2) ∧
    ∀ x, 2 ≤ x → F x y = ∑' j, lam j ^ x

/-- **The small-torus theorem.**  There are constants `C`, `q` such that for every `β₀` there are a number `b ≥ β₀`, a side
`P` between `100 ((log b)² + 1)` and `C (log b)^q`, numbers `d 0 = 1`, `d N ≥ 3^N`, and Wilson couplings `β N` with
`β 0 = b / 36`, `β N ≥ (b + 13 log (d N)) / 36` and `β N / log (d N) → 11 / (3 π²)`, such that for every `N`, on the lattice
with the small sides `l = P * d N`, at the coupling `β N`, in both sectors and on every circle `y ≥ 6 l`: the spectrum of
the transfer matrix exists, and every eigenvalue except the largest is at most `exp (-1.3 / l)` times the largest. -/
def Theorem1 : Prop :=
  ∃ (C : ℝ) (q : ℕ), ∀ β₀ : ℝ, ∃ (b : ℝ) (P : ℕ) (d : ℕ → ℕ) (β : ℕ → ℝ),
    β₀ ≤ b ∧ 100 * (Real.log b ^ 2 + 1) ≤ (P : ℝ) ∧ (P : ℝ) ≤ C * Real.log b ^ q ∧
    d 0 = 1 ∧ (∀ N, 3 ^ N ≤ d N) ∧ β 0 = b / 36 ∧
    (∀ N, (b + 13 * Real.log (d N)) / 36 ≤ β N) ∧
    Tendsto (fun N => β N / Real.log (d N)) atTop (𝓝 (11 / (3 * Real.pi ^ 2))) ∧
    ∀ N : ℕ, ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ y : ℕ, 6 * (P * d N) ≤ y →
      (∃ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox (P * d N) ε (β N)) y lam top) ∧
        ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox (P * d N) ε (β N)) y lam top →
          ∀ j, j ≠ top → lam j ≤ Real.exp (-(13/10) / ((P * d N : ℕ) : ℝ)) * lam top

end OnePage
