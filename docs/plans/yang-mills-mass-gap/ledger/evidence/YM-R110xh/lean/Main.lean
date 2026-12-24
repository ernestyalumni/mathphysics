import GapAll
import CoarseAll
import SheetCasimir
import Clauses
/-!
# YM-R110x: Theorem 1 (the small twisted torus), from two hypotheses

`Theorem1` is the statement.  It speaks only about SU(2) lattice gauge theory on periodic boxes with the sides
`(x, y, l, l)` and 't Hooft twists, in the terms of `Box.lean`, `Transfer.Abox` and `Criterion.Reads`:

* `Abox l ε β x y = (Z_a + ε Z_b) / 2` for the box `(x, y, l, l)` at the Wilson coupling `β` (the weight of a field is
  `exp (-β ∑ (1 - sign * a0 (plaquette)))`).  `Z_a` has the twist of the plane (3,4), `Z_b` in addition that of the plane
  (1,2); `ε = 1, -1` are the two sectors of electric flux in direction 2.
* `Reads Z y lam top`: `lam j ≥ 0` is a family of numbers with summable squares, `lam top > 0` is a largest one, and
  `Z x y = ∑ j, lam j ^ x` for all `x ≥ 2`.  For `Z = Abox l ε β` these are the eigenvalues of the transfer matrix of the
  sector `ε` on the slices with the sides `(y, l, l)`.

In words: there are `C`, `q` such that for every `β₀` there are a coupling `b ≥ β₀`, a side `P` with
`100 ((log b)² + 1) ≤ P ≤ C (log b)^q`, numbers `d 0 = 1`, `d N ≥ 3^N` (inverse lattice spacings) and Wilson couplings
`β N` with `β 0 = b / 36`, `β N ≥ (b + 13 log (d N)) / 36` and `β N / log (d N) → 11 / (3 π²)`, such that for every `N`, on
the lattice with the small sides `l = P d N`, in both sectors and on every circle `y ≥ 6 l`, the second eigenvalue of the
transfer matrix is at most `exp (-1.3 / l)` times the first.

`theorem1 : CoarseAll → HypothesisS sheetGroup → Theorem1`.  (`OnePage.lean` has the statement with all its definitions.)

**What the statement does not say, and what it rests on.**

* Nothing about `ℝ⁴`.  The two small sides are `P` in units of the coarsest lattice for every `N`, and `P` is at most a
  power of `log b`.  The gap is not dynamical: it comes from the twist of the small torus, which forbids constant modes
  of the gauge field; a gap of the order `1 / l` is what perturbation theory gives.  The content is that the bound holds for
  the lattice theory at every cutoff `N`.
* `HypothesisS sheetGroup` (`Clauses.lean`) is the existence of the selected histories of the November source for the
  auxiliary group `sheetGroup`.  It is a hypothesis here.  It becomes the theorem `sheet_history` when the build of the
  changed source has ended.
* `CoarseAll` (`CoarseAll.lean`) are the estimates on the coarsest lattice (Section 6 of the text).  It is a hypothesis
  here.
* The limit `11 / (3 π²)` is the source's slope for this group (`SheetCasimir.slope_copy`).
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG Filter Topology
open YMR110x (Abox Reads)

/-- **Theorem 1 of the small-torus text**, as a statement about SU(2) on boxes. -/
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

/-- Theorem 1 from the estimates on the coarsest lattice and the existence of the histories. -/
theorem theorem1 (hL : CoarseAll) (hS : HypothesisS sheetGroup) : Theorem1 := by
  obtain ⟨K, k1, k2, k3, stage, first, θ, factor, C, q, -, H⟩ := hS
  have par : ∀ A : History sheetGroup, A.levels.clock.stage = stage → A.levels.clock.J 0 = first →
      A.levels.params 0 = stage first := by
    intro A e1 e2
    change A.levels.clock.stage (A.levels.clock.J 0) = _
    rw [e1, e2]
  -- the constants of the first stage
  obtain ⟨A₀, hA₀, -, a1, a2, -, a3, -, -, -, -⟩ := H 0
  have c0 := History.clauses_of_selected hA₀ 0
  have ht := c0.tail
  have hx := c0.exponent
  rw [par A₀ a1 a2] at ht
  rw [a2, a3] at hx
  obtain ⟨β₁, hβ₁⟩ := hL (stage first).clip (stage first).width (stage first).paths (θ first) C q
    (stage first).width_pos (stage first).paths_pos hx.1 hx.2 ht.1
  obtain ⟨B, hB⟩ := finest_gap_all
  refine ⟨C, q, fun β₀ => ?_⟩
  obtain ⟨A, hA, e0, e1, e2, -, e3, -, hb, -, hP⟩ := H (max β₀ (max β₁ B))
  have cl := History.clauses_of_selected hA 0
  have hb0 : β₀ ≤ A.levels.clock.bar := (le_max_left _ _).trans hb
  have hb1 : β₁ ≤ A.levels.clock.bar := ((le_max_left _ _).trans (le_max_right _ _)).trans hb
  have hbB : B ≤ A.levels.clock.bar := ((le_max_right _ _).trans (le_max_right _ _)).trans hb
  have hco : ∀ N, Coarse A N 0 := fun N =>
    hβ₁ A hA (by rw [par A e1 e2]) (by rw [par A e1 e2]) (by rw [par A e1 e2]) (by rw [e2, e3]) hb1 0 hP N
  refine ⟨A.levels.clock.bar, (A.S.period 0).val, fun N => (A.S.denominator N).val, fun N => A.β N 0 N / 36,
    hb0, cl.period_large, hP, cl.den_zero, ?_, ?_, ?_, ?_, ?_⟩
  · intro N
    have h := den_ge A.S N
    exact_mod_cast h
  · change A.β 0 0 0 / 36 = A.levels.clock.bar / 36
    rw [cl.coarsest 0]
  · intro N
    have h1 := coupling_lower hA (N := N) (p := 0) (m := N) le_rfl
    have h2 := slope_13
    have h3 : 0 ≤ Real.log ((A.S.denominator N).val : ℝ) :=
      Real.log_nonneg (Nat.one_le_cast.2 (A.S.denominator N).pos)
    have h4 : A.levels.clock.bar + 13 * Real.log ((A.S.denominator N).val : ℝ) ≤ A.β N 0 N := by
      nlinarith [mul_nonneg (sub_nonneg.2 h2) h3]
    change (A.levels.clock.bar + 13 * Real.log ((A.S.denominator N).val : ℝ)) / 36 ≤ A.β N 0 N / 36
    linarith
  · have h := cl.asymptotic.div_const 36
    rw [slope_copy] at h
    refine h.congr fun N => ?_
    change A.β N 0 N / Real.log ((A.S.denominator N).val : ℝ) / 36 =
      A.β N 0 N / 36 / Real.log ((A.S.denominator N).val : ℝ)
    ring
  · intro N ε hε y hy
    have hside : (A.S.period 0).val * (A.S.denominator N).val = (A.S.side N 0).val := (cl.side_eq N).symm
    exact hB A hA (by rw [e0]; exact k1) (by rw [e0]; exact k2) (by rw [e0]; exact k3) hbB N 0 (hco N) _ hside ε hε y hy

end YM.Sheets
#print axioms YM.Sheets.theorem1
