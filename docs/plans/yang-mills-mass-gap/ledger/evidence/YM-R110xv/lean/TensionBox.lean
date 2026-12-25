import GapAll
import Tension
/-!
# YM-R110xv: the energy of electric flux on the lattices of the small-torus theorem

`E(y) = log (λ₀(y) / λ₁(y))` is the energy of one unit of electric flux in the second long direction: `λ₀`, `λ₁` are the largest
eigenvalues of the transfer matrix on the circle `y` in the sectors `ε = 1` and `ε = -1` of `Abox`.

* `flux_box`: two inequalities between partition functions (those of `GapAll.strip_cost`) give, for all `i`, `j`, with
  `y = 2^i * 3l`:  `2^j (E(y) - (11/36) (.02016)^(2^i) / y) ≤ E(2^j y)`.
* `finest_flux_all`: this holds on every finest lattice of a selected history, in the form in which `finest_gap_all` states
  the gap.  It has the same hypotheses as `finest_gap_all`.
* `flux_alternative`: on such a lattice either `E(y) ≤ (11/36) (.02016)^(2^i) / y` on **every** circle `y = 2^i * 3l`, or there
  is `σ > 0` with `σ (2^j y₀) ≤ E(2^j y₀)` for one of these circles `y₀` and all `j`: a string tension.

Which of the two cases holds is not decided here, and nothing is said about how `σ` depends on the cutoff.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors RG
open YMR110x (Z bx Abox Reads Strip fluxE flDelta)

/-- `log` of the quotient of the largest members of two families. -/
abbrev fluxOf {ι ι' : Type} (lam : ι → ℝ) (top : ι) (lam' : ι' → ℝ) (top' : ι') : ℝ := Real.log (lam top / lam' top')

/-- Linear growth of the energy of the flux from one circle, for all families that read the partition functions. -/
def FluxLinear (l : ℕ) (β : ℝ) : Prop :=
  ∀ (i j : ℕ) (ι₀ ι₁ κ₀ κ₁ : Type) (a₀ : ι₀ → ℝ) (t₀ : ι₀) (a₁ : ι₁ → ℝ) (t₁ : ι₁) (b₀ : κ₀ → ℝ) (s₀ : κ₀) (b₁ : κ₁ → ℝ) (s₁ : κ₁),
    Reads (Abox l 1 β) (2^i * (3*l)) a₀ t₀ → Reads (Abox l (-1) β) (2^i * (3*l)) a₁ t₁ →
    Reads (Abox l 1 β) (2^j * (2^i * (3*l))) b₀ s₀ → Reads (Abox l (-1) β) (2^j * (2^i * (3*l))) b₁ s₁ →
      2^j * (fluxOf a₀ t₀ a₁ t₁ - 2/3 * flDelta i / ((2^i * (3*l) : ℕ) : ℝ)) ≤ fluxOf b₀ s₀ b₁ s₁

theorem flux_box {β : ℝ} (hβ : 0 ≤ β) (l : ℕ) [NeZero l]
    (h1 : Z (bx (3*l) (6*l) l) false β ^ 2 ≤ 2 * Real.exp (41/10000) * Z (bx (6*l) (6*l) l) false β)
    (h2 : Z (bx (3*l) (6*l) l) true β ≤ Z (bx (3*l) (6*l) l) false β / 1000) : FluxLinear l β := by
  obtain ⟨S0, k0⟩ := strip_cost hβ l h1 h2 (Or.inl rfl : (1:ℝ) = 1 ∨ (1:ℝ) = -1)
  obtain ⟨S1, -⟩ := strip_cost hβ l h1 h2 (Or.inr rfl : (-1:ℝ) = 1 ∨ (-1:ℝ) = -1)
  have hl : 1 ≤ l := Nat.one_le_iff_ne_zero.2 (NeZero.ne l)
  intro i j ι₀ ι₁ κ₀ κ₁ a₀ t₀ a₁ t₁ b₀ s₀ b₁ s₁ r1 r2 r3 r4
  have hy : 2 ≤ 2^i * (3*l) := (show 2 ≤ 3*l by omega).trans (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos i))
  have hy' : 2 ≤ 2^j * (2^i * (3*l)) := hy.trans (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos j))
  have h := YMR110x.flux_linear S0 S1 hl k0 i j
  unfold fluxE at h
  rw [S0.topv_eq hy r1, S1.topv_eq hy r2, S0.topv_eq hy' r3, S1.topv_eq hy' r4] at h
  exact h

/-- **Linear growth of the energy of the flux on every finest lattice of a selected history.** -/
theorem finest_flux_all : ∃ B : ℝ, ∀ A : History sheetGroup, A.Selected → A.levels.clock.kernel.penalty = 3 →
    A.levels.clock.kernel.frame_cut ≤ 1/5 → A.levels.clock.kernel.predictor_cut ≤ 1 → B ≤ A.levels.clock.bar →
    ∀ N p : ℕ, Coarse A N p → ∀ (l : ℕ), l = (A.S.side N p).val → FluxLinear l (A.β N p N / 36) := by
  obtain ⟨B, h⟩ := finest
  refine ⟨B, fun A hA k1 k2 k3 k4 N p hc l hl => ?_⟩
  haveI : NeZero l := ⟨by rw [hl]; exact (A.S.side N p).ne_zero⟩
  have hβ : 0 ≤ A.β N p N / 36 := by
    have h1 := (hA.represents N p N le_rfl).band.1
    have h2 := A.levels.fits.delayed N
    have h3 : 0 ≤ A.β N p N := by linarith
    positivity
  have hl1 : 1 ≤ l := Nat.one_le_iff_ne_zero.2 (NeZero.ne l)
  have hm : Z (bx (6*l) (6*l) l) false (A.β N p N / 36) ≤ Z (bx (3*l) (6*l) l) false (A.β N p N / 36) ^ 2 := by
    refine le_trans (le_of_eq ?_) (YMR110x.Z_double hβ (3*l) (6*l) l (by omega))
    exact YMR110x.Z_congr (by congr 1; ring) false _
  obtain ⟨h1, h2⟩ := h A hA k1 k2 k3 k4 N p hc l hl hm
  exact flux_box hβ l h1 h2

/-- **The alternative.**  Either the energy of the flux is tiny on every circle `2^i * 3l`, or there is a string tension. -/
theorem flux_alternative {l : ℕ} (hl : 1 ≤ l) {β : ℝ} (S0 : Strip (Abox l 1 β)) (S1 : Strip (Abox l (-1) β))
    (h : FluxLinear l β) :
    (∀ i : ℕ, fluxE S0 S1 (2^i * (3*l)) ≤ 2/3 * flDelta i / ((2^i * (3*l) : ℕ) : ℝ)) ∨
      ∃ (σ : ℝ) (i : ℕ), 0 < σ ∧ ∀ j : ℕ, σ * ((2^j * (2^i * (3*l)) : ℕ) : ℝ) ≤ fluxE S0 S1 (2^j * (2^i * (3*l))) := by
  by_cases hc : ∀ i : ℕ, fluxE S0 S1 (2^i * (3*l)) ≤ 2/3 * flDelta i / ((2^i * (3*l) : ℕ) : ℝ)
  · exact Or.inl hc
  · right
    push Not at hc
    obtain ⟨i, hi⟩ := hc
    have hy : 2 ≤ 2^i * (3*l) := (show 2 ≤ 3*l by omega).trans (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos i))
    have hy0 : (0:ℝ) < ((2^i * (3*l) : ℕ) : ℝ) := by exact_mod_cast (show 0 < 2^i * (3*l) by omega)
    refine ⟨(fluxE S0 S1 (2^i * (3*l)) - 2/3 * flDelta i / ((2^i * (3*l) : ℕ) : ℝ)) / ((2^i * (3*l) : ℕ) : ℝ), i,
      div_pos (sub_pos.2 hi) hy0, fun j => ?_⟩
    have hy' : 2 ≤ 2^j * (2^i * (3*l)) := hy.trans (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos j))
    obtain ⟨ι₀, a₀, t₀, r1⟩ := S0.spec _ hy
    obtain ⟨ι₁, a₁, t₁, r2⟩ := S1.spec _ hy
    obtain ⟨κ₀, b₀, s₀, r3⟩ := S0.spec _ hy'
    obtain ⟨κ₁, b₁, s₁, r4⟩ := S1.spec _ hy'
    have h5 := h i j ι₀ ι₁ κ₀ κ₁ a₀ t₀ a₁ t₁ b₀ s₀ b₁ s₁ r1 r2 r3 r4
    unfold fluxOf at h5
    rw [← S0.topv_eq hy r1, ← S1.topv_eq hy r2, ← S0.topv_eq hy' r3, ← S1.topv_eq hy' r4] at h5
    refine le_trans (le_of_eq ?_) h5
    have e : ((2^j * (2^i * (3*l)) : ℕ) : ℝ) = 2^j * ((2^i * (3*l) : ℕ) : ℝ) := by push_cast; ring
    unfold fluxE
    rw [e]
    field_simp
end YM.Sheets
#print axioms YM.Sheets.flux_box
#print axioms YM.Sheets.finest_flux_all
#print axioms YM.Sheets.flux_alternative
