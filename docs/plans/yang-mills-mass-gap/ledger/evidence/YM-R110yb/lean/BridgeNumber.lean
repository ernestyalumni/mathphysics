import BridgeFinal
import PairJoin
/-!
# YM-R110yb: the string tension as a number, without an open hypothesis

On every lattice of the small-torus theorem the energy of a unit of electric flux on the circle `y` is `σ y` up to `(11/8) exp (-y/l) / y`,
for all integers `y ≥ 6 l`, with a number `0 ≤ σ ≤ 1 / (2000 l^2)` that depends on the lattice.

* `fluxE_nonneg`: the energy of the flux is not negative, because the partition function with a second twist is positive;
* `tension_number`: the statement for one lattice;
* **`theorem_tension : OnePage.TheoremTension`**: the statement for sequences of lattices.

**This does not say that `σ` is positive.**  For that one needs `HypothesisWindow` (`BridgeFinal.lean`), which is open.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Bridge
open Filter Topology RG
open YMR110x (Z bx Z_pos Abox Abox_eq Strip Reads cost exc exc_nonneg exc_anti tr_eq nonpos_of_bound fluxE fluxE_eq)
open YMR110x.Det (tension_ex flux_upper tension_upper)
open YM.Pairs (pairGroup First)
open OnePage (OneBox TensionBox TheoremTension Lattices)

/-- The largest eigenvalue is monotone in the partition function. -/
theorem log_top_mono {Z₁ Z₂ : ℕ → ℕ → ℝ} {y : ℕ} {ι κ : Type} {lam : ι → ℝ} {top : ι} {mu : κ → ℝ} {top' : κ} (h : Reads Z₁ y lam top)
    (h' : Reads Z₂ y mu top') (H : ∀ x, 2 ≤ x → Z₁ x y ≤ Z₂ x y) :
    Real.log (lam top) ≤ Real.log (mu top') := by
  have h1 : Real.log (lam top) - Real.log (mu top') ≤ 0 := nonpos_of_bound (B := Real.log (1 + exc mu top' 2)) fun x hx => by
    have e1 := h.log_eq hx
    have e2 := h'.log_eq hx
    have hp : 0 < Z₁ x y := by
      rw [h.2 x hx, tr_eq h.1 hx]
      exact mul_pos (pow_pos h.1.top_pos _) (by linarith [exc_nonneg h.1 x])
    have p0 := Real.log_le_log hp (H x hx)
    have p1 : 0 ≤ Real.log (1 + exc lam top x) := Real.log_nonneg (by linarith [exc_nonneg h.1 x])
    have p2 : Real.log (1 + exc mu top' x) ≤ Real.log (1 + exc mu top' 2) :=
      Real.log_le_log (by linarith [exc_nonneg h'.1 x]) (by linarith [exc_anti h'.1 le_rfl hx])
    rw [mul_sub]
    linarith
  linarith

/-- The energy of the flux is not negative. -/
theorem fluxE_nonneg {l : ℕ} {β : ℝ} (hl : l ≠ 0) (h0 : Strip (Abox l 1 β)) (h1 : Strip (Abox l (-1) β)) {y : ℕ} (hy : 2 ≤ y) :
    0 ≤ fluxE h0 h1 y := by
  haveI : NeZero l := ⟨hl⟩
  haveI : NeZero y := ⟨by omega⟩
  obtain ⟨ι, lam, top, r0⟩ := h0.spec y hy
  obtain ⟨κ, mu, top', r1⟩ := h1.spec y hy
  have h := log_top_mono r1 r0 fun x hx => by
    haveI : NeZero x := ⟨by omega⟩
    rw [Abox_eq, Abox_eq]
    have := Z_pos (L := bx x y l) true β
    linarith
  rw [fluxE_eq, h0.topv_eq hy r0, h1.topv_eq hy r1]
  linarith

/-- **The string tension of one lattice.** -/
theorem tension_number {l : ℕ} {β : ℝ} (hl : 1 ≤ l) (h0 : Strip (Abox l 1 β)) (h1 : Strip (Abox l (-1) β))
    (k0 : cost (Abox l 1 β) (3*l) (6*l) ≤ 84/10000) (k1 : cost (Abox l (-1) β) (3*l) (6*l) ≤ 84/10000)
    (hn : Abox l 1 β (3*l) (6*l) ≤ 1001/999 * Abox l (-1) β (3*l) (6*l)) :
    ∃ σ : ℝ, 0 ≤ σ ∧ σ ≤ 1 / (2000 * (l:ℝ)^2) ∧ TensionBox l β σ := by
  obtain ⟨σ, hσ, H⟩ := tension_ex h0 h1 hl k0 k1
  refine ⟨σ, ge_of_tendsto hσ ((eventually_ge_atTop 2).mono fun y hy => ?_),
    tension_upper h0 h1 hl (H (6*l) le_rfl) (flux_upper h0 h1 hl k1 hn), fun y ι₀ ι₁ a₀ t₀ a₁ t₁ hy r0 r1 => ?_⟩
  · exact div_nonneg (fluxE_nonneg (by omega) h0 h1 hy) (Nat.cast_nonneg y)
  · have hy2 : 2 ≤ y := by omega
    have r0' : Reads (Abox l 1 β) y a₀ t₀ := (OnePage.reads_iff _ _ _ _).1 r0
    have r1' : Reads (Abox l (-1) β) y a₁ t₁ := (OnePage.reads_iff _ _ _ _).1 r1
    have h2 := H y hy
    unfold YMR110x.fluxE at h2
    rwa [h0.topv_eq hy2 r0', h1.topv_eq hy2 r1'] at h2

/-- **The string tension exists on every lattice**, without an open hypothesis.  (It is not said that it is positive.) -/
theorem theorem_tension : TheoremTension := by
  refine YM.Pairs.lattices_of_history (m₀ := 6) (m₁ := 6) (by norm_num) (YM.Pairs.pair_history _) _ fun Cl σ c θ₀ Cq k hσ hc hθ hd => ?_
  obtain ⟨β₁, hβ₁⟩ := YM.Pairs.pair_finest (m₀ := 6) (m₁ := 6) (q₀ := 1) (q₁ := 1) rfl rfl Cl Cq k hσ hc hθ hd
  refine ⟨β₁, fun A p F hb N => ?_⟩
  haveI : NeZero (A.S.side N p).val := ⟨(A.S.side N p).ne_zero⟩
  have hl : 1 ≤ (A.S.side N p).val := (A.S.side N p).pos
  obtain ⟨a1, a2⟩ := hβ₁ A p F hb N (A.S.side N p).val rfl
  rw [← Nat.cast_mul] at a1 a2
  have hβ : 0 ≤ A.β N p N / ((6 * 6 : ℕ) : ℝ) :=
    div_nonneg (YM.Pairs.coupling_nonneg F.selected N p) (Nat.cast_nonneg _)
  obtain ⟨h0, k0⟩ := YM.Sheets.strip_cost hβ (A.S.side N p).val a1 a2 (Or.inl rfl)
  obtain ⟨h1, k1⟩ := YM.Sheets.strip_cost hβ (A.S.side N p).val a1 a2 (Or.inr rfl)
  refine ⟨fun ε hε => ?_, tension_number hl h0 h1 k0 k1 (abox_near _ a2)⟩
  obtain ⟨hS, hk⟩ := YM.Sheets.strip_cost hβ (A.S.side N p).val a1 a2 hε
  exact YM.Sheets.onebox_of_strip hl hS hk
end YM.Bridge
#print axioms YM.Bridge.tension_number
#print axioms YM.Bridge.theorem_tension
