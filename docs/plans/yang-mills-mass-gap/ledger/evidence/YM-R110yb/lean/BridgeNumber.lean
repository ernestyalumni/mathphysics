import BridgeFinal
import PairJoin
/-!
# YM-R110yb: the string tension of a single lattice, without an open hypothesis

On every lattice of the small-torus theorem the energy of a unit of electric flux on the circle `y` is `σ y` up to `(11/8) exp (-y/l) / y`,
for all integers `y ≥ 6 l`, with a number `0 < σ ≤ 1 / (2000 l^2)` that depends on the lattice.

* `stack_le`: the flip of one stack of `l²` plaquettes is a function with values between 0 and `exp (2 β l²)`;
* `flux_low`: so `c` times this function, `c = exp (-2 β l²)`, is a detector (YM-R110xw) without any error, and
  `log (1 + 2 c) ≤ (l/2) ΔE(y)` for all `y > l/2`;
* `tension_pos`: the statement for one lattice;
* **`theorem_tension : OnePage.TheoremTension`**: the statement for sequences of lattices.

**No lower bound for `σ l²` that holds for all cutoffs.**  The bound of this file goes to zero very fast when `l`, counted in lattice units, grows.
A uniform bound follows from `HypothesisWindow` (`BridgeFinal.lean`).  That statement was open when this file was written; it is proved
since in YM-R110sd, see `TensionAll.lean` and `TensionAllHolds.lean`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Bridge
open Filter Topology RG
open YMR110x (Z bx Abox Strip cost fluxE a0 abs_a0_le plaq pt sd)
open YMR110x.Det (FK sl I4 FI InCell stack stack_cont stack_cell relErr detector_flux index_ex)
open YM.Pairs (pairGroup First)
open OnePage (OneBox TensionBox TheoremTension Lattices)

/-- The flip of a stack of `l²` plaquettes is at most `exp (2 β l²)`. -/
theorem stack_le {β : ℝ} (hβ : 0 ≤ β) {l : ℕ} [NeZero l] (a b : ℕ) (U : FK (0+1) (sd l ![l, l, l])) :
    Real.exp (-(2*β*(l:ℝ)^2)) * stack (K := 0) (l := l) β a b U ≤ 1 := by
  unfold stack
  rw [← Real.exp_add, Real.exp_le_one_iff]
  have h : -(∑ c : ZMod l × ZMod l, a0 (plaq (U 0) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c)) 0 1)) ≤ (l:ℝ)^2 := by
    rw [← Finset.sum_neg_distrib]
    calc _ ≤ ∑ _c : ZMod l × ZMod l, (1:ℝ) := Finset.sum_le_sum fun c _ => by
            have := (abs_le.1 (abs_a0_le (plaq (U 0) (pt ((a : ℕ) : ZMod l) (sl ((b : ℕ) : ZMod l) c)) 0 1))).1
            linarith
      _ = (l:ℝ)^2 := by
            rw [Finset.sum_const, Finset.card_univ, Fintype.card_prod, ZMod.card, nsmul_eq_mul, mul_one]; push_cast; ring
  have h2 := mul_le_mul_of_nonneg_left h (show 0 ≤ 2*β by linarith)
  linarith

/-- **The energy of the flux is bounded from below on every circle**, for one lattice. -/
theorem flux_low {β : ℝ} (hβ : 0 ≤ β) {h l : ℕ} [NeZero l] (hl : l = 2*h) (hh : 3 ≤ h) (h0 : Strip (Abox l 1 β))
    (h1 : Strip (Abox l (-1) β)) {y : ℕ} (hy : h < y) :
    Real.log (1 + 2 * Real.exp (-(2*β*(l:ℝ)^2))) ≤ h * fluxE h0 h1 y := by
  obtain ⟨c, hc⟩ : ∃ c : ℝ, c = Real.exp (-(2*β*(l:ℝ)^2)) := ⟨_, rfl⟩
  rw [← hc]
  have c0 : 0 < c := by rw [hc]; exact Real.exp_pos _
  have o1 : ∀ U : FK (0+1) (sd l ![l, l, l]), c * stack (K := 0) (l := l) β 1 1 U ≤ 1 := fun U => by rw [hc]; exact stack_le hβ 1 1 U
  have hO : InCell h fun U : FK (0+1) (sd l ![l, l, l]) => c * stack (K := 0) (l := l) β 1 1 U := by
    obtain ⟨m, rfl⟩ : ∃ m, h = m+1 := ⟨h-1, by omega⟩
    intro U V hUV
    exact congrArg (fun x => c * x)
      (stack_cell (K := 0) (l := l) (m := m) (β := β) (by omega) (a := 1) (b := 1) le_rfl (by omega) le_rfl (by omega) U V hUV)
  have hI : I4 (K := 0+1) (l := l) β (fun U => c * stack (K := 0) (l := l) β 1 1 U - c * stack (K := 0) (l := l) β 1 1 U) = 0 := by
    unfold I4 FI
    simp
  have h2 : Real.log ((1 + 2*c) / (1 + 2 * relErr h0 0 y
      (I4 (K := 0+1) (l := l) β (fun U => c * stack (K := 0) (l := l) β 1 1 U - c * stack (K := 0) (l := l) β 1 1 U)))) ≤ h * fluxE h0 h1 y :=
    detector_flux (K := 0) hβ hl h0 h1 hy (a := 1) (b := 1) le_rfl (by omega) le_rfl (by omega)
      (O := fun U => c * stack (K := 0) (l := l) β 1 1 U) ((stack_cont β 1 1).measurable.const_mul c)
      (fun U => mul_nonneg c0.le (Real.exp_pos _).le) o1 hO c0.le
  have h3 : relErr h0 0 y 0 = 0 := by
    unfold relErr
    rw [zero_mul, zero_div, Real.zero_rpow (by norm_num)]
  rw [hI, h3, mul_zero, add_zero, div_one] at h2
  exact h2

/-- **The string tension of one lattice.** -/
theorem tension_pos {l h : ℕ} {β : ℝ} (hβ : 0 ≤ β) [NeZero l] (hl : l = 2*h) (hh : 3 ≤ h) (h0 : Strip (Abox l 1 β))
    (h1 : Strip (Abox l (-1) β)) (hk : ∀ ε : ℝ, ε = 1 ∨ ε = -1 → cost (Abox l ε β) (3*l) (6*l) ≤ 84/10000)
    (hn : Abox l 1 β (3*l) (6*l) ≤ 1001/999 * Abox l (-1) β (3*l) (6*l)) :
    ∃ σ : ℝ, 0 < σ ∧ σ ≤ 1 / (2000 * (l:ℝ)^2) ∧ TensionBox l β σ := by
  have hl1 : 1 ≤ l := by omega
  have hl0 : (0:ℝ) < l := by exact_mod_cast hl1
  obtain ⟨e, he⟩ : ∃ e : ℝ, e = 2 * Real.log (1 + 2 * Real.exp (-(2*β*(l:ℝ)^2))) := ⟨_, rfl⟩
  have e0 : 0 < e := by
    rw [he]
    have := Real.log_pos (show 1 < 1 + 2 * Real.exp (-(2*β*(l:ℝ)^2)) by linarith [Real.exp_pos (-(2*β*(l:ℝ)^2))])
    linarith
  obtain ⟨i, hi1, -, hi2⟩ := index_ex e0
  have hy : h < 2^i * (3*l) := lt_of_lt_of_le (by omega) (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos i))
  have h3 := flux_low hβ hl hh h0 h1 hy
  have h4 : e / l ≤ fluxE h0 h1 (2^i * (3*l)) := by
    rw [div_le_iff₀ hl0, he]
    have el : (l:ℝ) = 2 * h := by rw [hl]; push_cast; ring
    rw [el]
    rw [el] at h3
    linarith
  obtain ⟨σ, s1, s2, s3⟩ := tension_box hl1 hi1 h0 h1 hk hn hi2 h4
  exact ⟨σ, lt_of_lt_of_le (div_pos (div_pos e0 (by positivity)) (pow_pos hl0 2)) s1, s2, s3⟩

/-- **The string tension exists on every lattice and is positive**, without an open hypothesis.  (No lower bound for all cutoffs.) -/
theorem theorem_tension : TheoremTension := by
  refine YM.Pairs.lattices_of_history (m₀ := 6) (m₁ := 6) (by norm_num) (YM.Pairs.pair_history _) _ fun Cl σ c θ₀ Cq k hσ hc hθ hd => ?_
  obtain ⟨β₁, hβ₁⟩ := YM.Pairs.pair_finest (m₀ := 6) (m₁ := 6) (q₀ := 1) (q₁ := 1) rfl rfl Cl Cq k hσ hc hθ hd
  refine ⟨β₁, fun A p F hb N => ?_⟩
  haveI : NeZero (A.S.side N p).val := ⟨(A.S.side N p).ne_zero⟩
  have hl : 1 ≤ (A.S.side N p).val := (A.S.side N p).pos
  have cl := History.clauses_of_selected F.selected p
  have l100 : 100 ≤ (A.S.side N p).val := by
    have k1 : (100:ℝ) ≤ ((A.S.period p).val : ℝ) := le_trans (by nlinarith [sq_nonneg (Real.log A.levels.clock.bar)]) cl.period_large
    have k2 : 100 ≤ (A.S.period p).val := by exact_mod_cast k1
    rw [cl.side_eq N]
    exact k2.trans (Nat.le_mul_of_pos_right _ (A.S.denominator N).pos)
  obtain ⟨r, hr⟩ := A.S.side_four N p
  obtain ⟨a1, a2⟩ := hβ₁ A p F hb N (A.S.side N p).val rfl
  rw [← Nat.cast_mul] at a1 a2
  have hβ : 0 ≤ A.β N p N / ((6 * 6 : ℕ) : ℝ) :=
    div_nonneg (YM.Pairs.coupling_nonneg F.selected N p) (Nat.cast_nonneg _)
  have hk := fun (ε : ℝ) (hε : ε = 1 ∨ ε = -1) => YM.Sheets.strip_cost hβ (A.S.side N p).val a1 a2 hε
  exact ⟨fun ε hε => YM.Sheets.onebox_of_strip hl (hk ε hε).1 (hk ε hε).2,
    tension_pos (h := 2*r) hβ (by omega) (by omega) (hk 1 (Or.inl rfl)).1 (hk (-1) (Or.inr rfl)).1 (fun ε hε => (hk ε hε).2) (abox_near _ a2)⟩
end YM.Bridge
#print axioms YM.Bridge.flux_low
#print axioms YM.Bridge.tension_pos
#print axioms YM.Bridge.theorem_tension
