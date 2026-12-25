import PairCost
import CirclesMain
import InfiniteDecay
import TensionPage
/-!
# YM-R110ye: in units of the side of the small torus the string tension is as small as one likes

* `flux_le`, `tension_le`: from one rectangle `(x, y)`: if the twisted sector has at most `d` times the weight of the other one, and the
  cost in the sector with flux is at most `k`, then `σ x y ≤ 4 d + k + (11/8) (x/y) exp (-y/l)`;
* **`pair_tension_low`**: for the group with the copies `ZMod (12 p) × ZMod (48 p s)`: on every lattice of a selected history with a large bar and a short
  period the string tension is at most `exp (-p) / l²`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG
open YMR110x (Z bx Z_pos Abox Reads exc)

/-- The energy of the flux, from one rectangle. -/
theorem flux_le {l x y : ℕ} [NeZero l] [NeZero x] [NeZero y] {β d k : ℝ} (hx : 2 ≤ x) (hd0 : 0 ≤ d) (hd : d ≤ 1/2)
    (h : Z (bx x y l) true β ≤ d * Z (bx x y l) false β) (hk : YMR110x.cost (Abox l (-1) β) x y ≤ k) (hk9 : k ≤ 1/9)
    {ι κ : Type} {a : ι → ℝ} {t : ι} {b : κ → ℝ} {t' : κ} (r0 : Reads (Abox l 1 β) y a t) (r1 : Reads (Abox l (-1) β) y b t') :
    (x:ℝ) * Real.log (a t / b t') ≤ 4 * d + k := by
  have a0 := Z_pos (L := bx x y l) false β
  have b0 := Z_pos (L := bx x y l) true β
  have k1 := abs_le.1 (half_log (Or.inl rfl) hd0 hd a0 b0.le h)
  have k2 := abs_le.1 (half_log (Or.inr rfl) hd0 hd a0 b0.le h)
  have e0 := r0.log_eq hx
  have e1 := r1.log_eq hx
  rw [YMR110x.Abox_eq] at e0 e1
  have p0 : 0 ≤ Real.log (1 + exc a t x) := Real.log_nonneg (by linarith [YMR110x.exc_nonneg r0.1 x])
  have p1 : Real.log (1 + exc b t' x) ≤ k := by
    have n1 := YMR110x.exc_nonneg r1.1 x
    have a1 := r1.exc_le hx (hk.trans hk9)
    have a2 := Real.log_le_sub_one_of_pos (show 0 < 1 + exc b t' x by linarith)
    linarith
  rw [Real.log_div r0.1.top_pos.ne' r1.1.top_pos.ne', mul_sub]
  linarith [k1.1, k1.2, k2.1, k2.2]

/-- **The string tension, from one rectangle.** -/
theorem tension_le {l x y : ℕ} [NeZero l] [NeZero x] [NeZero y] {β σ d k : ℝ} (T : OnePage.TensionBox l β σ) (hy : 6*l ≤ y) (hx : 2 ≤ x)
    (hd0 : 0 ≤ d) (hd : d ≤ 1/2) (h : Z (bx x y l) true β ≤ d * Z (bx x y l) false β)
    (hk : YMR110x.cost (Abox l (-1) β) x y ≤ k) (hk9 : k ≤ 1/9) :
    (x:ℝ) * (σ * y) ≤ 4 * d + k + x * (11 / 8 * Real.exp (-((y:ℝ) / l)) / y) := by
  obtain ⟨ι, a, t, r0⟩ := (T y hy).1 1 (Or.inl rfl)
  obtain ⟨κ, b, t', r1⟩ := (T y hy).1 (-1) (Or.inr rfl)
  have h1 := (abs_le.1 ((T y hy).2 ι κ a t b t' r0 r1)).1
  have h2 := flux_le hx hd0 hd h hk hk9 ((OnePage.reads_iff _ _ _ _).1 r0) ((OnePage.reads_iff _ _ _ _).1 r1)
  have x0 : (0:ℝ) ≤ x := Nat.cast_nonneg x
  have h3 : σ * y ≤ Real.log (a t / b t') + 11 / 8 * Real.exp (-((y:ℝ) / l)) / y := by linarith
  have h4 := mul_le_mul_of_nonneg_left h3 x0
  rw [mul_add] at h4
  linarith

/-- The numbers for the rectangle `(6 p l, 48 p l)`. -/
theorem low_num {p l σ : ℝ} (hp : 16 ≤ p) (hl : 0 < l)
    (h : 6 * p * l * (σ * (48 * p * l)) ≤ 4 * Real.exp (-p) + 101 * (8 * p) * Real.exp (-(3 * Real.pi * (2 * p))) +
      6 * p * l * (11 / 8 * Real.exp (-(48 * p * l / l)) / (48 * p * l))) : σ ≤ Real.exp (-p) / l^2 := by
  obtain ⟨E, hE⟩ : ∃ E, E = Real.exp (-p) := ⟨_, rfl⟩
  have E0 : 0 < E := by rw [hE]; exact Real.exp_pos _
  have e1 : 48 * p * l / l = 48 * p := mul_div_cancel_right₀ _ hl.ne'
  have a1 : Real.exp (-(48 * p)) ≤ E := by rw [hE]; exact Real.exp_le_exp.2 (by linarith)
  have a2 : p * Real.exp (-(3 * Real.pi * (2 * p))) ≤ E := by
    have b1 : p ≤ Real.exp p := by linarith [Real.add_one_le_exp p]
    have b2 : p * Real.exp (-(3 * Real.pi * (2 * p))) ≤ Real.exp p * Real.exp (-(3 * Real.pi * (2 * p))) :=
      mul_le_mul_of_nonneg_right b1 (Real.exp_pos _).le
    refine b2.trans ?_
    rw [← Real.exp_add, hE]
    refine Real.exp_le_exp.2 ?_
    have b3 := mul_le_mul_of_nonneg_right Real.pi_gt_three.le (by linarith : (0:ℝ) ≤ p)
    linarith
  have a3 : 6 * p * l * (11 / 8 * Real.exp (-(48 * p)) / (48 * p * l)) = 11/64 * Real.exp (-(48 * p)) := by
    have p0 : p ≠ 0 := by linarith
    field_simp
    norm_num
  rw [e1, a3, ← hE] at h
  rw [← hE, le_div_iff₀ (pow_pos hl 2)]
  have a4 : 288 * p^2 * (σ * l^2) ≤ 813 * E := by
    calc 288 * p^2 * (σ * l^2) = 6 * p * l * (σ * (48 * p * l)) := by ring
      _ ≤ _ := h
      _ ≤ 813 * E := by linarith
  have a5 : (813:ℝ) ≤ 288 * p^2 := by nlinarith
  have a6 : 813 * E ≤ 288 * p^2 * E := mul_le_mul_of_nonneg_right a5 E0.le
  exact le_of_mul_le_mul_left (a4.trans a6) (by positivity)

/-- **The string tension is at most `exp (-p) / l²`**, on every lattice of a history.  The copies are `ZMod (12 p) × ZMod (48 p s)`. -/
theorem pair_tension_low {m₀ m₁ p s : ℕ} [NeZero m₀] [NeZero m₁] [NeZero s] (hp : 16 ≤ p) (h₀ : m₀ = 12 * p) (h₁ : m₁ = 48 * p * s) (Cl : Clip)
    {σ c θ₀ : ℝ} (Cq : ℝ) (k : ℕ) (hσ : 0 < σ) (hc : 0 < c) (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq k i → β₁ ≤ A.levels.clock.bar →
      ∀ N : ℕ, ∀ τ : ℝ, OnePage.TensionBox (A.S.side N i).val (A.β N i N / ((m₀ * m₁ : ℕ) : ℝ)) τ →
        τ ≤ Real.exp (-p) / ((A.S.side N i).val : ℝ)^2 := by
  have p16 : (16:ℝ) ≤ p := by exact_mod_cast hp
  haveI : NeZero (1:ℕ) := ⟨one_ne_zero⟩
  haveI : NeZero (6*p) := ⟨by omega⟩
  haveI : NeZero (12*p) := ⟨by omega⟩
  haveI : NeZero (48*p) := ⟨by omega⟩
  obtain ⟨β₁, H1⟩ := pair_sharp (m₀ := m₀) (m₁ := m₁) (a := 6*p) (b' := 12*p) (c' := 48*p) (r := 1) (s := s) (p := 8*p) (q := 2*p)
    (by omega) (by omega) (by ring) (by ring) (by ring) (by rw [h₀]; ring) (by rw [h₀]; ring) h₁ Cl Cq k hσ hc hθ hd
    (Real.exp_pos (-(p:ℝ)))
  obtain ⟨β₂, H2⟩ := pair_cost (m₀ := m₀) (m₁ := m₁) (r := 1) (s := s) (p := 8*p) (q := 2*p) (by omega) (by omega) (by rw [h₀]; ring)
    (by rw [h₁]; ring) Cl Cq k hσ hc hθ hd
  refine ⟨max β₁ β₂, fun A i F hb N τ T => ?_⟩
  obtain ⟨l, el⟩ : ∃ l : ℕ, l = (A.S.side N i).val := ⟨_, rfl⟩
  haveI hl : NeZero l := ⟨by rw [el]; exact (A.S.side N i).ne_zero⟩
  obtain ⟨S, -, -, -, h2, -⟩ := H1 A i F ((le_max_left _ _).trans hb) N l el
  have h3 := (H2 A i F ((le_max_right _ _).trans hb) N l el (-1) (Or.inr rfl)).2
  rw [← Nat.cast_mul m₀ m₁] at h2 h3
  rw [← el] at T ⊢
  have l0 : 0 < l := Nat.pos_of_ne_zero (NeZero.ne l)
  haveI : NeZero (6*p*l) := ⟨Nat.mul_ne_zero (NeZero.ne _) (NeZero.ne l)⟩
  haveI : NeZero (48*p*l) := ⟨Nat.mul_ne_zero (NeZero.ne _) (NeZero.ne l)⟩
  rw [show 3*(2*p)*l = 6*p*l by ring, show 6*(8*p)*l = 48*p*l by ring] at h3
  have hx2 : 2 ≤ 6*p*l := by
    calc 2 ≤ 6*p*1 := by omega
      _ ≤ 6*p*l := Nat.mul_le_mul_left _ l0
  have hy6 : 6*l ≤ 48*p*l := Nat.mul_le_mul_right _ (by omega)
  have E2 : Real.exp (-(p:ℝ)) ≤ 1/2 := by
    have b1 := Real.add_one_le_exp (p:ℝ)
    rw [Real.exp_neg, one_div]
    exact inv_anti₀ (by norm_num) (by linarith)
  have hk9 : 101 * ((8*p : ℕ) : ℝ) * Real.exp (-(3 * Real.pi * ((2*p : ℕ) : ℝ))) ≤ 1/9 := by
    refine le_trans ?_ (cond_eight hp)
    refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) (by positivity)
    push_cast
    have b3 : 0 ≤ 3 * Real.pi * p := by positivity
    linarith
  have h4 := tension_le T hy6 hx2 (Real.exp_pos _).le E2 h2 h3 hk9
  push_cast at h4
  exact low_num p16 (by exact_mod_cast l0) h4
end YM.Pairs
#print axioms YM.Pairs.tension_le
#print axioms YM.Pairs.low_num
#print axioms YM.Pairs.pair_tension_low
