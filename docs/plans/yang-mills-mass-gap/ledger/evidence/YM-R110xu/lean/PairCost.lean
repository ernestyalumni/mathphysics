import PairSharp
import PairFinal
import MassCore
/-!
# YM-R110xu, part 6: the costs on the finest lattice, and the lowest mass from both sides

* `cost_near`: from the class a and class b partition functions to the cost in both sectors `ε` of electric flux;
* `pair_cost`: the cost at the time `3 q l` on the circle `6 p l` is between `5/2 e^(-3πq)` and `101 p e^(-3πq)`, on the finest lattice of
  every selected history with a large bar and a short period, for every depth;
* **`pair_mass`**: for the group with the copies `ZMod (12 q) × ZMod (6 p)`, on the finest lattice, for every depth, in both sectors, on the
  circle `6 p l`: the lowest mass times `l` is between `π - (4 + log p)/(6q)` and `π + (4 + log p)/(3q)`.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG
open YMR110x (Z bx Z_pos Abox Reads)

/-- The partition function of a sector of electric flux, if class b is small. -/
theorem half_log {ε a b d : ℝ} (hε : ε = 1 ∨ ε = -1) (hd0 : 0 ≤ d) (hd : d ≤ 1/2) (ha : 0 < a) (hb : 0 ≤ b) (h : b ≤ d * a) :
    |Real.log ((a + ε * b) / 2) - (Real.log a - Real.log 2)| ≤ 2 * d := by
  have h1 : |a - (a + ε * b)| ≤ d * a := by
    rcases hε with rfl | rfl
    · rw [show a - (a + 1 * b) = -b by ring, abs_neg, abs_of_nonneg hb]; exact h
    · rw [show a - (a + -1 * b) = b by ring, abs_of_nonneg hb]; exact h
  have h2 := near_of_abs ha.le hd0 hd h1
  have h3 : 0 < a + ε * b := by
    have h4 := (abs_le.1 h1).2
    have h5 : d * a ≤ 1/2 * a := mul_le_mul_of_nonneg_right hd ha.le
    linarith
  have h6 := abs_le.1 (h2.log ha h3)
  rw [Real.log_div h3.ne' (by norm_num)]
  exact abs_le.2 ⟨by linarith [h6.2], by linarith [h6.1]⟩

/-- **The cost in both sectors**, from the two boxes of class a, if the boxes of class b are small. -/
theorem cost_near {l x y : ℕ} [NeZero l] [NeZero x] [NeZero y] {ε β S d : ℝ} (hε : ε = 1 ∨ ε = -1) (hd0 : 0 ≤ d) (hd : d ≤ 1/2)
    (h : Near d (Z (bx x y l) false β ^ 2) (2 * Real.exp S * Z (bx (2*x) y l) false β))
    (h1 : Z (bx x y l) true β ≤ d * Z (bx x y l) false β) (h2 : Z (bx (2*x) y l) true β ≤ d * Z (bx (2*x) y l) false β) :
    |YMR110x.cost (Abox l ε β) x y - S| ≤ 7 * d := by
  have a0 := Z_pos (L := bx x y l) false β
  have b0 := Z_pos (L := bx x y l) true β
  have c0 := Z_pos (L := bx (2*x) y l) false β
  have d0 := Z_pos (L := bx (2*x) y l) true β
  have k1 := abs_le.1 (half_log hε hd0 hd a0 b0.le h1)
  have k2 := abs_le.1 (half_log hε hd0 hd c0 d0.le h2)
  have k3 := h.log (pow_pos a0 2) (mul_pos (mul_pos two_pos (Real.exp_pos S)) c0)
  rw [Real.log_pow, Real.log_mul (mul_pos two_pos (Real.exp_pos S)).ne' c0.ne', Real.log_mul two_ne_zero (Real.exp_pos S).ne',
    Real.log_exp] at k3
  have k4 := abs_le.1 k3
  push_cast at k4
  unfold YMR110x.cost
  rw [YMR110x.Abox_eq, YMR110x.Abox_eq]
  exact abs_le.2 ⟨by linarith [k1.1, k1.2, k2.1, k2.2, k4.1, k4.2], by linarith [k1.1, k1.2, k2.1, k2.2, k4.1, k4.2]⟩

/-- **The cost on the finest lattice**, for every selected history with a large bar and a short period, for every depth `N`, in both
sectors: it is `S`, the sum over the grid, up to `e^(-3πq) / 2`. -/
theorem pair_cost {m₀ m₁ r s p q : ℕ} [NeZero m₀] [NeZero m₁] [NeZero r] [NeZero s] (hp : 0 < p) (hq : 0 < q) (h₀ : m₀ = 6 * q * r)
    (h₁ : m₁ = 6 * p * s) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (qq : ℕ) (hσ : 0 < σ) (hc : 0 < c) (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq qq i → β₁ ≤ A.levels.clock.bar →
      ∀ N l : ℕ, l = (A.S.side N i).val → ∀ ε : ℝ, (ε = 1 ∨ ε = -1) →
        5/2 * Real.exp (-(3 * Real.pi * q)) ≤ YMR110x.cost (Abox l ε (A.β N i N / (m₀ * m₁))) (3*q*l) (6*p*l) ∧
          YMR110x.cost (Abox l ε (A.β N i N / (m₀ * m₁))) (3*q*l) (6*p*l) ≤ 101 * p * Real.exp (-(3 * Real.pi * q)) := by
  haveI : NeZero (3*q) := ⟨by omega⟩
  haveI : NeZero (6*q) := ⟨by omega⟩
  haveI : NeZero (6*p) := ⟨by omega⟩
  obtain ⟨E, hE⟩ : ∃ E : ℝ, E = Real.exp (-(3 * Real.pi * q)) := ⟨_, rfl⟩
  have E0 : 0 < E := by rw [hE]; exact Real.exp_pos _
  have E1 : E ≤ 1 := by
    rw [hE, Real.exp_le_one_iff]
    have : 0 ≤ 3 * Real.pi * q := by positivity
    linarith
  have p1 : (1:ℝ) ≤ p := by exact_mod_cast hp
  have hpE : E ≤ p * E := le_mul_of_one_le_left E0.le p1
  obtain ⟨β₁, H⟩ := pair_sharp (m₀ := m₀) (m₁ := m₁) (a := 3*q) (b' := 6*q) (c' := 6*p) (r := r) (s := s) hp hq rfl rfl rfl
    (by rw [h₀]; ring) h₀ h₁ Cl Cq qq hσ hc hθ hd (d := E/14) (by linarith)
  refine ⟨β₁, fun A i F hb N l hl ε hε => ?_⟩
  haveI : NeZero l := ⟨by rw [hl]; exact (A.S.side N i).ne_zero⟩
  haveI : NeZero (3*q*l) := ⟨Nat.mul_ne_zero (NeZero.ne _) (NeZero.ne l)⟩
  haveI : NeZero (6*p*l) := ⟨Nat.mul_ne_zero (NeZero.ne _) (NeZero.ne l)⟩
  obtain ⟨S, s1, s2, h1, h2, h3⟩ := H A i F hb N l hl
  have e : ∀ t : Bool, Z (bx (6*q*l) (6*p*l) l) t (A.β N i N / (m₀ * m₁)) =
      Z (bx (2*(3*q*l)) (6*p*l) l) t (A.β N i N / (m₀ * m₁)) := fun t =>
    YMR110x.Z_congr (by congr 1; ring) t _
  rw [e] at h1
  rw [e, e] at h3
  have k := abs_le.1 (cost_near hε (by linarith) (by linarith) h1 h2 h3)
  rw [← hE] at s1 s2 ⊢
  constructor
  · linarith [k.1]
  · linarith [k.2]

/-- **The lowest mass from both sides, on every lattice of a history.**  The copies are `ZMod (12 q) × ZMod (6 p)`. -/
theorem pair_mass {m₀ m₁ p q : ℕ} [NeZero m₀] [NeZero m₁] (hp : 0 < p) (hq : 0 < q) (h₀ : m₀ = 12 * q) (h₁ : m₁ = 6 * p)
    (hpq : 101 * p * Real.exp (-(3 * Real.pi * q)) ≤ 1/9) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (qq : ℕ) (hσ : 0 < σ) (hc : 0 < c)
    (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq qq i → β₁ ≤ A.levels.clock.bar →
      ∀ N l : ℕ, l = (A.S.side N i).val → ∀ ε : ℝ, (ε = 1 ∨ ε = -1) →
        ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε (A.β N i N / (m₀ * m₁))) (6*p*l) lam top →
          (∀ j, j ≠ top → lam j ≤ Real.exp (-(Real.pi - (4 + Real.log p) / (6 * q)) / l) * lam top) ∧
            ∃ j, j ≠ top ∧ Real.exp (-(Real.pi + (4 + Real.log p) / (3 * q)) / l) * lam top ≤ lam j := by
  haveI : NeZero (1:ℕ) := ⟨one_ne_zero⟩
  haveI : NeZero (2:ℕ) := ⟨two_ne_zero⟩
  obtain ⟨β₁, H1⟩ := pair_cost (m₀ := m₀) (m₁ := m₁) (r := 2) (s := 1) hp hq (by rw [h₀]; ring) (by rw [h₁]; ring) Cl Cq qq hσ hc hθ hd
  obtain ⟨β₂, H2⟩ := pair_cost (m₀ := m₀) (m₁ := m₁) (r := 1) (s := 1) (q := 2*q) hp (by omega) (by rw [h₀]; ring) (by rw [h₁]; ring)
    Cl Cq qq hσ hc hθ hd
  refine ⟨max β₁ β₂, fun A i F hb N l hl ε hε ι lam top hr => ?_⟩
  have hl0 : 0 < l := by rw [hl]; exact (A.S.side N i).pos
  have u := H1 A i F ((le_max_left _ _).trans hb) N l hl ε hε
  have v := H2 A i F ((le_max_right _ _).trans hb) N l hl ε hε
  rw [show 3*(2*q)*l = 2*(3*q*l) by ring] at v
  exact YMR110x.mass_core hl0 hp hq hpq hr u.2 v.1 v.2
end YM.Pairs
#print axioms YM.Pairs.cost_near
#print axioms YM.Pairs.pair_cost
#print axioms YM.Pairs.pair_mass
