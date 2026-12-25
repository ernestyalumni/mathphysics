import PairCost
import GridCirc
/-!
# YM-R110yf, part 4: costs and masses on a circle of any number of cells, on the finest lattice

`pair_sharp`, `pair_cost` and `pair_mass` (YM-R110xu) for the circle `c' l` with any `c' ≥ 1` that divides the number of copies in the second long
direction, in place of `6 p l`.  Only the Gaussian integrals are new (`ratio_six`); `cover_finest` holds for boxes of any number of cells.

* `pair_sharp_circ`: `Z_a(3q, c')² = 2 e^S Z_a(6q, c')` up to a factor `e^(±d)`, `3 e^(-3πq) ≤ S ≤ 100 c' e^(-3πq)`, and `Z_b ≤ d Z_a`;
* `pair_cost_circ`: the cost at the time `3 q l` on the circle `c' l` is between `5/2 e^(-3πq)` and `101 c' e^(-3πq)`;
* **`pair_mass_circ`**: the lowest mass on the circle `c' l` times `l` is between `π - (4 + log c')/(6q)` and `π + (4 + log c')/(3q)`;
* `pair_mass_mul`: `pair_mass` for `6 p s` copies in the second direction.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG
open YM.Sheets (LL XX exp_21)
open YMR110x (Z bx Z_pos mm NS Rows sym Abox Reads)
open scoped BigOperators

/-- What `ratio_six` gives, for all periods from `l0` on. -/
def RatioSix (σ lam A : ℝ) (c q l0 : ℕ) : Prop :=
  ∀ n : Side, l0 ≤ n.val → ∀ (a b : ℕ) [NeZero a] [NeZero b] [NeZero c], a = 3 * q → b = 6 * q →
    ∀ R : Rows, (sym R).Admissible σ lam A →
      ∃ S : ℝ, 3 * Real.exp (-(3 * Real.pi * q)) ≤ S ∧ S ≤ 100 * c * Real.exp (-(3 * Real.pi * q)) ∧ ∀ β : ℝ, 0 < β →
        quo (ZMod 2) (LL n (kr a c)) R lam β = Real.exp S * quo Unit (LL n (kr b c)) R lam β

theorem ratioSix_ex {σ lam A : ℝ} (hσ : 0 < σ) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hA : 0 ≤ A) {c q : ℕ} (hc : 0 < c) (hq : 0 < q) :
    ∃ l0 : ℕ, RatioSix σ lam A c q l0 := by
  obtain ⟨l0, h⟩ := YMR110x.ratio_six hσ hlam hlam1 hA hc hq
  exact ⟨l0, fun n hn a b _ _ _ ha hb R hR => h n hn a b ha hb R hR⟩

/-- **The comparison on the finest lattice with the main term**, on the circle of `c'` cells. -/
theorem pair_sharp_circ {m₀ m₁ a b' c' r s q : ℕ} [NeZero m₀] [NeZero m₁] [NeZero a] [NeZero b'] [NeZero c'] [NeZero r] [NeZero s]
    (hq : 0 < q) (h25 : 25 ≤ m₀ * m₁) (ha : a = 3 * q) (hb' : b' = 6 * q) (hS : m₀ = a * (2 * r)) (hL : m₀ = b' * r)
    (h₁ : m₁ = c' * s) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (qq : ℕ) (hσ : 0 < σ) (hc : 0 < c) (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1)
    {d : ℝ} (hd0 : 0 < d) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq qq i → β₁ ≤ A.levels.clock.bar →
      ∀ (N l : ℕ) [NeZero l], l = (A.S.side N i).val →
        ∃ S : ℝ, 3 * Real.exp (-(3 * Real.pi * q)) ≤ S ∧ S ≤ 100 * c' * Real.exp (-(3 * Real.pi * q)) ∧
          Near d (Z (bx (a * l) (c' * l) l) false (A.β N i N / (m₀ * m₁)) ^ 2)
            (2 * Real.exp S * Z (bx (b' * l) (c' * l) l) false (A.β N i N / (m₀ * m₁))) ∧
          Z (bx (a * l) (c' * l) l) true (A.β N i N / (m₀ * m₁)) ≤ d * Z (bx (a * l) (c' * l) l) false (A.β N i N / (m₀ * m₁)) ∧
          Z (bx (b' * l) (c' * l) l) true (A.β N i N / (m₀ * m₁)) ≤ d * Z (bx (b' * l) (c' * l) l) false (A.β N i N / (m₀ * m₁)) := by
  obtain ⟨l0, hR⟩ := ratioSix_ex hσ Cl.quadratic_pos hd hc.le (Nat.pos_of_ne_zero (NeZero.ne c')) hq
  obtain ⟨x, hx0, hx1, hx2⟩ : ∃ x : ℝ, 0 < x ∧ x ≤ 1/4 ∧ 16 * x ≤ d :=
    ⟨min (1/4) (d/16), lt_min (by norm_num) (by linarith), min_le_left _ _, by linarith [min_le_right (1/4 : ℝ) (d/16)]⟩
  obtain ⟨κ, hκ0, hκ⟩ : ∃ κ : ℝ, 0 ≤ κ ∧ Real.exp (-κ) = x :=
    ⟨-Real.log x, by linarith [Real.log_nonpos hx0.le (by linarith)], by rw [neg_neg, Real.exp_log hx0]⟩
  obtain ⟨η, hη0, hη1, hη2⟩ : ∃ η : ℝ, 0 < η ∧ η ≤ 1/1000000 ∧ 120 * η ≤ d :=
    ⟨min (1/1000000) (d/120), lt_min (by norm_num) (by linarith), min_le_left _ _, by linarith [min_le_right (1/1000000 : ℝ) (d/120)]⟩
  obtain ⟨c0, Cf, Cb, Cn, kf, kb, kn, H⟩ := sharp_of (ZMod m₀ × ZMod m₁) Cl Cq qq hσ hc hθ hd hη0 hη1 hκ0
  obtain ⟨β₁, H1⟩ := H l0
  have h36 : 25 ≤ Fintype.card (ZMod m₀ × ZMod m₁) := by rw [card_C]; exact h25
  obtain ⟨β₂, keep⟩ := sectors_keep (π := comp (ZMod m₀ × ZMod m₁)) comp_price (pairGroup_nine h36)
  refine ⟨max β₁ β₂, fun A i F hb N l _ hl => ?_⟩
  subst hl
  have W := H1 A i F ((le_max_left _ _).trans hb) N
  have k := keep A F.selected F.penalty_eq F.frame_le F.predictor_le ((le_max_right _ _).trans hb) N i
  have hκ1 : Real.exp (-κ) ≤ 1/4 := by rw [hκ]; exact hx1
  obtain ⟨S, s1, s2, s3⟩ := hR (A.S.side 0 i) W.weak.nums.l_large a b' ha hb' W.weak.rows (adm_of W.weak.dens.bounds)
  obtain ⟨n1, b1⟩ := cover_finest hS h₁ F.selected W hκ1 k
  obtain ⟨n2, b2⟩ := cover_finest hL h₁ F.selected W hκ1 k
  rw [Nat.mul_assoc 2 r s] at n1
  have hK := card_pos' (ZMod m₀ × ZMod m₁)
  have hbar := W.weak.b_pos
  have hβ : 0 < A.levels.clock.bar / (2 * (Fintype.card (ZMod m₀ × ZMod m₁) : ℝ)) := by positivity
  have c1 : Fintype.card (ZMod (2 * r) × ZMod s) = 2 * (r * s) := by rw [Fintype.card_prod, ZMod.card, ZMod.card, Nat.mul_assoc]
  have c2 : Fintype.card (ZMod r × ZMod s) = r * s := by rw [Fintype.card_prod, ZMod.card, ZMod.card]
  have hU := UK_two (P := ZMod (2 * r) × ZMod s) (P' := ZMod r × ZMod s) W.weak.rows (c0 := c0) hβ Cl.quadratic_pos hd (s3 _ hβ) c1 c2
  have hy : 0 < KK (ZMod m₀ × ZMod m₁) (A.S.side N i) /
      partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N i) (A.β N i N) := div_pos KK_pos (partition_pos _)
  have x0 := Real.exp_pos (-κ)
  have h := root_two (mul_ne_zero (NeZero.ne r) (NeZero.ne s)) hy (by linarith) (Z_pos _ _).le hU n1 n2
  rw [hκ] at h b1 b2
  refine ⟨S, s1, s2, h.mono (by positivity) (mul_nonneg (by positivity) (Z_pos _ _).le) (by linarith), ?_, ?_⟩
  · exact b1.trans (mul_le_mul_of_nonneg_right (by linarith) (Z_pos _ _).le)
  · exact b2.trans (mul_le_mul_of_nonneg_right (by linarith) (Z_pos _ _).le)

/-- **The cost on the finest lattice, on the circle of `c'` cells**, in both sectors. -/
theorem pair_cost_circ {m₀ m₁ r s c' q : ℕ} [NeZero m₀] [NeZero m₁] [NeZero r] [NeZero s] [NeZero c'] (hq : 0 < q) (h25 : 25 ≤ m₀ * m₁)
    (h₀ : m₀ = 6 * q * r) (h₁ : m₁ = c' * s) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (qq : ℕ) (hσ : 0 < σ) (hc : 0 < c) (hθ : θ₀ ≤ 1/4)
    (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq qq i → β₁ ≤ A.levels.clock.bar →
      ∀ N l : ℕ, l = (A.S.side N i).val → ∀ ε : ℝ, (ε = 1 ∨ ε = -1) →
        5/2 * Real.exp (-(3 * Real.pi * q)) ≤ YMR110x.cost (Abox l ε (A.β N i N / (m₀ * m₁))) (3*q*l) (c'*l) ∧
          YMR110x.cost (Abox l ε (A.β N i N / (m₀ * m₁))) (3*q*l) (c'*l) ≤ 101 * c' * Real.exp (-(3 * Real.pi * q)) := by
  haveI : NeZero (3*q) := ⟨by omega⟩
  haveI : NeZero (6*q) := ⟨by omega⟩
  obtain ⟨E, hE⟩ : ∃ E : ℝ, E = Real.exp (-(3 * Real.pi * q)) := ⟨_, rfl⟩
  have E0 : 0 < E := by rw [hE]; exact Real.exp_pos _
  have E1 : E ≤ 1 := by
    rw [hE, Real.exp_le_one_iff]
    have : 0 ≤ 3 * Real.pi * q := by positivity
    linarith
  have p1 : (1:ℝ) ≤ c' := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne c')
  have hpE : E ≤ c' * E := le_mul_of_one_le_left E0.le p1
  obtain ⟨β₁, H⟩ := pair_sharp_circ (m₀ := m₀) (m₁ := m₁) (a := 3*q) (b' := 6*q) (c' := c') (r := r) (s := s) hq h25 rfl rfl
    (by rw [h₀]; ring) h₀ h₁ Cl Cq qq hσ hc hθ hd (d := E/14) (by linarith)
  refine ⟨β₁, fun A i F hb N l hl ε hε => ?_⟩
  haveI : NeZero l := ⟨by rw [hl]; exact (A.S.side N i).ne_zero⟩
  haveI : NeZero (3*q*l) := ⟨Nat.mul_ne_zero (NeZero.ne _) (NeZero.ne l)⟩
  haveI : NeZero (c'*l) := ⟨Nat.mul_ne_zero (NeZero.ne _) (NeZero.ne l)⟩
  obtain ⟨S, s1, s2, h1, h2, h3⟩ := H A i F hb N l hl
  have e : ∀ t : Bool, Z (bx (6*q*l) (c'*l) l) t (A.β N i N / (m₀ * m₁)) =
      Z (bx (2*(3*q*l)) (c'*l) l) t (A.β N i N / (m₀ * m₁)) := fun t =>
    YMR110x.Z_congr (by congr 1; ring) t _
  rw [e] at h1
  rw [e, e] at h3
  have k := abs_le.1 (cost_near hε (by linarith) (by linarith) h1 h2 h3)
  rw [← hE] at s1 s2 ⊢
  constructor
  · linarith [k.1]
  · linarith [k.2]

/-- **The lowest mass from both sides on the circle of `c'` cells**, on every lattice of a history.  The copies are `ZMod (12 q) × ZMod (c' s)`. -/
theorem pair_mass_circ {m₀ m₁ c' s q : ℕ} [NeZero m₀] [NeZero m₁] [NeZero c'] [NeZero s] (hq : 0 < q) (h25 : 25 ≤ m₀ * m₁)
    (h₀ : m₀ = 12 * q) (h₁ : m₁ = c' * s) (hpq : 101 * c' * Real.exp (-(3 * Real.pi * q)) ≤ 1/9) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ)
    (qq : ℕ) (hσ : 0 < σ) (hc : 0 < c) (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq qq i → β₁ ≤ A.levels.clock.bar →
      ∀ N l : ℕ, l = (A.S.side N i).val → ∀ ε : ℝ, (ε = 1 ∨ ε = -1) →
        ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε (A.β N i N / (m₀ * m₁))) (c'*l) lam top →
          (∀ j, j ≠ top → lam j ≤ Real.exp (-(Real.pi - (4 + Real.log c') / (6 * q)) / l) * lam top) ∧
            ∃ j, j ≠ top ∧ Real.exp (-(Real.pi + (4 + Real.log c') / (3 * q)) / l) * lam top ≤ lam j := by
  haveI : NeZero (1:ℕ) := ⟨one_ne_zero⟩
  haveI : NeZero (2:ℕ) := ⟨two_ne_zero⟩
  obtain ⟨β₁, H1⟩ := pair_cost_circ (m₀ := m₀) (m₁ := m₁) (r := 2) (s := s) (c' := c') hq h25 (by rw [h₀]; ring) h₁ Cl Cq qq hσ hc hθ hd
  obtain ⟨β₂, H2⟩ := pair_cost_circ (m₀ := m₀) (m₁ := m₁) (r := 1) (s := s) (c' := c') (q := 2*q) (by omega) h25 (by rw [h₀]; ring) h₁
    Cl Cq qq hσ hc hθ hd
  refine ⟨max β₁ β₂, fun A i F hb N l hl ε hε ι lam top hr => ?_⟩
  have hl0 : 0 < l := by rw [hl]; exact (A.S.side N i).pos
  have u := H1 A i F ((le_max_left _ _).trans hb) N l hl ε hε
  have v := H2 A i F ((le_max_right _ _).trans hb) N l hl ε hε
  rw [show 3*(2*q)*l = 2*(3*q*l) by ring] at v
  exact YMR110x.mass_core hl0 (Nat.pos_of_ne_zero (NeZero.ne c')) hq hpq hr u.2 v.1 v.2

/-- `pair_mass` (YM-R110xu) with `6 p s` copies in the second direction. -/
theorem pair_mass_mul {m₀ m₁ p q s : ℕ} [NeZero m₀] [NeZero m₁] [NeZero s] (hp : 0 < p) (hq : 0 < q) (h₀ : m₀ = 12 * q)
    (h₁ : m₁ = 6 * p * s) (hpq : 101 * p * Real.exp (-(3 * Real.pi * q)) ≤ 1/9) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (qq : ℕ) (hσ : 0 < σ)
    (hc : 0 < c) (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (i : ℕ), First A Cl σ c θ₀ Cq qq i → β₁ ≤ A.levels.clock.bar →
      ∀ N l : ℕ, l = (A.S.side N i).val → ∀ ε : ℝ, (ε = 1 ∨ ε = -1) →
        ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε (A.β N i N / (m₀ * m₁))) (6*p*l) lam top →
          (∀ j, j ≠ top → lam j ≤ Real.exp (-(Real.pi - (4 + Real.log p) / (6 * q)) / l) * lam top) ∧
            ∃ j, j ≠ top ∧ Real.exp (-(Real.pi + (4 + Real.log p) / (3 * q)) / l) * lam top ≤ lam j := by
  haveI : NeZero (1:ℕ) := ⟨one_ne_zero⟩
  haveI : NeZero (2:ℕ) := ⟨two_ne_zero⟩
  obtain ⟨β₁, H1⟩ := pair_cost (m₀ := m₀) (m₁ := m₁) (r := 2) (s := s) hp hq (by rw [h₀]; ring) h₁ Cl Cq qq hσ hc hθ hd
  obtain ⟨β₂, H2⟩ := pair_cost (m₀ := m₀) (m₁ := m₁) (r := 1) (s := s) (q := 2*q) hp (by omega) (by rw [h₀]; ring) h₁
    Cl Cq qq hσ hc hθ hd
  refine ⟨max β₁ β₂, fun A i F hb N l hl ε hε ι lam top hr => ?_⟩
  have hl0 : 0 < l := by rw [hl]; exact (A.S.side N i).pos
  have u := H1 A i F ((le_max_left _ _).trans hb) N l hl ε hε
  have v := H2 A i F ((le_max_right _ _).trans hb) N l hl ε hε
  rw [show 3*(2*q)*l = 2*(3*q*l) by ring] at v
  exact YMR110x.mass_core hl0 hp hq hpq hr u.2 v.1 v.2
end YM.Pairs
#print axioms YM.Pairs.pair_sharp_circ
#print axioms YM.Pairs.pair_mass_circ
#print axioms YM.Pairs.pair_mass_mul
