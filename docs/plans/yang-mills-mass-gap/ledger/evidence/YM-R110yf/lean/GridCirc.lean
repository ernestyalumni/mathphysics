import GridTwo
import SymCirc
/-!
# YM-R110yf, part 3: the quotient of the Gaussian integrals for a side of any number of cells

`ratio_two` (YM-R110xu) for boxes of `3q` by `c` cells against boxes of `6q` by `c` cells, for every `c ≥ 1`.  For two short boxes against one
long box the quotient of the Gaussian integrals is `exp S` with `3 exp(-3πq) ≤ S ≤ 100 c exp(-3πq)` (`ratio_six`).
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open Finset YMAlt
open YM.Lattice (Side)
open YM.Sheets (LL)
open YM.Pairs (kr)
open scoped BigOperators

section Circ
variable (n : Side) {a b c q : ℕ} [NeZero a] [NeZero b] [NeZero c]

/-- The momentum in the direction with `c` cells, as a point of the grid of `gridSix`. -/
theorem mom_six (v : ℕ) : Real.pi * (2 * (v : ℝ)) / (c * n.val) = Real.pi * ((6 * v : ℕ) : ℝ) / (3 * ((c * n.val : ℕ) : ℝ)) := by
  have hc : (c : ℝ) ≠ 0 := Nat.cast_ne_zero.2 (NeZero.ne c)
  have hn : (n.val : ℝ) ≠ 0 := Nat.cast_ne_zero.2 n.ne_zero
  push_cast
  field_simp
  ring

/-- The momenta of the long box. -/
theorem mom_long_six {P : Type} (hb : b = 6 * q) (κ : Mo P (LL n (kr b c))) :
    mom κ = ![((κ.2.2 0).val : ℝ) * (Real.pi / (3 * ((q * n.val : ℕ) : ℝ))),
      Real.pi * ((6 * (κ.2.2 1).val : ℕ) : ℝ) / (3 * ((c * n.val : ℕ) : ℝ)), Real.pi * ((2 * (κ.2.2 2).val + hs 2 κ.2.1 : ℕ) : ℝ) / n.val,
      Real.pi * ((2 * (κ.2.2 3).val + hs 3 κ.2.1 : ℕ) : ℝ) / n.val] := by
  have hb' : (b : ℝ) = 6 * q := by rw [hb, Nat.cast_mul]; rfl
  have e0 : ∀ v : ℝ, Real.pi * (2 * v) / (b * n.val) = v * (Real.pi / (3 * ((q * n.val : ℕ) : ℝ))) := by
    intro v; rw [hb', Nat.cast_mul]; ring
  rw [mom_kr n κ, e0, mom_six n]

/-- The momenta of the short box. -/
theorem mom_short_six {P : Type} (ha : a = 3 * q) (κ : Mo P (LL n (kr a c))) :
    mom κ = ![((2 * (κ.2.2 0).val : ℕ) : ℝ) * (Real.pi / (3 * ((q * n.val : ℕ) : ℝ))),
      Real.pi * ((6 * (κ.2.2 1).val : ℕ) : ℝ) / (3 * ((c * n.val : ℕ) : ℝ)), Real.pi * ((2 * (κ.2.2 2).val + hs 2 κ.2.1 : ℕ) : ℝ) / n.val,
      Real.pi * ((2 * (κ.2.2 3).val + hs 3 κ.2.1 : ℕ) : ℝ) / n.val] := by
  have ha' : (a : ℝ) = 3 * q := by rw [ha, Nat.cast_mul]; rfl
  have e0 : ∀ v : ℕ, Real.pi * (2 * (v : ℝ)) / (a * n.val) = ((2 * v : ℕ) : ℝ) * (Real.pi / (3 * ((q * n.val : ℕ) : ℝ))) := by
    intro v; rw [ha']; push_cast; ring
  rw [mom_kr n κ, e0, mom_six n]

/-- The sum over the momenta of two short boxes minus that of the long box. -/
theorem grid_six (ha : a = 3 * q) (hb : b = 6 * q) (F : (Fin 4 → ℝ) → ℝ) :
    ∑ κ : Mo (ZMod 2) (LL n (kr a c)), F (mom κ) - ∑ κ : Mo Unit (LL n (kr b c)), F (mom κ) =
      altSix n.val (c * n.val) (q * n.val) (fun t x y z => F ![t, x, y, z]) := by
  let Φ : ℕ → ℕ → ℕ → ℕ → ℝ := fun k k2 m3 m4 => F ![(k : ℝ) * (Real.pi / (3 * ((q * n.val : ℕ) : ℝ))),
    Real.pi * k2 / (3 * ((c * n.val : ℕ) : ℝ)), Real.pi * m3 / n.val, Real.pi * m4 / n.val]
  have sa : a * n.val = 3 * (q * n.val) := by rw [ha]; ring
  have sb : b * n.val = 6 * (q * n.val) := by rw [hb]; ring
  have hD : ∑ κ : Mo Unit (LL n (kr b c)), F (mom κ) = ∑ s : Fin 3, ∑ k2 ∈ range (c * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
      ∑ k ∈ range (6 * (q * n.val)), Φ k (6 * k2) (2 * v2 + hs 2 s) (2 * v3 + hs 3 s) := by
    rw [Fintype.sum_prod_type, Fintype.sum_unique, Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun s _ => ?_
    have h := sum_box (L := LL n (kr b c)) fun v => Φ (v 0) (6 * v 1) (2 * v 2 + hs 2 s) (2 * v 3 + hs 3 s)
    have h2 : (∑ x : Box (LL n (kr b c)), F (mom ((default, s, x) : Mo Unit (LL n (kr b c))))) =
        ∑ x : Box (LL n (kr b c)), Φ (x 0).val (6 * (x 1).val) (2 * (x 2).val + hs 2 s) (2 * (x 3).val + hs 3 s) :=
      Finset.sum_congr rfl fun x _ => congrArg F (mom_long_six n hb (default, s, x))
    rw [h2]; refine h.trans ?_
    change ∑ v1 ∈ range (c * n.val), ∑ v2 ∈ range (1 * n.val), ∑ v3 ∈ range (1 * n.val), ∑ v0 ∈ range (b * n.val), _ = _
    rw [one_mul, sb]; rfl
  have hB : ∑ κ : Mo (ZMod 2) (LL n (kr a c)), F (mom κ) = ∑ s : Fin 3, ∑ k2 ∈ range (c * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
      2 * ∑ k ∈ range (3 * (q * n.val)), Φ (2 * k) (6 * k2) (2 * v2 + hs 2 s) (2 * v3 + hs 3 s) := by
    have e : ∀ r : ZMod 2, ∑ y : Fin 3 × Box (LL n (kr a c)), F (mom ((r, y) : Mo (ZMod 2) (LL n (kr a c)))) =
        ∑ s : Fin 3, ∑ k2 ∈ range (c * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
          ∑ k ∈ range (3 * (q * n.val)), Φ (2 * k) (6 * k2) (2 * v2 + hs 2 s) (2 * v3 + hs 3 s) := by
      intro r
      rw [Fintype.sum_prod_type]
      refine Finset.sum_congr rfl fun s _ => ?_
      have h := sum_box (L := LL n (kr a c)) fun v => Φ (2 * v 0) (6 * v 1) (2 * v 2 + hs 2 s) (2 * v 3 + hs 3 s)
      have h2 : (∑ x : Box (LL n (kr a c)), F (mom ((r, s, x) : Mo (ZMod 2) (LL n (kr a c))))) =
          ∑ x : Box (LL n (kr a c)), Φ (2 * (x 0).val) (6 * (x 1).val) (2 * (x 2).val + hs 2 s) (2 * (x 3).val + hs 3 s) :=
        Finset.sum_congr rfl fun x _ => congrArg F (mom_short_six n ha (r, s, x))
      rw [h2]; refine h.trans ?_
      change ∑ v1 ∈ range (c * n.val), ∑ v2 ∈ range (1 * n.val), ∑ v3 ∈ range (1 * n.val), ∑ v0 ∈ range (a * n.val), _ = _
      rw [one_mul, sa]; rfl
    rw [Fintype.sum_prod_type, Finset.sum_congr rfl fun r _ => e r, Finset.sum_const, Finset.card_univ, ZMod.card, two_nsmul,
      ← Finset.sum_add_distrib]
    simp only [two_mul (Finset.sum _ _), Finset.sum_add_distrib]
  rw [hB, hD, ← Finset.sum_sub_distrib]
  have e3 : ∀ s : Fin 3, (∑ k2 ∈ range (c * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
      2 * ∑ k ∈ range (3 * (q * n.val)), Φ (2 * k) (6 * k2) (2 * v2 + hs 2 s) (2 * v3 + hs 3 s)) -
      (∑ k2 ∈ range (c * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
        ∑ k ∈ range (6 * (q * n.val)), Φ k (6 * k2) (2 * v2 + hs 2 s) (2 * v3 + hs 3 s)) =
      ∑ k2 ∈ range (c * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
        ∑ k ∈ range (6 * (q * n.val)), (-1 : ℝ) ^ k * Φ k (6 * k2) (2 * v2 + hs 2 s) (2 * v3 + hs 3 s) := by
    intro s
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun k2 _ => ?_
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun v2 _ => ?_
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun v3 _ => ?_
    have := sum_alt (3 * (q * n.val)) fun k => Φ k (6 * k2) (2 * v2 + hs 2 s) (2 * v3 + hs 3 s)
    rw [show 2 * (3 * (q * n.val)) = 6 * (q * n.val) by ring] at this
    exact this
  rw [Finset.sum_congr rfl fun s _ => e3 s, Finset.sum_comm]
  unfold altSix gridSix
  refine Finset.sum_congr rfl fun k2 _ => ?_
  exact (sum_odd n.val fun m3 m4 => ∑ k ∈ range (6 * (q * n.val)), (-1 : ℝ) ^ k * Φ k (6 * k2) m3 m4).symm
end Circ

/-- **The Gaussian cost of one doubling of the length**, from below and from above, on a circle of `c` cells. -/
theorem ratio_six {σ lam C : ℝ} (hσ : 0 < σ) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hC : 0 ≤ C) {c q : ℕ} (hc : 0 < c) (hq : 0 < q) :
    ∃ l0 : ℕ, ∀ n : Side, l0 ≤ n.val → ∀ (a b : ℕ) [NeZero a] [NeZero b] [NeZero c], a = 3 * q → b = 6 * q →
      ∀ R : Rows, (sym R).Admissible σ lam C →
        ∃ S : ℝ, 3 * Real.exp (-(3 * Real.pi * q)) ≤ S ∧ S ≤ 100 * c * Real.exp (-(3 * Real.pi * q)) ∧ ∀ β : ℝ, 0 < β →
          gint (TT (P := ZMod 2) (L := LL n (kr a c)) (𝕜 := ℝ) R lam) β / gint (GG (P := ZMod 2) (L := LL n (kr a c)) (𝕜 := ℝ)) β =
            Real.exp S * (gint (TT (P := Unit) (L := LL n (kr b c)) (𝕜 := ℝ) R lam) β / gint (GG (P := Unit) (L := LL n (kr b c)) (𝕜 := ℝ)) β) := by
  obtain ⟨l0, hl0⟩ := symbol_six hσ hlam hlam1 hC hc hq
  refine ⟨l0, fun n hn a b _ _ _ ha hb R hR => ?_⟩
  have h := hl0 YM.Signed (sym R) hR n.val (c * n.val) (q * n.val) hn rfl rfl
  have h1 := grid_six n (c := c) ha hb fun v => Real.log (((sym R).KR lam v).det).re - 2 * Real.log (wR v)
  rw [← h1] at h
  refine ⟨_, h.1, h.2, fun β hβ => ?_⟩
  rw [quotient R hβ hlam hlam1, quotient R hβ hlam hlam1, card_two n ha hb, mul_left_comm, ← Real.exp_add]
  congr 2
  ring
end YMR110x
#print axioms YMR110x.ratio_six
