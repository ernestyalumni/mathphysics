import Grid
import PairRect
import SymTwo
/-!
# YM-R110xu, part 3: the quotient of the Gaussian integrals for long boxes

A box of `a` by `c` cubes, `a = 3q`, `c = 6p`, and a box of `b = 6q` by `c` cubes.  The momenta of the short box are those momenta
of the long box whose first number is even.  So for two short boxes against one long box the quotient of the Gaussian integrals is
`exp S`, where `S` is the alternating sum of `symbol_two`, and `ratio_two`:

    3 exp(-3πq) ≤ S ≤ 100 p exp(-3πq).

`S` does not depend on the coupling.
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

section Long
variable (n : Side) {a b c p q : ℕ} [NeZero a] [NeZero b] [NeZero c]

/-- The momenta of a box of `a` by `c` cubes. -/
theorem mom_kr {P : Type} (κ : Mo P (LL n (kr a c))) : mom κ = ![Real.pi * (2 * ((κ.2.2 0).val : ℝ)) / (a * n.val),
    Real.pi * (2 * ((κ.2.2 1).val : ℝ)) / (c * n.val), Real.pi * ((2 * (κ.2.2 2).val + hs 2 κ.2.1 : ℕ) : ℝ) / n.val,
    Real.pi * ((2 * (κ.2.2 3).val + hs 3 κ.2.1 : ℕ) : ℝ) / n.val] := by
  funext j
  fin_cases j
  · change Real.pi * (2 * ((κ.2.2 0).val : ℝ) + ((0 : ℕ) : ℝ)) / ((a * n.val : ℕ) : ℝ) = Real.pi * (2 * ((κ.2.2 0).val : ℝ)) / (a * n.val)
    rw [Nat.cast_zero, add_zero, Nat.cast_mul]
  · change Real.pi * (2 * ((κ.2.2 1).val : ℝ) + ((0 : ℕ) : ℝ)) / ((c * n.val : ℕ) : ℝ) = Real.pi * (2 * ((κ.2.2 1).val : ℝ)) / (c * n.val)
    rw [Nat.cast_zero, add_zero, Nat.cast_mul]
  · change Real.pi * (2 * ((κ.2.2 2).val : ℝ) + ((hs 2 κ.2.1 : ℕ) : ℝ)) / ((1 * n.val : ℕ) : ℝ) = Real.pi * ((2 * (κ.2.2 2).val + hs 2 κ.2.1 : ℕ) : ℝ) / n.val
    push_cast; rw [one_mul]
  · change Real.pi * (2 * ((κ.2.2 3).val : ℝ) + ((hs 3 κ.2.1 : ℕ) : ℝ)) / ((1 * n.val : ℕ) : ℝ) = Real.pi * ((2 * (κ.2.2 3).val + hs 3 κ.2.1 : ℕ) : ℝ) / n.val
    push_cast; rw [one_mul]

/-- The momenta of the long box. -/
theorem mom_long {P : Type} (hb : b = 6 * q) (hc : c = 6 * p) (κ : Mo P (LL n (kr b c))) :
    mom κ = ![((κ.2.2 0).val : ℝ) * (Real.pi / (3 * ((q * n.val : ℕ) : ℝ))),
      Real.pi * ((κ.2.2 1).val : ℝ) / (3 * ((p * n.val : ℕ) : ℝ)), Real.pi * ((2 * (κ.2.2 2).val + hs 2 κ.2.1 : ℕ) : ℝ) / n.val,
      Real.pi * ((2 * (κ.2.2 3).val + hs 3 κ.2.1 : ℕ) : ℝ) / n.val] := by
  have hb' : (b : ℝ) = 6 * q := by rw [hb, Nat.cast_mul]; rfl
  have hc' : (c : ℝ) = 6 * p := by rw [hc, Nat.cast_mul]; rfl
  have e0 : ∀ v : ℝ, Real.pi * (2 * v) / (b * n.val) = v * (Real.pi / (3 * ((q * n.val : ℕ) : ℝ))) := by
    intro v; rw [hb', Nat.cast_mul]; ring
  have e1 : ∀ v : ℝ, Real.pi * (2 * v) / (c * n.val) = Real.pi * v / (3 * ((p * n.val : ℕ) : ℝ)) := by
    intro v; rw [hc', Nat.cast_mul]; ring
  rw [mom_kr n κ, e0, e1]

/-- The momenta of the short box. -/
theorem mom_short {P : Type} (ha : a = 3 * q) (hc : c = 6 * p) (κ : Mo P (LL n (kr a c))) :
    mom κ = ![((2 * (κ.2.2 0).val : ℕ) : ℝ) * (Real.pi / (3 * ((q * n.val : ℕ) : ℝ))),
      Real.pi * ((κ.2.2 1).val : ℝ) / (3 * ((p * n.val : ℕ) : ℝ)), Real.pi * ((2 * (κ.2.2 2).val + hs 2 κ.2.1 : ℕ) : ℝ) / n.val,
      Real.pi * ((2 * (κ.2.2 3).val + hs 3 κ.2.1 : ℕ) : ℝ) / n.val] := by
  have ha' : (a : ℝ) = 3 * q := by rw [ha, Nat.cast_mul]; rfl
  have hc' : (c : ℝ) = 6 * p := by rw [hc, Nat.cast_mul]; rfl
  have e0 : ∀ v : ℕ, Real.pi * (2 * (v : ℝ)) / (a * n.val) = ((2 * v : ℕ) : ℝ) * (Real.pi / (3 * ((q * n.val : ℕ) : ℝ))) := by
    intro v; rw [ha']; push_cast; ring
  have e1 : ∀ v : ℝ, Real.pi * (2 * v) / (c * n.val) = Real.pi * v / (3 * ((p * n.val : ℕ) : ℝ)) := by
    intro v; rw [hc', Nat.cast_mul]; ring
  rw [mom_kr n κ, e0, e1]

/-- The sum over the momenta of two short boxes minus that of the long box. -/
theorem grid_two (ha : a = 3 * q) (hb : b = 6 * q) (hc : c = 6 * p) (F : (Fin 4 → ℝ) → ℝ) :
    ∑ κ : Mo (ZMod 2) (LL n (kr a c)), F (mom κ) - ∑ κ : Mo Unit (LL n (kr b c)), F (mom κ) =
      altGrid n.val (p * n.val) (q * n.val) (fun t x y z => F ![t, x, y, z]) := by
  let Φ : ℕ → ℕ → ℕ → ℕ → ℝ := fun k k2 m3 m4 => F ![(k : ℝ) * (Real.pi / (3 * ((q * n.val : ℕ) : ℝ))),
    Real.pi * k2 / (3 * ((p * n.val : ℕ) : ℝ)), Real.pi * m3 / n.val, Real.pi * m4 / n.val]
  have sa : a * n.val = 3 * (q * n.val) := by rw [ha]; ring
  have sb : b * n.val = 6 * (q * n.val) := by rw [hb]; ring
  have sc : c * n.val = 6 * (p * n.val) := by rw [hc]; ring
  have hD : ∑ κ : Mo Unit (LL n (kr b c)), F (mom κ) = ∑ s : Fin 3, ∑ k2 ∈ range (6 * (p * n.val)), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
      ∑ k ∈ range (6 * (q * n.val)), Φ k k2 (2 * v2 + hs 2 s) (2 * v3 + hs 3 s) := by
    rw [Fintype.sum_prod_type, Fintype.sum_unique, Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun s _ => ?_
    have h := sum_box (L := LL n (kr b c)) fun v => Φ (v 0) (v 1) (2 * v 2 + hs 2 s) (2 * v 3 + hs 3 s)
    have h2 : (∑ x : Box (LL n (kr b c)), F (mom ((default, s, x) : Mo Unit (LL n (kr b c))))) =
        ∑ x : Box (LL n (kr b c)), Φ (x 0).val (x 1).val (2 * (x 2).val + hs 2 s) (2 * (x 3).val + hs 3 s) :=
      Finset.sum_congr rfl fun x _ => congrArg F (mom_long n hb hc (default, s, x))
    rw [h2]; refine h.trans ?_
    change ∑ v1 ∈ range (c * n.val), ∑ v2 ∈ range (1 * n.val), ∑ v3 ∈ range (1 * n.val), ∑ v0 ∈ range (b * n.val), _ = _
    rw [one_mul, sc, sb]; rfl
  have hB : ∑ κ : Mo (ZMod 2) (LL n (kr a c)), F (mom κ) = ∑ s : Fin 3, ∑ k2 ∈ range (6 * (p * n.val)), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
      2 * ∑ k ∈ range (3 * (q * n.val)), Φ (2 * k) k2 (2 * v2 + hs 2 s) (2 * v3 + hs 3 s) := by
    have e : ∀ r : ZMod 2, ∑ y : Fin 3 × Box (LL n (kr a c)), F (mom ((r, y) : Mo (ZMod 2) (LL n (kr a c)))) =
        ∑ s : Fin 3, ∑ k2 ∈ range (6 * (p * n.val)), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
          ∑ k ∈ range (3 * (q * n.val)), Φ (2 * k) k2 (2 * v2 + hs 2 s) (2 * v3 + hs 3 s) := by
      intro r
      rw [Fintype.sum_prod_type]
      refine Finset.sum_congr rfl fun s _ => ?_
      have h := sum_box (L := LL n (kr a c)) fun v => Φ (2 * v 0) (v 1) (2 * v 2 + hs 2 s) (2 * v 3 + hs 3 s)
      have h2 : (∑ x : Box (LL n (kr a c)), F (mom ((r, s, x) : Mo (ZMod 2) (LL n (kr a c))))) =
          ∑ x : Box (LL n (kr a c)), Φ (2 * (x 0).val) (x 1).val (2 * (x 2).val + hs 2 s) (2 * (x 3).val + hs 3 s) :=
        Finset.sum_congr rfl fun x _ => congrArg F (mom_short n ha hc (r, s, x))
      rw [h2]; refine h.trans ?_
      change ∑ v1 ∈ range (c * n.val), ∑ v2 ∈ range (1 * n.val), ∑ v3 ∈ range (1 * n.val), ∑ v0 ∈ range (a * n.val), _ = _
      rw [one_mul, sc, sa]; rfl
    rw [Fintype.sum_prod_type, Finset.sum_congr rfl fun r _ => e r, Finset.sum_const, Finset.card_univ, ZMod.card, two_nsmul,
      ← Finset.sum_add_distrib]
    simp only [two_mul (Finset.sum _ _), Finset.sum_add_distrib]
  rw [hB, hD, ← Finset.sum_sub_distrib]
  have e3 : ∀ s : Fin 3, (∑ k2 ∈ range (6 * (p * n.val)), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
      2 * ∑ k ∈ range (3 * (q * n.val)), Φ (2 * k) k2 (2 * v2 + hs 2 s) (2 * v3 + hs 3 s)) -
      (∑ k2 ∈ range (6 * (p * n.val)), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
        ∑ k ∈ range (6 * (q * n.val)), Φ k k2 (2 * v2 + hs 2 s) (2 * v3 + hs 3 s)) =
      ∑ k2 ∈ range (6 * (p * n.val)), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
        ∑ k ∈ range (6 * (q * n.val)), (-1 : ℝ) ^ k * Φ k k2 (2 * v2 + hs 2 s) (2 * v3 + hs 3 s) := by
    intro s
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun k2 _ => ?_
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun v2 _ => ?_
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun v3 _ => ?_
    have := sum_alt (3 * (q * n.val)) fun k => Φ k k2 (2 * v2 + hs 2 s) (2 * v3 + hs 3 s)
    rw [show 2 * (3 * (q * n.val)) = 6 * (q * n.val) by ring] at this
    exact this
  rw [Finset.sum_congr rfl fun s _ => e3 s, Finset.sum_comm]
  unfold altGrid gridTwo
  refine Finset.sum_congr rfl fun k2 _ => ?_
  exact (sum_odd n.val fun m3 m4 => ∑ k ∈ range (6 * (q * n.val)), (-1 : ℝ) ^ k * Φ k k2 m3 m4).symm

theorem card_two (ha : a = 3 * q) (hb : b = 6 * q) :
    Fintype.card (Vx (ZMod 2) (LL n (kr a c))) = Fintype.card (Vx Unit (LL n (kr b c))) := by
  simp only [Fintype.card_prod, ZMod.card, Fintype.card_unit, Fintype.card_pi, Fin.prod_univ_four]
  change 2 * ((a * n.val) * (c * n.val) * (1 * n.val) * (1 * n.val)) = 1 * ((b * n.val) * (c * n.val) * (1 * n.val) * (1 * n.val))
  have h : b = 2 * a := by omega
  rw [h]; ring
end Long

/-- **The Gaussian cost of one doubling of the length, from below and from above.** -/
theorem ratio_two {σ lam C : ℝ} (hσ : 0 < σ) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hC : 0 ≤ C) {p q : ℕ} (hp : 0 < p) (hq : 0 < q) :
    ∃ l0 : ℕ, ∀ n : Side, l0 ≤ n.val → ∀ (a b c : ℕ) [NeZero a] [NeZero b] [NeZero c], a = 3 * q → b = 6 * q → c = 6 * p →
      ∀ R : Rows, (sym R).Admissible σ lam C →
        ∃ S : ℝ, 3 * Real.exp (-(3 * Real.pi * q)) ≤ S ∧ S ≤ 100 * p * Real.exp (-(3 * Real.pi * q)) ∧ ∀ β : ℝ, 0 < β →
          gint (TT (P := ZMod 2) (L := LL n (kr a c)) (𝕜 := ℝ) R lam) β / gint (GG (P := ZMod 2) (L := LL n (kr a c)) (𝕜 := ℝ)) β =
            Real.exp S * (gint (TT (P := Unit) (L := LL n (kr b c)) (𝕜 := ℝ) R lam) β / gint (GG (P := Unit) (L := LL n (kr b c)) (𝕜 := ℝ)) β) := by
  obtain ⟨l0, hl0⟩ := symbol_two hσ hlam hlam1 hC hp hq
  refine ⟨l0, fun n hn a b c _ _ _ ha hb hc R hR => ?_⟩
  have h := hl0 YM.Signed (sym R) hR n.val (p * n.val) (q * n.val) hn rfl rfl
  have h1 := grid_two n ha hb hc fun v => Real.log (((sym R).KR lam v).det).re - 2 * Real.log (wR v)
  rw [← h1] at h
  refine ⟨_, h.1, h.2, fun β hβ => ?_⟩
  rw [quotient R hβ hlam hlam1, quotient R hβ hlam hlam1, card_two n ha hb, mul_left_comm, ← Real.exp_add]
  congr 2
  ring
end YMR110x
#print axioms YMR110x.ratio_two
