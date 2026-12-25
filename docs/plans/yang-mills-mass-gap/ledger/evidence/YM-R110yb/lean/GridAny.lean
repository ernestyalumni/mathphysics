import Grid
import PairRect
import PairQuo
import GridTwo
import SymAny
/-!
# YM-R110yb, part 4: the quotient of the Gaussian integrals, `j` short boxes against one long box

`quo P L R lam β` (YM-R110xz) is the Gaussian integral of the averaged action over that of the gauge directions, for the fields on the
boxes `P × Box L`.

* `sum_any`: the sum over the momenta of the box `(j n, c n, n, n)` with its three colors, as a sum over a grid;
* **`quo_any`**: `quo (1, c)^j ≤ exp (K j) quo (j, c)`, with a constant that depends on the constants of the action and on `c`, but not on
  `j`, on the side `n` and on the coupling.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open Finset YMAlt
open YM.Lattice (Side)
open YM.Sheets (LL)
open YM.Pairs (kr quo)
open scoped BigOperators

section Any
variable (n : Side) (j c : ℕ) [NeZero j] [NeZero c]

/-- The sum over the momenta of a box. -/
theorem sum_any (F : (Fin 4 → ℝ) → ℝ) :
    ∑ κ : Mo Unit (LL n (kr j c)), F (mom κ) = gs c j n.val (fun t x y z => F ![t, x, y, z]) := by
  let Φ : ℕ → ℕ → ℕ → ℕ → ℝ := fun k k2 m3 m4 => F ![2 * Real.pi * k / ((j * n.val : ℕ) : ℝ),
    2 * Real.pi * k2 / ((c * n.val : ℕ) : ℝ), Real.pi * m3 / n.val, Real.pi * m4 / n.val]
  have hm : ∀ κ : Mo Unit (LL n (kr j c)), mom κ = ![2 * Real.pi * ((κ.2.2 0).val : ℝ) / ((j * n.val : ℕ) : ℝ),
      2 * Real.pi * ((κ.2.2 1).val : ℝ) / ((c * n.val : ℕ) : ℝ), Real.pi * ((2 * (κ.2.2 2).val + hs 2 κ.2.1 : ℕ) : ℝ) / n.val,
      Real.pi * ((2 * (κ.2.2 3).val + hs 3 κ.2.1 : ℕ) : ℝ) / n.val] := by
    intro κ
    have e : ∀ (v : ℝ) (x : ℕ), Real.pi * (2 * v) / (x * n.val) = 2 * Real.pi * v / ((x * n.val : ℕ) : ℝ) := by
      intro v x; rw [Nat.cast_mul]; ring
    rw [mom_kr n κ, e, e]
  have hD : ∑ κ : Mo Unit (LL n (kr j c)), F (mom κ) = ∑ s : Fin 3, ∑ k2 ∈ range (c * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
      ∑ k ∈ range (j * n.val), Φ k k2 (2 * v2 + hs 2 s) (2 * v3 + hs 3 s) := by
    rw [Fintype.sum_prod_type, Fintype.sum_unique, Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun s _ => ?_
    have h := sum_box (L := LL n (kr j c)) fun v => Φ (v 0) (v 1) (2 * v 2 + hs 2 s) (2 * v 3 + hs 3 s)
    have h2 : (∑ x : Box (LL n (kr j c)), F (mom ((default, s, x) : Mo Unit (LL n (kr j c))))) =
        ∑ x : Box (LL n (kr j c)), Φ (x 0).val (x 1).val (2 * (x 2).val + hs 2 s) (2 * (x 3).val + hs 3 s) :=
      Finset.sum_congr rfl fun x _ => congrArg F (hm (default, s, x))
    rw [h2]; refine h.trans ?_
    change ∑ v1 ∈ range (c * n.val), ∑ v2 ∈ range (1 * n.val), ∑ v3 ∈ range (1 * n.val), ∑ v0 ∈ range (j * n.val), _ = _
    rw [one_mul]; rfl
  rw [hD, Finset.sum_comm]
  unfold gs gridN
  refine Finset.sum_congr rfl fun k2 _ => ?_
  exact (sum_odd n.val fun m3 m4 => ∑ k ∈ range (j * n.val), Φ k k2 m3 m4).symm

theorem card_any : Fintype.card (Vx Unit (LL n (kr j c))) = Fintype.card (Vx Unit (LL n (kr 1 c))) * j := by
  simp only [Fintype.card_prod, ZMod.card, Fintype.card_unit, Fintype.card_pi, Fin.prod_univ_four]
  change 1 * ((j * n.val) * (c * n.val) * (1 * n.val) * (1 * n.val)) = 1 * ((1 * n.val) * (c * n.val) * (1 * n.val) * (1 * n.val)) * j
  ring
end Any

/-- **`j` short boxes against one long box**: the quotients of the Gaussian integrals differ by a factor `exp (K j)` at most, uniformly
in the side of the lattice. -/
theorem quo_any {σ lam C : ℝ} (hσ : 0 < σ) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hC : 0 ≤ C) (c : ℕ) [NeZero c] :
    ∃ K : ℝ, 0 ≤ K ∧ ∀ (n : Side) (j : ℕ) [NeZero j] (R : Rows), (sym R).Admissible σ lam C → ∀ β : ℝ, 0 < β →
      quo Unit (LL n (kr 1 c)) R lam β ^ j ≤ Real.exp (K * j) * quo Unit (LL n (kr j c)) R lam β := by
  obtain ⟨K₀, hK₀, H⟩ := symbol_any hσ hlam hlam1 hC (Nat.pos_of_ne_zero (NeZero.ne c))
  refine ⟨K₀, hK₀, fun n j _ R hR β hβ => ?_⟩
  have hj : 0 < j := Nat.pos_of_ne_zero (NeZero.ne j)
  have h := H YM.Signed (sym R) hR n.val j n.pos hj
  rw [← sum_any n 1 c fun v => Real.log (((sym R).KR lam v).det).re - 2 * Real.log (wR v),
    ← sum_any n j c fun v => Real.log (((sym R).KR lam v).det).re - 2 * Real.log (wR v)] at h
  have hK : 0 ≤ K₀ * j := mul_nonneg hK₀ (Nat.cast_nonneg j)
  have h1 := (abs_le.1 h).1
  unfold quo
  have e : ∀ a b s : ℝ, Real.exp a * (s * Real.exp b) = s * Real.exp (a + b) := fun a b s => by rw [Real.exp_add]; ring
  rw [quotient R hβ hlam hlam1, quotient R hβ hlam hlam1, card_any n j c, mul_pow, ← pow_mul, ← Real.exp_nat_mul, e,
    Nat.mul_assoc 9 (Fintype.card (Vx Unit (LL n (kr 1 c)))) j]
  refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) (by positivity)
  linarith
end YMR110x
#print axioms YMR110x.quo_any
