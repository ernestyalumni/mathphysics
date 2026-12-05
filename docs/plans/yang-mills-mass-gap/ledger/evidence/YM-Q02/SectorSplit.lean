import Mathlib
import Walsh

/-!
# The short-side cost split by sectors (task Q2 of YM-Q01)

Finitely many states `j` carry nonnegative weights `mu j` (in the application `mu j` is the `n`-th
power of an eigenvalue of the transfer operator) and a sector label `label j`. The cost is
`cost mu = -log (sum mu^2 / (sum mu)^2)`, the quantity called kappa in the notes.

* `purity_eq_sum_sectors`: the purity is the sum over sectors of the sector squares.
* `cost_ge_flux`: `-log (sum_e w_e^2) <= cost`, with `w_e` the weight of sector `e`.
* `cost_le_flux_plus_sector`: `cost <= -2 log w_e - log pi_e` for every sector `e`, with `pi_e` the
  purity inside the sector. With `e` the sector without flux this is the upper bound of YM-Q01 (1).
* `seed_requires_twists`, `seed_requires_one_twist`: for eight sectors labeled by `Fin 8` and the
  sign table of `YM.CenterWalsh` (packet R63), a cost of at most 1/45 forces
  `exp (-1/45) <= (sum_k r_k^2) / 8` and `exp (-1/45) <= (1 + r_k^2) / 2` for every `k`, where
  `r_k = spec w k` is the twisted ratio (the Walsh transform of the sector weights).

The statements are about finite families of numbers. That the sector weights of the lattice theory
are the transforms of twisted partition functions is proved in prose in the note, not here.
-/

set_option autoImplicit false
noncomputable section
namespace YM.SectorSplit
open Finset
open scoped BigOperators Classical

variable {ι : Type*} [Fintype ι] {E : Type*}

/-- Weight of sector `e`. -/
def sectorWeight (a : ι → ℝ) (label : ι → E) (e : E) : ℝ := ∑ j, if label j = e then a j else 0

/-- Sum of the squared weights of the states of sector `e`. -/
def sectorSquare (a : ι → ℝ) (label : ι → E) (e : E) : ℝ := ∑ j, if label j = e then a j ^ 2 else 0

/-- Purity inside sector `e`. -/
def sectorPurity (a : ι → ℝ) (label : ι → E) (e : E) : ℝ := sectorSquare a label e / sectorWeight a label e ^ 2

theorem sum_sq_le_sq_sum (b : ι → ℝ) (nonneg : ∀ j, 0 ≤ b j) : ∑ j, b j ^ 2 ≤ (∑ j, b j) ^ 2 := by
  calc ∑ j, b j ^ 2 = ∑ j, b j * b j := by simp [sq]
    _ ≤ ∑ j, b j * ∑ i, b i := by
        refine Finset.sum_le_sum fun j _ => ?_
        exact mul_le_mul_of_nonneg_left (Finset.single_le_sum (fun i _ => nonneg i) (Finset.mem_univ j)) (nonneg j)
    _ = (∑ j, b j) ^ 2 := by rw [← Finset.sum_mul, sq]

theorem sum_sectorWeight [Fintype E] (a : ι → ℝ) (label : ι → E) : ∑ e, sectorWeight a label e = ∑ j, a j := by
  unfold sectorWeight
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => ?_
  simp

theorem purity_eq_sum_sectors [Fintype E] (a : ι → ℝ) (label : ι → E) : ∑ j, a j ^ 2 = ∑ e, sectorSquare a label e := by
  unfold sectorSquare
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun j _ => ?_
  simp

theorem sectorSquare_nonneg (a : ι → ℝ) (label : ι → E) (e : E) : 0 ≤ sectorSquare a label e := by
  unfold sectorSquare
  refine Finset.sum_nonneg fun j _ => ?_
  split_ifs
  · exact sq_nonneg _
  · exact le_refl _

theorem sectorSquare_le (a : ι → ℝ) (label : ι → E) (nonneg : ∀ j, 0 ≤ a j) (e : E) :
    sectorSquare a label e ≤ sectorWeight a label e ^ 2 := by
  have h := sum_sq_le_sq_sum (fun j => if label j = e then a j else 0)
    (fun j => by split_ifs; exacts [nonneg j, le_refl _])
  have rewrite : sectorSquare a label e = ∑ j, (if label j = e then a j else 0) ^ 2 := by
    unfold sectorSquare
    refine Finset.sum_congr rfl fun j _ => ?_
    split_ifs <;> simp
  rw [rewrite]
  exact h

theorem purity_le [Fintype E] (a : ι → ℝ) (label : ι → E) (nonneg : ∀ j, 0 ≤ a j) :
    ∑ j, a j ^ 2 ≤ ∑ e, sectorWeight a label e ^ 2 := by
  rw [purity_eq_sum_sectors a label]
  exact Finset.sum_le_sum fun e _ => sectorSquare_le a label nonneg e

theorem sectorSquare_le_purity [Fintype E] (a : ι → ℝ) (label : ι → E) (e : E) : sectorSquare a label e ≤ ∑ j, a j ^ 2 := by
  rw [purity_eq_sum_sectors a label]
  exact Finset.single_le_sum (fun e' _ => sectorSquare_nonneg a label e') (Finset.mem_univ e)

/-- The cost of a family of weights: `-log (sum mu^2 / (sum mu)^2)`. -/
def cost (mu : ι → ℝ) : ℝ := -Real.log ((∑ j, mu j ^ 2) / (∑ j, mu j) ^ 2)

/-- The normalized weights. -/
def prob (mu : ι → ℝ) (j : ι) : ℝ := mu j / ∑ i, mu i

theorem cost_eq (mu : ι → ℝ) : cost mu = -Real.log (∑ j, prob mu j ^ 2) := by
  have h : (∑ j, mu j ^ 2) / (∑ j, mu j) ^ 2 = ∑ j, (mu j / ∑ i, mu i) ^ 2 := by
    simp_rw [div_pow]
    rw [Finset.sum_div]
  unfold cost prob
  rw [h]

theorem prob_nonneg (mu : ι → ℝ) (nonneg : ∀ j, 0 ≤ mu j) (j : ι) : 0 ≤ prob mu j :=
  div_nonneg (nonneg j) (Finset.sum_nonneg fun i _ => nonneg i)

theorem sum_prob (mu : ι → ℝ) (pos : 0 < ∑ j, mu j) : ∑ j, prob mu j = 1 := by
  unfold prob
  rw [← Finset.sum_div]
  exact div_self pos.ne'

theorem purity_pos (mu : ι → ℝ) (pos : 0 < ∑ j, mu j) : 0 < ∑ j, prob mu j ^ 2 := by
  by_contra h
  have zero : ∑ j, prob mu j ^ 2 = 0 := le_antisymm (not_lt.mp h) (Finset.sum_nonneg fun j _ => sq_nonneg _)
  have each : ∀ j, prob mu j = 0 := fun j =>
    (pow_eq_zero_iff two_ne_zero).mp
      ((Finset.sum_eq_zero_iff_of_nonneg (fun i _ => sq_nonneg (prob mu i))).mp zero j (Finset.mem_univ j))
  have one := sum_prob mu pos
  simp [each] at one

/-- Lower bound of YM-Q01 (1): the cost is at least `-log (sum_e w_e^2)`. -/
theorem cost_ge_flux [Fintype E] (mu : ι → ℝ) (label : ι → E) (nonneg : ∀ j, 0 ≤ mu j) (pos : 0 < ∑ j, mu j) :
    -Real.log (∑ e, sectorWeight (prob mu) label e ^ 2) ≤ cost mu := by
  rw [cost_eq mu]
  exact neg_le_neg (Real.log_le_log (purity_pos mu pos) (purity_le (prob mu) label (prob_nonneg mu nonneg)))

theorem cost_le_sector [Fintype E] (mu : ι → ℝ) (label : ι → E) (e : E) (square : 0 < sectorSquare (prob mu) label e) :
    cost mu ≤ -Real.log (sectorSquare (prob mu) label e) := by
  rw [cost_eq mu]
  exact neg_le_neg (Real.log_le_log square (sectorSquare_le_purity (prob mu) label e))

/-- Upper bound of YM-Q01 (1): `cost <= -2 log w_e - log pi_e` for every sector with positive weight. -/
theorem cost_le_flux_plus_sector [Fintype E] (mu : ι → ℝ) (label : ι → E) (e : E)
    (weight : 0 < sectorWeight (prob mu) label e) (square : 0 < sectorSquare (prob mu) label e) :
    cost mu ≤ -2 * Real.log (sectorWeight (prob mu) label e) - Real.log (sectorPurity (prob mu) label e) := by
  have h := cost_le_sector mu label e square
  have split : Real.log (sectorSquare (prob mu) label e) =
      2 * Real.log (sectorWeight (prob mu) label e) + Real.log (sectorPurity (prob mu) label e) := by
    unfold sectorPurity
    rw [Real.log_div square.ne' (pow_ne_zero 2 weight.ne'), Real.log_pow]
    push_cast
    ring
  linarith

/-- The purity inside a sector is at most one. -/
theorem sectorPurity_le_one (a : ι → ℝ) (label : ι → E) (nonneg : ∀ j, 0 ≤ a j) (e : E)
    (weight : 0 < sectorWeight a label e) : sectorPurity a label e ≤ 1 := by
  unfold sectorPurity
  rw [div_le_one (pow_pos weight 2)]
  exact sectorSquare_le a label nonneg e

/-- The sector square is the purity inside the sector times the squared sector weight. Divided by the
purity this reads `P v_e = pi_e w_e^2`, with `v_e` the weight of the sector at the doubled period. -/
theorem sectorSquare_eq (a : ι → ℝ) (label : ι → E) (e : E) (weight : sectorWeight a label e ≠ 0) :
    sectorSquare a label e = sectorPurity a label e * sectorWeight a label e ^ 2 := by
  unfold sectorPurity
  field_simp

/-- Two periods (the lemma of the Codex note YM-Q07). `sectorSquare a label e / sum a^2` is the weight
of sector `e` at the doubled period. A purity of at least `p` forces, in every sector, that weight to
be at most the squared weight at the single period divided by `p`. -/
theorem two_period_test (a : ι → ℝ) (label : ι → E) (nonneg : ∀ j, 0 ≤ a j) (e : E) {p : ℝ} (ppos : 0 < p)
    (purity : p ≤ ∑ j, a j ^ 2) :
    sectorSquare a label e / (∑ j, a j ^ 2) ≤ sectorWeight a label e ^ 2 / p := by
  have Ppos : 0 < ∑ j, a j ^ 2 := lt_of_lt_of_le ppos purity
  have ratio : 1 ≤ (∑ j, a j ^ 2) / p := by
    rw [le_div_iff₀ ppos]
    linarith
  rw [div_le_iff₀ Ppos]
  have shape : sectorWeight a label e ^ 2 / p * (∑ j, a j ^ 2) =
      sectorWeight a label e ^ 2 * ((∑ j, a j ^ 2) / p) := by ring
  rw [shape]
  calc sectorSquare a label e ≤ sectorWeight a label e ^ 2 := sectorSquare_le a label nonneg e
    _ = sectorWeight a label e ^ 2 * 1 := (mul_one _).symm
    _ ≤ sectorWeight a label e ^ 2 * ((∑ j, a j ^ 2) / p) :=
        mul_le_mul_of_nonneg_left ratio (sq_nonneg _)

section Twists
open YM.CenterWalsh

/-- Parseval on the eight sectors: the sum of squared weights is the mean of the squared twisted ratios. -/
theorem sum_sq_weights_eq_twists (w : Fin 8 → ℝ) : ∑ e, w e ^ 2 = (∑ k, spec w k ^ 2) / 8 := by
  rw [transform_norm]
  ring

theorem had_sign (k e : Fin 8) : had k e = 1 ∨ had k e = -1 := by
  have table : ∀ k e : Fin 8, signTable k e = 1 ∨ signTable k e = -1 := by decide
  unfold had
  rcases table k e with h | h <;> simp [h]

/-- One twisted ratio alone: the sum of squared sector weights is at most `(1 + r_k^2) / 2`. -/
theorem one_twist_bound (w : Fin 8 → ℝ) (nonneg : ∀ e, 0 ≤ w e) (norm : ∑ e, w e = 1) (k : Fin 8) :
    ∑ e, w e ^ 2 ≤ (1 + spec w k ^ 2) / 2 := by
  let lab : Fin 8 → Bool := fun e => decide (had k e = 1)
  have h := purity_le w lab nonneg
  rw [Fintype.sum_bool] at h
  have total : sectorWeight w lab true + sectorWeight w lab false = 1 := by
    have s := sum_sectorWeight w lab
    rw [Fintype.sum_bool] at s
    rw [s, norm]
  have difference : sectorWeight w lab true - sectorWeight w lab false = spec w k := by
    unfold sectorWeight spec
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun e _ => ?_
    rcases had_sign k e with h1 | h1
    · have hl : lab e = true := decide_eq_true h1
      rw [if_pos hl, if_neg (by simp [hl]), h1]
      ring
    · have hl : lab e = false := decide_eq_false (by rw [h1]; norm_num)
      rw [if_neg (by simp [hl]), if_pos hl, h1]
      ring
  have other : sectorWeight w lab false = 1 - sectorWeight w lab true := by linarith
  rw [other] at h
  have form : (1 + spec w k ^ 2) / 2 = sectorWeight w lab true ^ 2 + (1 - sectorWeight w lab true) ^ 2 := by
    rw [← difference, other]
    ring
  rw [form]
  exact h

theorem exp_le_of_cost_le {S c : ℝ} (positive : 0 < S) (bound : -Real.log S ≤ c) : Real.exp (-c) ≤ S := by
  have h : -c ≤ Real.log S := by linarith
  calc Real.exp (-c) ≤ Real.exp (Real.log S) := Real.exp_le_exp.mpr h
    _ = S := Real.exp_log positive

/-- A cost of at most 1/45 forces the mean of the squared twisted ratios to be at least `exp (-1/45)`. -/
theorem seed_requires_twists (mu : ι → ℝ) (label : ι → Fin 8) (nonneg : ∀ j, 0 ≤ mu j) (pos : 0 < ∑ j, mu j)
    (seed : cost mu ≤ 1 / 45) :
    Real.exp (-(1 / 45)) ≤ (∑ k, spec (sectorWeight (prob mu) label) k ^ 2) / 8 := by
  rw [← sum_sq_weights_eq_twists]
  have positive : 0 < ∑ e, sectorWeight (prob mu) label e ^ 2 :=
    lt_of_lt_of_le (purity_pos mu pos) (purity_le (prob mu) label (prob_nonneg mu nonneg))
  exact exp_le_of_cost_le positive (le_trans (cost_ge_flux mu label nonneg pos) seed)

/-- A cost of at most 1/45 forces every twisted ratio to satisfy `exp (-1/45) <= (1 + r_k^2) / 2`. -/
theorem seed_requires_one_twist (mu : ι → ℝ) (label : ι → Fin 8) (nonneg : ∀ j, 0 ≤ mu j) (pos : 0 < ∑ j, mu j)
    (seed : cost mu ≤ 1 / 45) (k : Fin 8) :
    Real.exp (-(1 / 45)) ≤ (1 + spec (sectorWeight (prob mu) label) k ^ 2) / 2 := by
  have positive : 0 < ∑ e, sectorWeight (prob mu) label e ^ 2 :=
    lt_of_lt_of_le (purity_pos mu pos) (purity_le (prob mu) label (prob_nonneg mu nonneg))
  have weights_nonneg : ∀ e, 0 ≤ sectorWeight (prob mu) label e := fun e => by
    unfold sectorWeight
    refine Finset.sum_nonneg fun j _ => ?_
    split_ifs
    · exact prob_nonneg mu nonneg j
    · exact le_refl _
  have weights_norm : ∑ e, sectorWeight (prob mu) label e = 1 := by
    rw [sum_sectorWeight, sum_prob mu pos]
  exact le_trans (exp_le_of_cost_le positive (le_trans (cost_ge_flux mu label nonneg pos) seed))
    (one_twist_bound _ weights_nonneg weights_norm k)

end Twists

end YM.SectorSplit

#print axioms YM.SectorSplit.purity_eq_sum_sectors
#print axioms YM.SectorSplit.cost_ge_flux
#print axioms YM.SectorSplit.cost_le_flux_plus_sector
#print axioms YM.SectorSplit.sectorPurity_le_one
#print axioms YM.SectorSplit.one_twist_bound
#print axioms YM.SectorSplit.seed_requires_twists
#print axioms YM.SectorSplit.seed_requires_one_twist
#print axioms YM.SectorSplit.sectorSquare_eq
#print axioms YM.SectorSplit.two_period_test
