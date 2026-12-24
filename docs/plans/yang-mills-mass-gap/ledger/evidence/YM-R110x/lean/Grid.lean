import Quad
import SheetBox
/-!
# YM-R110x, for Section 7: the ratio of the Gaussian integrals

The momenta of the two boxes of (S², T) are those momenta of the box of (S, T) whose first number is even, each taken
twice.  So the quotient of the products over the momenta is the alternating sum of Lemma 11 (`grid_split`), and
`ratio_le`: the Gaussian integral of the action over that of the gauge directions is for (S², T) at most `exp(.004)` times
the same quotient for (S, T).
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open Finset YMAlt
open YM.Lattice (Side)
open YM.Sheets (LL kD kB)
open scoped BigOperators

theorem sum_zmod {m : ℕ} [NeZero m] (g : ℕ → ℝ) : ∑ z : ZMod m, g z.val = ∑ v ∈ range m, g v := by
  refine Finset.sum_bij (fun z _ => z.val) (fun z _ => mem_range.2 (ZMod.val_lt z))
    (fun a _ b _ h => ZMod.val_injective m h) (fun v hv => ⟨(v : ZMod m), mem_univ _, ?_⟩) (fun _ _ => rfl)
  exact ZMod.val_natCast_of_lt (mem_range.1 hv)

/-- A sum over a box as a repeated sum, the first direction innermost. -/
theorem sum_box {L : Fin 4 → ℕ} [∀ i, NeZero (L i)] (f : (Fin 4 → ℕ) → ℝ) :
    ∑ x : Box L, f (fun i => (x i).val) =
      ∑ v1 ∈ range (L 1), ∑ v2 ∈ range (L 2), ∑ v3 ∈ range (L 3), ∑ v0 ∈ range (L 0), f ![v0, v1, v2, v3] := by
  let E : Box L ≃ ZMod (L 1) × ZMod (L 2) × ZMod (L 3) × ZMod (L 0) :=
    { toFun := fun x => (x 1, x 2, x 3, x 0)
      invFun := fun p i => match i with | 0 => p.2.2.2 | 1 => p.1 | 2 => p.2.1 | 3 => p.2.2.1
      left_inv := fun x => by funext i; fin_cases i <;> rfl
      right_inv := fun p => rfl }
  have h1 : ∑ x : Box L, f (fun i => (x i).val) =
      ∑ p : ZMod (L 1) × ZMod (L 2) × ZMod (L 3) × ZMod (L 0), f ![p.2.2.2.val, p.1.val, p.2.1.val, p.2.2.1.val] := by
    rw [← E.sum_comp]
    refine Finset.sum_congr rfl fun x _ => congrArg f ?_
    funext i; fin_cases i <;> rfl
  rw [h1, Fintype.sum_prod_type]
  simp only [Fintype.sum_prod_type]
  rw [← sum_zmod (m := L 1) fun v1 => ∑ v2 ∈ range (L 2), ∑ v3 ∈ range (L 3), ∑ v0 ∈ range (L 0), f ![v0, v1, v2, v3]]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [← sum_zmod (m := L 2) fun v2 => ∑ v3 ∈ range (L 3), ∑ v0 ∈ range (L 0), f ![v0, a.val, v2, v3]]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [← sum_zmod (m := L 3) fun v3 => ∑ v0 ∈ range (L 0), f ![v0, a.val, b.val, v3]]
  refine Finset.sum_congr rfl fun c _ => ?_
  rw [← sum_zmod (m := L 0) fun v0 => f ![v0, a.val, b.val, c.val]]

theorem sum_double (m : ℕ) (g : ℕ → ℝ) : ∑ k ∈ range (2 * m), g k = ∑ v ∈ range m, (g (2 * v) + g (2 * v + 1)) := by
  induction m with
  | zero => simp
  | succ m ih => rw [show 2 * (m + 1) = 2 * m + 1 + 1 by ring, sum_range_succ, sum_range_succ, sum_range_succ, ih]; ring
theorem sum_alt (m : ℕ) (g : ℕ → ℝ) :
    2 * ∑ v ∈ range m, g (2 * v) - ∑ k ∈ range (2 * m), g k = ∑ k ∈ range (2 * m), (-1 : ℝ) ^ k * g k := by
  rw [sum_double, sum_double, Finset.mul_sum, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun v _ => ?_
  have h1 : (-1 : ℝ) ^ (2 * v) = 1 := by rw [pow_mul]; simp
  rw [pow_succ, h1]; ring
/-- The three colours are the three kinds of pairs that are not both even. -/
theorem sum_odd (l : ℕ) (f : ℕ → ℕ → ℝ) :
    ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l), (if (Even m3 ∧ Even m4) then 0 else f m3 m4) =
      ∑ a : Fin 3, ∑ v2 ∈ range l, ∑ v3 ∈ range l, f (2 * v2 + hs 2 a) (2 * v3 + hs 3 a) := by
  rw [sum_double, Fin.sum_univ_three, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun v2 _ => ?_
  have e2 : Even (2 * v2) := even_two_mul v2
  have o2 : ¬Even (2 * v2 + 1) := by simp
  rw [sum_double, sum_double, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun v3 _ => ?_
  have e3 : Even (2 * v3) := even_two_mul v3
  have o3 : ¬Even (2 * v3 + 1) := by simp
  simp only [e2, o2, e3, o3, and_true, and_false, if_true, if_false]
  have h : hs 2 0 = 0 ∧ hs 3 0 = 1 ∧ hs 2 1 = 1 ∧ hs 3 1 = 0 ∧ hs 2 2 = 1 ∧ hs 3 2 = 1 := by
    refine ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩
  obtain ⟨a1, a2, a3, a4, a5, a6⟩ := h
  rw [a1, a2, a3, a4, a5, a6]; simp only [add_zero]; ring

section Split
variable (n : Side)

/-- The momenta of the box for (S, T). -/
theorem mom_D (κ : Mo Unit (LL n kD)) : mom κ = ![((κ.2.2 0).val : ℝ) * (Real.pi / (3 * n.val)),
    Real.pi * ((κ.2.2 1).val : ℝ) / (3 * n.val), Real.pi * ((2 * (κ.2.2 2).val + hs 2 κ.2.1 : ℕ) : ℝ) / n.val,
    Real.pi * ((2 * (κ.2.2 3).val + hs 3 κ.2.1 : ℕ) : ℝ) / n.val] := by
  have hn : (n.val : ℝ) ≠ 0 := by exact_mod_cast n.pos.ne'
  funext j
  fin_cases j
  · change Real.pi * (2 * ((κ.2.2 0).val : ℝ) + ((0 : ℕ) : ℝ)) / ((6 * n.val : ℕ) : ℝ) = ((κ.2.2 0).val : ℝ) * (Real.pi / (3 * n.val))
    push_cast; field_simp; ring
  · change Real.pi * (2 * ((κ.2.2 1).val : ℝ) + ((0 : ℕ) : ℝ)) / ((6 * n.val : ℕ) : ℝ) = Real.pi * ((κ.2.2 1).val : ℝ) / (3 * n.val)
    push_cast; field_simp; ring
  · change Real.pi * (2 * ((κ.2.2 2).val : ℝ) + ((hs 2 κ.2.1 : ℕ) : ℝ)) / ((1 * n.val : ℕ) : ℝ) = Real.pi * ((2 * (κ.2.2 2).val + hs 2 κ.2.1 : ℕ) : ℝ) / n.val
    push_cast; rw [one_mul]
  · change Real.pi * (2 * ((κ.2.2 3).val : ℝ) + ((hs 3 κ.2.1 : ℕ) : ℝ)) / ((1 * n.val : ℕ) : ℝ) = Real.pi * ((2 * (κ.2.2 3).val + hs 3 κ.2.1 : ℕ) : ℝ) / n.val
    push_cast; rw [one_mul]

/-- The momenta of the boxes for (S², T). -/
theorem mom_B (κ : Mo (ZMod 2) (LL n kB)) : mom κ = ![((2 * (κ.2.2 0).val : ℕ) : ℝ) * (Real.pi / (3 * n.val)),
    Real.pi * ((κ.2.2 1).val : ℝ) / (3 * n.val), Real.pi * ((2 * (κ.2.2 2).val + hs 2 κ.2.1 : ℕ) : ℝ) / n.val,
    Real.pi * ((2 * (κ.2.2 3).val + hs 3 κ.2.1 : ℕ) : ℝ) / n.val] := by
  have hn : (n.val : ℝ) ≠ 0 := by exact_mod_cast n.pos.ne'
  funext j
  fin_cases j
  · change Real.pi * (2 * ((κ.2.2 0).val : ℝ) + ((0 : ℕ) : ℝ)) / ((3 * n.val : ℕ) : ℝ) = ((2 * (κ.2.2 0).val : ℕ) : ℝ) * (Real.pi / (3 * n.val))
    push_cast; field_simp; ring
  · change Real.pi * (2 * ((κ.2.2 1).val : ℝ) + ((0 : ℕ) : ℝ)) / ((6 * n.val : ℕ) : ℝ) = Real.pi * ((κ.2.2 1).val : ℝ) / (3 * n.val)
    push_cast; field_simp; ring
  · change Real.pi * (2 * ((κ.2.2 2).val : ℝ) + ((hs 2 κ.2.1 : ℕ) : ℝ)) / ((1 * n.val : ℕ) : ℝ) = Real.pi * ((2 * (κ.2.2 2).val + hs 2 κ.2.1 : ℕ) : ℝ) / n.val
    push_cast; rw [one_mul]
  · change Real.pi * (2 * ((κ.2.2 3).val : ℝ) + ((hs 3 κ.2.1 : ℕ) : ℝ)) / ((1 * n.val : ℕ) : ℝ) = Real.pi * ((2 * (κ.2.2 3).val + hs 3 κ.2.1 : ℕ) : ℝ) / n.val
    push_cast; rw [one_mul]

/-- The sum over the momenta of (S², T) minus that of (S, T). -/
theorem grid_split (F : (Fin 4 → ℝ) → ℝ) :
    ∑ κ : Mo (ZMod 2) (LL n kB), F (mom κ) - ∑ κ : Mo Unit (LL n kD), F (mom κ) =
      gridSum n.val (fun k2 m3 m4 => ∑ k ∈ range (6 * n.val), (-1 : ℝ) ^ k * F ![(k : ℝ) * (Real.pi / (3 * n.val)),
        Real.pi * k2 / (3 * n.val), Real.pi * m3 / n.val, Real.pi * m4 / n.val]) := by
  let Φ : ℕ → ℕ → ℕ → ℕ → ℝ := fun k k2 m3 m4 => F ![(k : ℝ) * (Real.pi / (3 * n.val)),
    Real.pi * k2 / (3 * n.val), Real.pi * m3 / n.val, Real.pi * m4 / n.val]
  have hD : ∑ κ : Mo Unit (LL n kD), F (mom κ) = ∑ a : Fin 3, ∑ k2 ∈ range (6 * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
      ∑ k ∈ range (6 * n.val), Φ k k2 (2 * v2 + hs 2 a) (2 * v3 + hs 3 a) := by
    rw [Fintype.sum_prod_type, Fintype.sum_unique, Fintype.sum_prod_type]
    refine Finset.sum_congr rfl fun a _ => ?_
    have h := sum_box (L := LL n kD) fun v => Φ (v 0) (v 1) (2 * v 2 + hs 2 a) (2 * v 3 + hs 3 a)
    have h2 : (∑ x : Box (LL n kD), F (mom ((default, a, x) : Mo Unit (LL n kD)))) =
        ∑ x : Box (LL n kD), Φ (x 0).val (x 1).val (2 * (x 2).val + hs 2 a) (2 * (x 3).val + hs 3 a) :=
      Finset.sum_congr rfl fun x _ => congrArg F (mom_D n (default, a, x))
    rw [h2]; refine h.trans ?_
    change ∑ v1 ∈ range (6 * n.val), ∑ v2 ∈ range (1 * n.val), ∑ v3 ∈ range (1 * n.val), ∑ v0 ∈ range (6 * n.val), _ = _
    rw [one_mul]; rfl
  have hB : ∑ κ : Mo (ZMod 2) (LL n kB), F (mom κ) = ∑ a : Fin 3, ∑ k2 ∈ range (6 * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
      2 * ∑ k ∈ range (3 * n.val), Φ (2 * k) k2 (2 * v2 + hs 2 a) (2 * v3 + hs 3 a) := by
    have e : ∀ p : ZMod 2, ∑ y : Fin 3 × Box (LL n kB), F (mom ((p, y) : Mo (ZMod 2) (LL n kB))) =
        ∑ a : Fin 3, ∑ k2 ∈ range (6 * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
          ∑ k ∈ range (3 * n.val), Φ (2 * k) k2 (2 * v2 + hs 2 a) (2 * v3 + hs 3 a) := by
      intro p
      rw [Fintype.sum_prod_type]
      refine Finset.sum_congr rfl fun a _ => ?_
      have h := sum_box (L := LL n kB) fun v => Φ (2 * v 0) (v 1) (2 * v 2 + hs 2 a) (2 * v 3 + hs 3 a)
      have h2 : (∑ x : Box (LL n kB), F (mom ((p, a, x) : Mo (ZMod 2) (LL n kB)))) =
          ∑ x : Box (LL n kB), Φ (2 * (x 0).val) (x 1).val (2 * (x 2).val + hs 2 a) (2 * (x 3).val + hs 3 a) :=
        Finset.sum_congr rfl fun x _ => congrArg F (mom_B n (p, a, x))
      rw [h2]; refine h.trans ?_
      change ∑ v1 ∈ range (6 * n.val), ∑ v2 ∈ range (1 * n.val), ∑ v3 ∈ range (1 * n.val), ∑ v0 ∈ range (3 * n.val), _ = _
      rw [one_mul]; rfl
    rw [Fintype.sum_prod_type, Finset.sum_congr rfl fun p _ => e p, Finset.sum_const, Finset.card_univ, ZMod.card, two_nsmul,
      ← Finset.sum_add_distrib]
    simp only [two_mul (Finset.sum _ _), Finset.sum_add_distrib]
  rw [hB, hD, ← Finset.sum_sub_distrib]
  have e3 : ∀ a : Fin 3, (∑ k2 ∈ range (6 * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
      2 * ∑ k ∈ range (3 * n.val), Φ (2 * k) k2 (2 * v2 + hs 2 a) (2 * v3 + hs 3 a)) -
      (∑ k2 ∈ range (6 * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
        ∑ k ∈ range (6 * n.val), Φ k k2 (2 * v2 + hs 2 a) (2 * v3 + hs 3 a)) =
      ∑ k2 ∈ range (6 * n.val), ∑ v2 ∈ range n.val, ∑ v3 ∈ range n.val,
        ∑ k ∈ range (6 * n.val), (-1 : ℝ) ^ k * Φ k k2 (2 * v2 + hs 2 a) (2 * v3 + hs 3 a) := by
    intro a
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun k2 _ => ?_
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun v2 _ => ?_
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun v3 _ => ?_
    have := sum_alt (3 * n.val) fun k => Φ k k2 (2 * v2 + hs 2 a) (2 * v3 + hs 3 a)
    rw [show 2 * (3 * n.val) = 6 * n.val by ring] at this
    exact this
  rw [Finset.sum_congr rfl fun a _ => e3 a, Finset.sum_comm]
  unfold gridSum
  refine Finset.sum_congr rfl fun k2 _ => ?_
  exact (sum_odd n.val fun m3 m4 => ∑ k ∈ range (6 * n.val), (-1 : ℝ) ^ k * Φ k k2 m3 m4).symm
end Split

/-- The quotient of the two Gaussian integrals as an exponential. -/
theorem quotient {P : Type} [Fintype P] [DecidableEq P] {L : Fin 4 → ℕ} [∀ i, NeZero (L i)] (R : Rows) {lam β : ℝ} (hβ : 0 < β)
    (hlam : 0 < lam) (hlam1 : lam ≤ 1) :
    gint (TT (P := P) (L := L) (𝕜 := ℝ) R lam) β / gint (GG (P := P) (L := L) (𝕜 := ℝ)) β =
      √(Real.pi / β) ^ (9 * Fintype.card (Vx P L)) *
        Real.exp (-(1 / 2) * ∑ κ : Mo P L, (Real.log (((sym R).KR lam (mom κ)).det).re - 2 * Real.log (wR (mom κ)))) := by
  have hs : 0 < √(Real.pi / β) := Real.sqrt_pos.2 (by positivity)
  have hK : 0 < ∏ κ : Mo P L, (((sym R).KR lam (mom κ)).det).re := Finset.prod_pos fun κ _ => KR_pos R hlam hlam1 κ
  have hw : 0 < ∏ κ : Mo P L, wR (mom κ) := Finset.prod_pos fun κ _ => wR_pos κ
  have h1 : Real.exp (-(1 / 2) * ∑ κ : Mo P L, (Real.log (((sym R).KR lam (mom κ)).det).re - 2 * Real.log (wR (mom κ)))) =
      (∏ κ : Mo P L, wR (mom κ)) / √(∏ κ : Mo P L, (((sym R).KR lam (mom κ)).det).re) := by
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Real.log_prod (fun κ _ => (KR_pos R hlam hlam1 κ).ne'),
      ← Real.log_prod (fun κ _ => (wR_pos κ).ne'), eq_div_iff (Real.sqrt_pos.2 hK).ne']
    have h2 : √(∏ κ : Mo P L, (((sym R).KR lam (mom κ)).det).re) = Real.exp ((1 / 2) * Real.log (∏ κ : Mo P L, (((sym R).KR lam (mom κ)).det).re)) := by
      rw [Real.sqrt_eq_rpow, Real.rpow_def_of_pos hK]; congr 1; ring
    rw [h2, ← Real.exp_add]
    conv_rhs => rw [← Real.exp_log hw]
    congr 1; ring
  rw [h1, gint_TT R hβ hlam hlam1, gint_GG hβ]
  have hc : Fintype.card (Lk P L × Fin 3) = Fintype.card (Vx P L × Fin 3) + 9 * Fintype.card (Vx P L) := by
    simp only [Fintype.card_prod, Fintype.card_fin]; ring
  rw [hc, pow_add]
  have hs2 := (Real.sqrt_pos.2 hK).ne'
  field_simp

theorem card_eq (n : Side) : Fintype.card (Vx (ZMod 2) (LL n kB)) = Fintype.card (Vx Unit (LL n kD)) := by
  simp only [Fintype.card_prod, ZMod.card, Fintype.card_unit, Fintype.card_pi, Fin.prod_univ_four]
  change 2 * ((3 * n.val) * (6 * n.val) * (1 * n.val) * (1 * n.val)) = 1 * ((6 * n.val) * (6 * n.val) * (1 * n.val) * (1 * n.val))
  ring

/-- **The Gaussian cost of the change of the sector.** -/
theorem ratio_le {σ lam C : ℝ} (hσ : 0 < σ) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hC : 0 ≤ C) :
    ∃ l0 : ℕ, ∀ n : Side, l0 ≤ n.val → ∀ R : Rows, (sym R).Admissible σ lam C → ∀ β : ℝ, 0 < β →
      gint (TT (P := ZMod 2) (L := LL n kB) (𝕜 := ℝ) R lam) β / gint (GG (P := ZMod 2) (L := LL n kB) (𝕜 := ℝ)) β ≤
        Real.exp 0.004 * (gint (TT (P := Unit) (L := LL n kD) (𝕜 := ℝ) R lam) β / gint (GG (P := Unit) (L := LL n kD) (𝕜 := ℝ)) β) := by
  obtain ⟨l0, hl0⟩ := symbol_alternating_real hσ hlam hlam1 hC
  refine ⟨l0, fun n hn R hR β hβ => ?_⟩
  have h := hl0 YM.Signed (sym R) hR n.val hn
  rw [quotient R hβ hlam hlam1, quotient R hβ hlam hlam1, card_eq]
  have h1 := grid_split n fun p => Real.log (((sym R).KR lam p).det).re - 2 * Real.log (wR p)
  rw [← h1] at h
  have h2 : 0 < √(Real.pi / β) ^ (9 * Fintype.card (Vx Unit (LL n kD))) := pow_pos (Real.sqrt_pos.2 (by positivity)) _
  rw [mul_left_comm, ← Real.exp_add]
  refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) h2.le
  linarith
end YMR110x
#print axioms YMR110x.grid_split
#print axioms YMR110x.ratio_le
