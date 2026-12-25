import PairCoarse
import PairSlope
import GapAll
/-!
# YM-R110xz: from the coarsest lattice to the finest one, for the group with `K = m₀ m₁` copies

The port of `Ratios.finest` and `GapAll.finest_gap_all` (YM-R110x, YM-R110xh).  `m₀ = 6 q₀`, `m₁ = 6 q₁`, `r = q₀ q₁`.

`sectors_keep` (`SectorWeights.lean`) says that the probability of a sector is almost the same on the coarsest and on the finest lattice, for
every depth `N`.  On the finest lattice the weight of a sector is a product of SU(2) partition functions (`rect_formula`): `Z_D^r` for the
boxes (6n, 6n), `Z_B^(2r)` for the boxes (3n, 6n) of class a, and `Z_b Z_B^(2r-1)` if ONE of them has class b.

* `ratio_pow`: the step between real numbers, with the r-th root;
* `rect_D`, `rect_B`, `rect_b`: the three weights on the finest lattice;
* `finest_step`: the estimates `CoarseR` for the coarsest lattice give the two inequalities on the finest lattice;
* **`pair_finest`**: the two inequalities for every selected history with a large bar and a short period, and for every depth;
* **`pair_gap`**: the gap of the transfer matrix on the finest lattice, for every family of numbers that reads the partition functions.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors RG
open YM.Sheets (LL)
open YMR110x (Z bx Z_pos Abox Reads)
open scoped BigOperators

/-! ### Real numbers -/

/-- From the weights `qD qB qb` on the coarsest lattice to the partition functions on the finest one, for `r` boxes (6n, 6n) and
`2 r = s + 1` boxes (3n, 6n), one of which has class b in `qb`. -/
theorem ratio_pow {y zD zB zb qD qB qb δ : ℝ} {r s : ℕ} (hr : r ≠ 0) (hs : 2 * r = s + 1) (hy : 0 < y) (hB0 : 0 < zB) (hD0 : 0 ≤ zD)
    (h1 : |qD - y * zD ^ r| ≤ δ) (h2 : |qB - y * zB ^ (2 * r)| ≤ δ) (h3 : |qb - y * (zb * zB ^ s)| ≤ δ)
    (hB : qB ≤ (2 * Real.exp (405/100000)) ^ r * qD) (hb : qb ≤ qD / 10 ^ 8) (hδ : δ ≤ qD / 10 ^ 8) (hm : zD ≤ zB ^ 2) :
    zB ^ 2 ≤ 2 * Real.exp (41/10000) * zD ∧ zb ≤ zB / 1000 := by
  have a1 := abs_le.1 h1
  have a2 := abs_le.1 h2
  have a3 := abs_le.1 h3
  have hδ0 : 0 ≤ δ := (abs_nonneg _).trans h1
  have hq8 : 0 ≤ qD / 10 ^ 8 := hδ0.trans hδ
  have hq : 0 ≤ qD := by
    linarith [mul_nonneg hq8 (by norm_num : (0 : ℝ) ≤ 10 ^ 8), div_mul_cancel₀ qD (by norm_num : (10 : ℝ) ^ 8 ≠ 0)]
  have hD : qD * (1 - 1 / 10 ^ 8) ≤ y * zD ^ r := by linarith [a1.1, a1.2]
  constructor
  · obtain ⟨X, hX⟩ : ∃ X : ℝ, X = 2 * Real.exp (405/100000) := ⟨_, rfl⟩
    obtain ⟨e, he⟩ : ∃ e : ℝ, e = Real.exp (5/100000) := ⟨_, rfl⟩
    have e0 : 2 * Real.exp (41/10000) = X * e := by
      rw [hX, he, mul_assoc, ← Real.exp_add]; norm_num
    have e1 : 1 + 5/100000 ≤ e := by rw [he]; linarith [Real.add_one_le_exp (5/100000 : ℝ)]
    have X1 : 1 ≤ X := by
      have h := Real.one_le_exp (by norm_num : (0 : ℝ) ≤ 405/100000)
      rw [hX]; linarith
    have Xr : 1 ≤ X ^ r := one_le_pow₀ X1
    have er : e ≤ e ^ r := le_self_pow₀ (by linarith) hr
    rw [← hX] at hB
    have b1 : (1 + 1 / 10 ^ 8) * qD ≤ e * (qD * (1 - 1 / 10 ^ 8)) := by
      have b2 := mul_le_mul_of_nonneg_right e1 (mul_nonneg hq (by norm_num : (0 : ℝ) ≤ 1 - 1 / 10 ^ 8))
      refine le_trans ?_ b2
      nlinarith
    have b3 : e * (qD * (1 - 1 / 10 ^ 8)) ≤ e ^ r * (y * zD ^ r) :=
      mul_le_mul er hD (mul_nonneg hq (by norm_num)) (pow_nonneg (by linarith) r)
    have k1 : y * (zB ^ 2) ^ r ≤ y * (X * e * zD) ^ r := by
      calc y * (zB ^ 2) ^ r = y * zB ^ (2 * r) := by rw [pow_mul]
        _ ≤ qB + δ := by linarith [a2.1]
        _ ≤ X ^ r * qD + X ^ r * (qD / 10 ^ 8) := add_le_add hB (hδ.trans (le_mul_of_one_le_left hq8 Xr))
        _ = X ^ r * ((1 + 1 / 10 ^ 8) * qD) := by ring
        _ ≤ X ^ r * (e ^ r * (y * zD ^ r)) := mul_le_mul_of_nonneg_left (b1.trans b3) (by linarith)
        _ = y * (X * e * zD) ^ r := by rw [mul_pow, mul_pow]; ring
    rw [e0]
    have hXe : 0 ≤ X * e * zD := mul_nonneg (mul_nonneg (by linarith) (by linarith)) hD0
    exact le_of_pow_le_pow_left₀ hr hXe (le_of_mul_le_mul_left k1 hy)
  · have b0 : zB ^ (2 * r) = zB * zB ^ s := by rw [hs, pow_succ']
    have b2 : zD ^ r ≤ zB * zB ^ s := by
      rw [← b0, pow_mul]; exact pow_le_pow_left₀ hD0 hm r
    have b3 := mul_le_mul_of_nonneg_left b2 hy.le
    have b1 : y * (zb * zB ^ s) ≤ y * (zB / 1000 * zB ^ s) := by
      calc y * (zb * zB ^ s) ≤ qb + δ := by linarith [a3.1]
        _ ≤ 2 / 10 ^ 8 * qD := by linarith
        _ ≤ 1 / 1000 * (qD * (1 - 1 / 10 ^ 8)) := by nlinarith
        _ ≤ 1 / 1000 * (y * (zB * zB ^ s)) := mul_le_mul_of_nonneg_left (hD.trans b3) (by norm_num)
        _ = y * (zB / 1000 * zB ^ s) := by ring
    exact le_of_mul_le_mul_right (le_of_mul_le_mul_left b1 hy) (pow_pos hB0 s)

theorem pred_succ {r : ℕ} (hr : r ≠ 0) : 2 * r = 2 * r - 1 + 1 := by omega

/-! ### The boxes -/

/-- Two boxes (3l, 6l) in the time direction bound one box (6l, 6l). -/
theorem Z_half {β : ℝ} (hβ : 0 ≤ β) (l : ℕ) [NeZero l] : Z (bx (6*l) (6*l) l) false β ≤ Z (bx (3*l) (6*l) l) false β ^ 2 := by
  have hl : 1 ≤ l := Nat.succ_le_of_lt (Nat.pos_of_ne_zero (NeZero.ne l))
  refine le_trans (le_of_eq ?_) (YMR110x.Z_double hβ (3*l) (6*l) l (by omega))
  exact YMR110x.Z_congr (by congr 1; ring) false _

theorem LL_bx (k₀ k₁ : ℕ) (n : Side) : LL n (kr k₀ k₁) = bx (k₀ * n.val) (k₁ * n.val) n.val := by
  funext i
  match i with
  | 0 => rfl
  | 1 => rfl
  | 2 => exact Nat.one_mul _
  | 3 => exact Nat.one_mul _

theorem oneb_ne {J : Type} [Zero J] [DecidableEq J] {j : J} (h : j ≠ 0) : oneb j = 0 := if_neg h

/-- A product over the components with one component in class b. -/
theorem prod_oneb {J : Type} [Fintype J] [Zero J] [DecidableEq J] (f : Bool → ℝ) :
    ∏ j : J, f (cls (oneb j)) = f true * f false ^ (Fintype.card J - 1) := by
  have e : ∀ j ∈ Finset.univ.erase (0 : J), f (cls (oneb j)) = f false := fun j hj => by
    rw [oneb_ne (Finset.ne_of_mem_erase hj), cls_zero]
  have h0 : f (cls (oneb (0 : J))) = f true := by rw [oneb_zero, cls_one]
  have h1 : f (cls (oneb (0 : J))) * ∏ j ∈ Finset.univ.erase (0 : J), f (cls (oneb j)) = ∏ j : J, f (cls (oneb j)) :=
    Finset.mul_prod_erase Finset.univ (fun j : J => f (cls (oneb j))) (Finset.mem_univ 0)
  rw [← h1, h0, Finset.prod_congr rfl e, Finset.prod_const, Finset.card_erase_of_mem (Finset.mem_univ _), Finset.card_univ]

section Rect
variable {m₀ m₁ q₀ q₁ : ℕ} [NeZero m₀] [NeZero m₁] [NeZero q₀] [NeZero q₁]

/-- The weight of the sector with `q₀ q₁` boxes (6n, 6n). -/
theorem rect_D (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (n : Side) (β : ℝ) :
    (∫ U in Good (comp (ZMod m₀ × ZMod m₁)) n {holD h₀ h₁}, bare β U ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) n) =
      KK (ZMod m₀ × ZMod m₁) n * Z (bx (6 * n.val) (6 * n.val) n.val) false (β / (m₀ * m₁)) ^ (q₀ * q₁) := by
  have h := rect_formula h₀ h₁ (fun _ => 0) n β
  simp only [cls_zero, Finset.prod_const, Finset.card_univ, Fintype.card_prod, ZMod.card] at h
  rw [YMR110x.Z_congr (LL_bx 6 6 n)] at h
  exact h

/-- The weight of the sector with `2 q₀ q₁` boxes (3n, 6n), all in class a. -/
theorem rect_B (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (n : Side) (β : ℝ) :
    (∫ U in Good (comp (ZMod m₀ × ZMod m₁)) n {holB h₀ h₁}, bare β U ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) n) =
      KK (ZMod m₀ × ZMod m₁) n * Z (bx (3 * n.val) (6 * n.val) n.val) false (β / (m₀ * m₁)) ^ (2 * (q₀ * q₁)) := by
  have h := rect_formula (half3 h₀) h₁ (fun _ => 0) n β
  simp only [cls_zero, Finset.prod_const, Finset.card_univ, Fintype.card_prod, ZMod.card, Nat.mul_assoc] at h
  rw [YMR110x.Z_congr (LL_bx 3 6 n)] at h
  exact h

/-- The weight of the sector with `2 q₀ q₁` boxes (3n, 6n), one of them in class b. -/
theorem rect_b (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (n : Side) (β : ℝ) :
    (∫ U in Good (comp (ZMod m₀ × ZMod m₁)) n {holb h₀ h₁}, bare β U ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) n) =
      KK (ZMod m₀ × ZMod m₁) n * (Z (bx (3 * n.val) (6 * n.val) n.val) true (β / (m₀ * m₁)) *
        Z (bx (3 * n.val) (6 * n.val) n.val) false (β / (m₀ * m₁)) ^ (2 * (q₀ * q₁) - 1)) := by
  have h := rect_formula (half3 h₀) h₁ oneb n β
  rw [prod_oneb (J := ZMod (2 * q₀) × ZMod q₁) fun c => Z (LL n (kr 3 6)) c (β / (m₀ * m₁)), Fintype.card_prod, ZMod.card, ZMod.card,
    Nat.mul_assoc, YMR110x.Z_congr (LL_bx 3 6 n), YMR110x.Z_congr (LL_bx 3 6 n)] at h
  exact h

/-- There are at least 36 copies. -/
theorem card_rect (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) : 36 ≤ m₀ * m₁ := by
  have a : 0 < q₀ := Nat.pos_of_ne_zero (NeZero.ne q₀)
  have b : 0 < q₁ := Nat.pos_of_ne_zero (NeZero.ne q₁)
  calc 36 = 6 * 6 := rfl
    _ ≤ m₀ * m₁ := Nat.mul_le_mul (by omega) (by omega)

theorem card_C (m₀ m₁ : ℕ) [NeZero m₀] [NeZero m₁] : Fintype.card (ZMod m₀ × ZMod m₁) = m₀ * m₁ := by
  rw [Fintype.card_prod, ZMod.card, ZMod.card]

/-- The coupling of a selected history is not negative. -/
theorem coupling_nonneg {G : Gauge} {A : History G} (hA : A.Selected) (N p : ℕ) : 0 ≤ A.β N p N := by
  have h1 := (hA.represents N p N le_rfl).band.1
  have h2 := A.levels.fits.delayed N
  linarith

/-- The estimates for the coarsest lattice give the estimates for the boxes on the finest lattice, for every depth. -/
theorem finest_step (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) :
    ∃ β₂ : ℝ, ∀ A : History (pairGroup (ZMod m₀ × ZMod m₁)), A.Selected → A.levels.clock.kernel.penalty = 3 →
      A.levels.clock.kernel.frame_cut ≤ 1/5 → A.levels.clock.kernel.predictor_cut ≤ 1 → β₂ ≤ A.levels.clock.bar →
      ∀ N p : ℕ, CoarseR h₀ h₁ A N p → ∀ (l : ℕ) [NeZero l], l = (A.S.side N p).val →
        Z (bx (3*l) (6*l) l) false (A.β N p N / (m₀ * m₁)) ^ 2 ≤
            2 * Real.exp (41/10000) * Z (bx (6*l) (6*l) l) false (A.β N p N / (m₀ * m₁)) ∧
          Z (bx (3*l) (6*l) l) true (A.β N p N / (m₀ * m₁)) ≤ Z (bx (3*l) (6*l) l) false (A.β N p N / (m₀ * m₁)) / 1000 := by
  have h36 := card_rect h₀ h₁
  obtain ⟨β₂, keep⟩ := sectors_keep (π := comp (ZMod m₀ × ZMod m₁)) comp_price
    (pairGroup_nine (by rw [card_C]; exact le_trans (by norm_num) h36))
  refine ⟨β₂, fun A hA k1 k2 k3 k4 N p hc l _ hl => ?_⟩
  subst hl
  have h := keep A hA k1 k2 k3 k4 N p
  have hβ : 0 ≤ A.β N p N / (m₀ * m₁) := div_nonneg (coupling_nonneg hA N p) (by positivity)
  have hm := Z_half hβ (A.S.side N p).val
  have hW : 0 < partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) (A.β N p N) := partition_pos _
  have hK : 0 < KK (ZMod m₀ × ZMod m₁) (A.S.side N p) := KK_pos
  have hr : q₀ * q₁ ≠ 0 := mul_ne_zero (NeZero.ne q₀) (NeZero.ne q₁)
  have e : ∀ H, P (comp (ZMod m₀ × ZMod m₁)) A N p N H =
      (∫ U in Good (comp (ZMod m₀ × ZMod m₁)) (A.S.side N p) H, bare (A.β N p N) U
        ∂prior (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p)) /
        partition (pairGroup (ZMod m₀ × ZMod m₁)) (A.S.side N p) (A.β N p N) := by
    intro H
    unfold P
    rw [(hA.starts N p).2]
  have h1 := h {holD h₀ h₁}
  have h2 := h {holB h₀ h₁}
  have h3 := h {holb h₀ h₁}
  rw [e, rect_D h₀ h₁, mul_div_right_comm] at h1
  rw [e, rect_B h₀ h₁, mul_div_right_comm] at h2
  rw [e, rect_b h₀ h₁, mul_div_right_comm] at h3
  exact ratio_pow hr (pred_succ hr) (div_pos hK hW) (Z_pos _ _) (Z_pos _ _).le h1 h2 h3 hc.B_le hc.b_le hc.error hm

/-- **The boxes on the finest lattice**, for the group with `K = m₀ m₁` copies: for every selected history with a large bar and a short
period, and for every depth `N`, at the SU(2) coupling `β_N / K`. -/
theorem pair_finest (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ) (hc : 0 < c)
    (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar →
      ∀ (N l : ℕ) [NeZero l], l = (A.S.side N p).val →
        Z (bx (3*l) (6*l) l) false (A.β N p N / (m₀ * m₁)) ^ 2 ≤
            2 * Real.exp (41/10000) * Z (bx (6*l) (6*l) l) false (A.β N p N / (m₀ * m₁)) ∧
          Z (bx (3*l) (6*l) l) true (A.β N p N / (m₀ * m₁)) ≤ Z (bx (3*l) (6*l) l) false (A.β N p N / (m₀ * m₁)) / 1000 := by
  obtain ⟨β₁, H1⟩ := coarse_pairs h₀ h₁ Cl Cq q hσ hc hθ hd
  obtain ⟨β₂, H2⟩ := finest_step h₀ h₁
  exact ⟨max β₁ β₂, fun A p F hb N l _ hl => H2 A F.selected F.penalty_eq F.frame_le F.predictor_le ((le_max_right _ _).trans hb) N p
    (H1 A p F ((le_max_left _ _).trans hb) N) l hl⟩

/-- **The gap on the finest lattice** (compare `finest_gap_all` in `GapAll.lean`): on every circle `y ≥ 6 l`, in both sectors `ε` of
electric flux, for every family of numbers that reads the partition functions. -/
theorem pair_gap (h₀ : m₀ = 6 * q₀) (h₁ : m₁ = 6 * q₁) (Cl : Clip) {σ c θ₀ : ℝ} (Cq : ℝ) (q : ℕ) (hσ : 0 < σ) (hc : 0 < c)
    (hθ : θ₀ ≤ 1/4) (hd : Cl.direct ≤ 1) :
    ∃ β₁ : ℝ, ∀ (A : History (pairGroup (ZMod m₀ × ZMod m₁))) (p : ℕ), First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar →
      ∀ N l : ℕ, l = (A.S.side N p).val → ∀ ε : ℝ, (ε = 1 ∨ ε = -1) → ∀ y : ℕ, 6*l ≤ y →
        (∃ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε (A.β N p N / (m₀ * m₁))) y lam top) ∧
          ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l ε (A.β N p N / (m₀ * m₁))) y lam top →
            ∀ j, j ≠ top → lam j ≤ Real.exp (-(13/10) / l) * lam top := by
  obtain ⟨β₁, H⟩ := pair_finest h₀ h₁ Cl Cq q hσ hc hθ hd
  refine ⟨β₁, fun A p F hb N l hl ε hε y hy => ?_⟩
  haveI : NeZero l := ⟨by rw [hl]; exact (A.S.side N p).ne_zero⟩
  have hβ : 0 ≤ A.β N p N / (m₀ * m₁) := div_nonneg (coupling_nonneg F.selected N p) (by positivity)
  obtain ⟨a1, a2⟩ := H A p F hb N l hl
  exact YM.Sheets.gap_box_all hβ l a1 a2 hε hy
end Rect
end YM.Pairs
#print axioms YM.Pairs.ratio_pow
#print axioms YM.Pairs.rect_b
#print axioms YM.Pairs.finest_step
#print axioms YM.Pairs.pair_finest
#print axioms YM.Pairs.pair_gap
