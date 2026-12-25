import PairRect
import Laplace
/-!
# YM-R110xz: the quotient of the Gaussian integrals on a cover with many components

`quo P L R lam β` is the Gaussian integral of the averaged action over that of the gauge directions, for the fields on the boxes
`P × Box L`.  Nothing here mentions a gauge group, except the number of points of a cover.

* `card_cover`, `side_le`: a cover of the cube with `n` sites per side by `K = card C` copies has `K n⁴` points, and its boxes have
  no side longer than `K n`;
* `quo_pow`: **the quotient factorizes over the components**, `quo P L = quo Unit L ^ card P`;
* `quo_ratio`: so the Gaussian cost of the change of the sector (`ratio_le` of `Grid.lean`, two boxes (3n, 6n) against one box
  (6n, 6n)) can be used to the power `r`, for `2 r` boxes against `r` boxes;
* `quo_low`: a rough lower bound (`quot_low` of `Weights.lean` at another coupling).
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open Lattice
open YM.Sheets (LL kD kB exp_nat_ge)
open YMR110x (Box Vx Mo mom Rows TT GG gint sym)
open YMAlt (wR)
open scoped BigOperators

/-! ### The points and the sides of a cover -/
section Card
variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]
variable {n : Side} {P : Type} [Fintype P] {k : Fin 4 → ℕ} [∀ i, NeZero (k i)] {δ : C ≃ P × (∀ i, ZMod (k i))}

include δ in
theorem card_cover : Fintype.card (Vx P (LL n k)) = Fintype.card C * n.val ^ 4 := by
  have h1 : Fintype.card (Site n × C) = Fintype.card (P × Box (LL n k)) := Fintype.card_congr (chi n δ)
  have h2 : Fintype.card (Site n × C) = n.val ^ 4 * Fintype.card C := by rw [Fintype.card_prod, site_card]
  exact h1.symm.trans (h2.trans (mul_comm _ _))

include δ in
theorem k_le (i : Fin 4) : k i ≤ Fintype.card C := by
  have h1 : Fintype.card C = Fintype.card P * ∏ j, k j := by
    rw [Fintype.card_congr δ, Fintype.card_prod, Fintype.card_pi]
    simp only [ZMod.card]
  have h2 : k i ∣ Fintype.card C := by
    rw [h1]
    exact dvd_mul_of_dvd_right (Finset.dvd_prod_of_mem k (Finset.mem_univ i)) _
  exact Nat.le_of_dvd Fintype.card_pos h2

include δ in
theorem side_le (i : Fin 4) : LL n k i ≤ Fintype.card C * n.val :=
  Nat.mul_le_mul_right n.val (k_le (δ := δ) i)

include δ in
theorem two_le_pow : (2 : ℝ) ≤ 2 ^ Fintype.card P := by
  haveI : Nonempty P := ⟨(δ 0).1⟩
  have h : 1 ≤ Fintype.card P := Nat.succ_le_of_lt Fintype.card_pos
  calc (2 : ℝ) = 2 ^ 1 := (pow_one _).symm
    _ ≤ 2 ^ Fintype.card P := pow_le_pow_right₀ (by norm_num) h
end Card

/-! ### The quotient -/

/-- The Gaussian integral of the averaged action over that of the gauge directions. -/
def quo (P : Type) [Fintype P] (L : Fin 4 → ℕ) [∀ i, NeZero (L i)] (R : Rows) (lam β : ℝ) : ℝ :=
  gint (TT (P := P) (L := L) (𝕜 := ℝ) R lam) β / gint (GG (P := P) (L := L) (𝕜 := ℝ)) β

theorem quo_congr (P : Type) [Fintype P] {L L' : Fin 4 → ℕ} [∀ i, NeZero (L i)] [∀ i, NeZero (L' i)] (h : L = L') (R : Rows)
    (lam β : ℝ) : quo P L R lam β = quo P L' R lam β := by
  subst h; rfl

/-- The momenta do not know the component. -/
theorem sum_mom {P : Type} [Fintype P] {L : Fin 4 → ℕ} [∀ i, NeZero (L i)] (H : (Fin 4 → ℝ) → ℝ) :
    ∑ κ : Mo P L, H (mom κ) = Fintype.card P * ∑ κ : Mo Unit L, H (mom κ) := by
  have e0 : ∀ (p : P) (x : Fin 3 × Box L), mom ((p, x) : Mo P L) = mom (((), x) : Mo Unit L) := fun _ _ => rfl
  have e1 : ∑ κ : Mo P L, H (mom κ) = ∑ _p : P, ∑ x : Fin 3 × Box L, H (mom (((), x) : Mo Unit L)) := by
    refine (Fintype.sum_prod_type (f := fun κ : P × Fin 3 × Box L => H (mom (κ : Mo P L)))).trans ?_
    exact Finset.sum_congr rfl fun p _ => Finset.sum_congr rfl fun x _ => congrArg H (e0 p x)
  have e2 : ∑ κ : Mo Unit L, H (mom κ) = ∑ x : Fin 3 × Box L, H (mom (((), x) : Mo Unit L)) := by
    refine (Fintype.sum_prod_type (f := fun κ : Unit × Fin 3 × Box L => H (mom (κ : Mo Unit L)))).trans ?_
    exact Fintype.sum_unique (f := fun u : Unit => ∑ x : Fin 3 × Box L, H (mom ((u, x) : Mo Unit L)))
  rw [e1, e2, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]

section Quo
variable {P : Type} [Fintype P] [DecidableEq P] {L : Fin 4 → ℕ} [∀ i, NeZero (L i)] (R : Rows) {lam β : ℝ}

theorem quo_pos (hβ : 0 < β) (hlam : 0 < lam) (hlam1 : lam ≤ 1) : 0 < quo P L R lam β := by
  unfold quo
  rw [YMR110x.quotient R hβ hlam hlam1]
  have h : 0 < √(Real.pi / β) := Real.sqrt_pos.2 (by positivity)
  exact mul_pos (pow_pos h _) (Real.exp_pos _)

/-- **The quotient factorizes over the components.** -/
theorem quo_pow (hβ : 0 < β) (hlam : 0 < lam) (hlam1 : lam ≤ 1) : quo P L R lam β = quo Unit L R lam β ^ Fintype.card P := by
  have a := YMR110x.quotient (P := P) (L := L) R hβ hlam hlam1
  have b := YMR110x.quotient (P := Unit) (L := L) R hβ hlam hlam1
  have s : ∑ κ : Mo P L, (Real.log (((sym R).KR lam (mom κ)).det).re - 2 * Real.log (wR (mom κ))) =
      Fintype.card P * ∑ κ : Mo Unit L, (Real.log (((sym R).KR lam (mom κ)).det).re - 2 * Real.log (wR (mom κ))) :=
    sum_mom (P := P) (L := L) fun q => Real.log (((sym R).KR lam q).det).re - 2 * Real.log (wR q)
  have c : Fintype.card (Vx P L) = Fintype.card P * Fintype.card (Vx Unit L) := by
    simp only [Fintype.card_prod, Fintype.card_unit, one_mul]
  unfold quo
  rw [a, b, s, c, mul_pow, ← pow_mul, ← Real.exp_nat_mul]
  congr 1
  · congr 1; ring
  · congr 1; ring

/-- **A rough lower bound for the quotient**, at the coupling `b / (2 K)`. -/
theorem quo_low {A b Λ K : ℝ} (hA : ∀ Q, ∑' m, |R.c Q m| ≤ A) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hK : 1 ≤ K) (hb : K ≤ b)
    (hΛ1 : 1 ≤ Λ) (hΛ : ∀ i, (L i : ℝ) ≤ Λ) :
    Real.exp (-((Fintype.card (Vx P L) : ℝ) * (6 * Real.log b + 31 + 4 * A ^ 2 + 12 * Λ ^ 2))) ≤ quo P L R lam (b / (2 * K)) := by
  have hK0 : 0 < K := by linarith
  have hb0 : 0 < b := by linarith
  have h1 : 1 ≤ 36 * b / K := by rw [le_div_iff₀ hK0]; linarith
  have h2 := YMR110x.quot_low (P := P) (L := L) R hA hlam hlam1 h1 hΛ1 hΛ
  have e : 36 * b / K / 72 = b / (2 * K) := by
    rw [div_div, div_eq_div_iff (by positivity) (by positivity)]; ring
  rw [e] at h2
  refine le_trans (Real.exp_le_exp.2 (neg_le_neg ?_)) h2
  refine mul_le_mul_of_nonneg_left ?_ (Nat.cast_nonneg _)
  have h5 : (36 : ℝ) ≤ Real.exp 4 := by
    refine le_trans ?_ ((exp_nat_ge 4).trans (le_of_eq (by norm_num)))
    norm_num
  have h6 : Real.log 36 ≤ 4 := by
    have h := Real.log_le_log (by norm_num) h5
    rwa [Real.log_exp] at h
  have h3 : Real.log (36 * b / K) ≤ Real.log b + 4 := by
    calc Real.log (36 * b / K) ≤ Real.log (36 * b) := Real.log_le_log (by positivity) (div_le_self (by positivity) hK)
      _ = Real.log 36 + Real.log b := Real.log_mul (by norm_num) hb0.ne'
      _ ≤ Real.log b + 4 := by linarith
  linarith
end Quo

/-! ### The boxes of the two sectors -/

theorem LL_66 (n : Side) : LL n (kr 6 6) = LL n kD := by funext i; fin_cases i <;> rfl
theorem LL_36 (n : Side) : LL n (kr 3 6) = LL n kB := by funext i; fin_cases i <;> rfl

/-- What `ratio_le` gives: two boxes (3n, 6n) against one box (6n, 6n), for all periods from `l0` on. -/
def Ratio (σ lam A : ℝ) (l0 : ℕ) : Prop :=
  ∀ n : Side, l0 ≤ n.val → ∀ R : Rows, (sym R).Admissible σ lam A → ∀ β : ℝ, 0 < β →
    quo (ZMod 2) (LL n kB) R lam β ≤ Real.exp 0.004 * quo Unit (LL n kD) R lam β

theorem ratio_ex {σ lam A : ℝ} (hσ : 0 < σ) (hlam : 0 < lam) (hlam1 : lam ≤ 1) (hA : 0 ≤ A) : ∃ l0 : ℕ, Ratio σ lam A l0 := by
  obtain ⟨l0, h⟩ := YMR110x.ratio_le hσ hlam hlam1 hA
  exact ⟨l0, fun n hn R hR β hβ => h n hn R hR β hβ⟩

/-- **The Gaussian cost of the change of the sector**, for `2 r` boxes (3n, 6n) against `r` boxes (6n, 6n). -/
theorem quo_ratio {P P' : Type} [Fintype P] [DecidableEq P] [Fintype P'] [DecidableEq P'] {n : Side} (R : Rows) {lam β c : ℝ}
    (hβ : 0 < β) (hlam : 0 < lam) (hlam1 : lam ≤ 1)
    (h : quo (ZMod 2) (LL n kB) R lam β ≤ c * quo Unit (LL n kD) R lam β) {r : ℕ}
    (h1 : Fintype.card P = 2 * r) (h2 : Fintype.card P' = r) :
    quo P (LL n (kr 3 6)) R lam β ≤ c ^ r * quo P' (LL n (kr 6 6)) R lam β := by
  have a1 : quo P (LL n (kr 3 6)) R lam β = quo (ZMod 2) (LL n kB) R lam β ^ r := by
    rw [quo_congr P (LL_36 n), quo_pow (P := P) R hβ hlam hlam1, h1, pow_mul, quo_pow (P := ZMod 2) R hβ hlam hlam1, ZMod.card]
  have a2 : quo P' (LL n (kr 6 6)) R lam β = quo Unit (LL n kD) R lam β ^ r := by
    rw [quo_congr P' (LL_66 n), quo_pow (P := P') R hβ hlam hlam1, h2]
  rw [a1, a2, ← mul_pow]
  exact pow_le_pow_left₀ (quo_pos (P := ZMod 2) R hβ hlam hlam1).le h r
end YM.Pairs
#print axioms YM.Pairs.card_cover
#print axioms YM.Pairs.quo_pow
#print axioms YM.Pairs.quo_low
#print axioms YM.Pairs.quo_ratio
