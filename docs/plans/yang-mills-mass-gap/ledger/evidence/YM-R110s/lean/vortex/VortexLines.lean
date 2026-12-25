import Mathlib
import Box
import Gauss
import Quat
import Flat
import NFQuat
import NFGauge
import VortexAlg
/-!
# YM-R110sd, part 2: the Wilson lines of a field with small plaquettes

Directions 2, 3 of Lean are the directions 3, 4 of the note.  `S` is a set of sites that depends on the first two
coordinates only; `Small S U τ`: the plaquettes in `S` are within `τ` of the signs of the twist of class a.

* `H U x k`: the product of the links of `U` from `x` once around the direction `k`.
* `H_shift`: transport along one link changes `H` by at most `L k * τ`, up to the sign `sg`.
* `anti`: the two lines anticommute up to `L 3 * L 2 * τ`.
* `comb f x`: a combination of `1, H 2, H 3, H 2 * H 3`; `comb_low`: its norm is at least that of the coefficients, up to
  the error; `comb_shift`: its transport along one link.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110sd
open Quaternion YMR110x

variable {L : Fin 4 → ℕ}

/-- The sign of the twist of class a, for both orders of the directions. -/
def tw (x : Box L) (i j : Fin 4) : ℝ :=
  if ((i = 2 ∧ j = 3) ∨ (i = 3 ∧ j = 2)) ∧ x 2 = -1 ∧ x 3 = -1 then -1 else 1

theorem tw_abs (x : Box L) (i j : Fin 4) : |tw x i j| = 1 := by unfold tw; split_ifs <;> simp
theorem tw_sq (x : Box L) (i j : Fin 4) : tw x i j * tw x i j = 1 := by unfold tw; split_ifs <;> norm_num

/-- A set of sites that depends on the first two coordinates only. -/
def Thick (S : Set (Box L)) : Prop := ∀ (x : Box L) (k : Fin 4), (k = 2 ∨ k = 3) → ∀ m : ℕ, (x + m • e k ∈ S ↔ x ∈ S)

/-- The plaquettes in `S` are small, up to the signs of the twist. -/
def Small (S : Set (Box L)) (U : Field L) (τ : ℝ) : Prop :=
  ∀ (x : Box L) (i j : Fin 4), i ≠ j → x ∈ S → x + e i ∈ S → x + e j ∈ S → ‖tw x i j • qt (plaq U x i j) - 1‖ ≤ τ

/-- The product of `m` links of the direction `k` from `x` on. -/
def ray (U : Field L) (x : Box L) (k : Fin 4) : ℕ → SU2
  | 0 => 1
  | m + 1 => ray U x k m * U (x + m • e k, k)

theorem step_e (x : Box L) (k : Fin 4) (m : ℕ) : x + (m + 1) • (e k : Box L) = x + m • e k + e k := by
  rw [succ_nsmul, add_assoc]

theorem ray_front (U : Field L) (x : Box L) (k : Fin 4) (m : ℕ) :
    U (x, k) * ray U (x + e k) k m = ray U x k (m + 1) := by
  induction m with
  | zero => simp [ray]
  | succ m ih =>
    have h : x + e k + m • e k = x + (m + 1) • e k := by rw [step_e]; exact add_right_comm _ _ _
    calc U (x, k) * ray U (x + e k) k (m + 1) = U (x, k) * (ray U (x + e k) k m * U (x + e k + m • e k, k)) := rfl
      _ = ray U x k (m + 1) * U (x + (m + 1) • e k, k) := by rw [← mul_assoc, ih, h]
      _ = ray U x k (m + 1 + 1) := rfl

/-- The line moved sideways by one link, one step longer. -/
theorem ray_side (U : Field L) (x : Box L) (i k : Fin 4) (m : ℕ) :
    U (x, i) * ray U (x + e i) k (m + 1) * (U (x + (m + 1) • e k, i))⁻¹
      = (U (x, i) * ray U (x + e i) k m * (U (x + m • e k, i))⁻¹) * plaq U (x + m • e k) i k * U (x + m • e k, k) := by
  have h1 : x + e i + m • e k = x + m • e k + e i := add_right_comm _ _ _
  have h2 : ray U (x + e i) k (m + 1) = ray U (x + e i) k m * U (x + m • e k + e i, k) := by rw [← h1]; rfl
  rw [h2, step_e]
  unfold plaq
  group

theorem strip {S : Set (Box L)} (hS : Thick S) {U : Field L} {τ : ℝ} (hU : Small S U τ) {x : Box L} {i k : Fin 4}
    (hk : k = 2 ∨ k = 3) (hik : i ≠ k) (hx : x ∈ S) (hi : x + e i ∈ S) (m : ℕ) :
    ‖qt (U (x, i) * ray U (x + e i) k m * (U (x + m • e k, i))⁻¹)
      - (∏ t ∈ Finset.range m, tw (x + t • e k) i k) • qt (ray U x k m)‖ ≤ m * τ := by
  induction m with
  | zero => simp [ray, qt_one]
  | succ m ih =>
    have m1 : x + m • e k ∈ S := (hS x k hk m).2 hx
    have m2 : x + m • e k + e i ∈ S := by
      have := (hS (x + e i) k hk m).2 hi
      rwa [add_right_comm] at this
    have m3 : x + m • e k + e k ∈ S := by
      have := (hS x k hk (m + 1)).2 hx
      rwa [step_e] at this
    have p := hU (x + m • e k) i k hik m1 m2 m3
    have ht := tw_sq (x + m • e k) i k
    have hta := tw_abs (x + m • e k) i k
    have r1 : ray U x k (m + 1) = ray U x k m * U (x + m • e k, k) := rfl
    rw [ray_side, r1, Finset.prod_range_succ]
    generalize U (x, i) * ray U (x + e i) k m * (U (x + m • e k, i))⁻¹ = A at ih ⊢
    generalize ray U x k m = r at ih ⊢
    generalize (∏ t ∈ Finset.range m, tw (x + t • e k) i k) = s at ih ⊢
    generalize tw (x + m • e k) i k = t at p ht hta ⊢
    generalize plaq U (x + m • e k) i k = P at p ⊢
    generalize U (x + m • e k, k) = u
    have h1 : qt A * (t • (t • qt P - 1)) = qt A * qt P - t • qt A := by
      rw [smul_sub, smul_smul, ht, one_smul, mul_sub, mul_smul_comm, mul_one]
    have h2 : qt (A * P * u) - (s * t) • qt (r * u) = (qt A * (t • (t • qt P - 1)) + t • (qt A - s • qt r)) * qt u := by
      rw [h1, smul_sub, smul_smul, sub_add_sub_cancel, sub_mul, smul_mul_assoc, mul_comm t s, qt_mul, qt_mul, qt_mul]
    rw [h2, norm_mul, norm_qt, mul_one]
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul, norm_qt, one_mul, norm_smul, norm_smul, Real.norm_eq_abs, hta, one_mul, one_mul]
    push_cast
    linarith

theorem nsmul_e (k : Fin 4) : (L k) • (e k : Box L) = 0 := by
  funext j
  by_cases h : j = k
  · subst h; simp [e]
  · simp [e, Pi.single_eq_of_ne h]

theorem prod_sign {n : ℕ} [NeZero n] (a : ZMod n) :
    ∏ t ∈ Finset.range n, (if a + (t : ZMod n) = -1 then (-1:ℝ) else 1) = -1 := by
  rw [Finset.prod_eq_single ((-1 - a).val)]
  · have h : a + (((-1 - a).val : ℕ) : ZMod n) = -1 := by rw [ZMod.natCast_zmod_val]; ring
    rw [if_pos h]
  · intro t ht hne
    rw [if_neg]
    intro h
    apply hne
    have h1 : (t : ZMod n) = -1 - a := by rw [← h]; ring
    rw [← h1, ZMod.val_natCast, Nat.mod_eq_of_lt (Finset.mem_range.1 ht)]
  · intro h; exact absurd (Finset.mem_range.2 (ZMod.val_lt _)) h

/-- The sign that the line of direction `k` gets when it is moved along a link of direction `i`. -/
def sg (x : Box L) (i k : Fin 4) : ℝ := if (i = 2 ∧ k = 3 ∧ x 2 = -1) ∨ (i = 3 ∧ k = 2 ∧ x 3 = -1) then -1 else 1

theorem sg_abs (x : Box L) (i k : Fin 4) : |sg x i k| = 1 := by unfold sg; split_ifs <;> simp

theorem at_same (x : Box L) (k : Fin 4) (t : ℕ) : (x + t • e k : Box L) k = x k + (t : ZMod (L k)) := by simp [e]
theorem at_other (x : Box L) {j k : Fin 4} (h : j ≠ k) (t : ℕ) : (x + t • e k : Box L) j = x j := by
  simp [e, Pi.single_eq_of_ne h]

variable [∀ i, NeZero (L i)]

theorem prod_tw (x : Box L) {i k : Fin 4} (hk : k = 2 ∨ k = 3) (hik : i ≠ k) :
    ∏ t ∈ Finset.range (L k), tw (x + t • e k) i k = sg x i k := by
  have h23 : (2 : Fin 4) ≠ 3 := by decide
  rcases hk with rfl | rfl
  · by_cases h : i = 3 ∧ x 3 = -1
    · obtain ⟨rfl, h3⟩ := h
      have e1 : sg x 3 2 = -1 := by unfold sg; rw [if_pos (Or.inr ⟨rfl, rfl, h3⟩)]
      rw [e1, ← prod_sign (x 2)]
      refine Finset.prod_congr rfl fun t _ => ?_
      unfold tw
      rw [at_same, at_other x h23.symm]
      simp [h3]
    · have e1 : sg x i 2 = 1 := by
        unfold sg; rw [if_neg]
        rintro (⟨-, h2, -⟩ | ⟨h1, -, h2⟩)
        · exact h23 h2
        · exact h ⟨h1, h2⟩
      rw [e1]
      refine Finset.prod_eq_one fun t _ => ?_
      unfold tw
      rw [at_other x h23.symm, if_neg]
      rintro ⟨⟨-, h2⟩ | ⟨h1, -⟩, -, h3⟩
      · exact h23 h2
      · exact h ⟨h1, h3⟩
  · by_cases h : i = 2 ∧ x 2 = -1
    · obtain ⟨rfl, h3⟩ := h
      have e1 : sg x 2 3 = -1 := by unfold sg; rw [if_pos (Or.inl ⟨rfl, rfl, h3⟩)]
      rw [e1, ← prod_sign (x 3)]
      refine Finset.prod_congr rfl fun t _ => ?_
      unfold tw
      rw [at_same, at_other x h23]
      simp [h3]
    · have e1 : sg x i 3 = 1 := by
        unfold sg; rw [if_neg]
        rintro (⟨h1, -, h2⟩ | ⟨-, h2, -⟩)
        · exact h ⟨h1, h2⟩
        · exact h23 h2.symm
      rw [e1]
      refine Finset.prod_eq_one fun t _ => ?_
      unfold tw
      rw [at_other x h23, if_neg]
      rintro ⟨⟨h1, -⟩ | ⟨-, h2⟩, h3, -⟩
      · exact h ⟨h1, h3⟩
      · exact h23 h2.symm

/-- The Wilson line from `x` once around the direction `k`. -/
def H (U : Field L) (x : Box L) (k : Fin 4) : SU2 := ray U x k (L k)

omit [∀ i, NeZero (L i)] in
theorem H_self (U : Field L) (x : Box L) (k : Fin 4) : U (x, k) * H U (x + e k) k * (U (x, k))⁻¹ = H U x k := by
  unfold H
  have h : ray U x k (L k + 1) = ray U x k (L k) * U (x + (L k) • e k, k) := rfl
  rw [ray_front, h, nsmul_e, add_zero, mul_assoc, mul_inv_cancel, mul_one]

theorem H_shift {S : Set (Box L)} (hS : Thick S) {U : Field L} {τ : ℝ} (hτ : 0 ≤ τ) (hU : Small S U τ) {x : Box L} {i k : Fin 4}
    (hk : k = 2 ∨ k = 3) (hx : x ∈ S) (hi : x + e i ∈ S) :
    ‖qt (U (x, i) * H U (x + e i) k * (U (x, i))⁻¹) - sg x i k • qt (H U x k)‖ ≤ L k * τ := by
  by_cases h : i = k
  · subst h
    have e2 : sg x i i = 1 := by
      unfold sg; rw [if_neg]
      rintro (⟨h1, h2, -⟩ | ⟨h1, h2, -⟩)
      · rw [h1] at h2; exact absurd h2 (by decide)
      · rw [h1] at h2; exact absurd h2 (by decide)
    rw [H_self, e2, one_smul, sub_self, norm_zero]; positivity
  · have h1 := strip hS hU hk h hx hi (L k)
    rw [nsmul_e, add_zero, prod_tw x hk h] at h1
    exact h1

/-- Conjugation with a unit quaternion does not change distances. -/
theorem conj_dist (g a b : SU2) (t : ℝ) : ‖qt (g * a * g⁻¹) - t • qt (g * b * g⁻¹)‖ = ‖qt a - t • qt b‖ := by
  have h : qt (g * a * g⁻¹) - t • qt (g * b * g⁻¹) = qt g * (qt a - t • qt b) * qt g⁻¹ := by
    rw [qt_mul, qt_mul, qt_mul, qt_mul, mul_sub, sub_mul, mul_smul_comm, smul_mul_assoc]
  rw [h, norm_mul, norm_mul, norm_qt, norm_qt, one_mul, mul_one]

/-- The two lines anticommute. -/
theorem anti {S : Set (Box L)} (hS : Thick S) {U : Field L} {τ : ℝ} (hτ : 0 ≤ τ) (hU : Small S U τ) {x : Box L} (hx : x ∈ S) :
    ‖qt (H U x 3 * H U x 2 * (H U x 3)⁻¹) + qt (H U x 2)‖ ≤ L 3 * (L 2 * τ) := by
  have key : ∀ m : ℕ, ‖qt (ray U x 3 m * H U (x + m • e 3) 2 * (ray U x 3 m)⁻¹)
      - (∏ t ∈ Finset.range m, sg (x + t • e 3) 3 2) • qt (H U x 2)‖ ≤ m * (L 2 * τ) := by
    intro m
    induction m with
    | zero => simp [ray]
    | succ m ih =>
      have m1 : x + m • e 3 ∈ S := (hS x 3 (Or.inr rfl) m).2 hx
      have m2 : x + m • e 3 + e 3 ∈ S := by
        have := (hS x 3 (Or.inr rfl) (m + 1)).2 hx
        rwa [step_e] at this
      have p := H_shift hS hτ hU (Or.inl rfl) m1 m2
      have hta := sg_abs (x + m • e 3) 3 2
      have r1 : ray U x 3 (m + 1) = ray U x 3 m * U (x + m • e 3, 3) := rfl
      have r2 : ray U x 3 m * U (x + m • e 3, 3) * H U (x + m • e 3 + e 3) 2 * (ray U x 3 m * U (x + m • e 3, 3))⁻¹
          = ray U x 3 m * (U (x + m • e 3, 3) * H U (x + m • e 3 + e 3) 2 * (U (x + m • e 3, 3))⁻¹) * (ray U x 3 m)⁻¹ := by
        group
      rw [r1, step_e, r2, Finset.prod_range_succ]
      rw [← conj_dist (ray U x 3 m)] at p
      generalize qt (ray U x 3 m * (U (x + m • e 3, 3) * H U (x + m • e 3 + e 3) 2 * (U (x + m • e 3, 3))⁻¹) * (ray U x 3 m)⁻¹) = A at p ⊢
      generalize qt (ray U x 3 m * H U (x + m • e 3) 2 * (ray U x 3 m)⁻¹) = B at p ih
      generalize sg (x + m • e 3) 3 2 = t at p hta ⊢
      generalize (∏ t ∈ Finset.range m, sg (x + t • e 3) 3 2) = s at ih ⊢
      have h : A - (s * t) • qt (H U x 2) = (A - t • B) + t • (B - s • qt (H U x 2)) := by
        rw [smul_sub, smul_smul, mul_comm t s]; abel
      rw [h]
      refine (norm_add_le _ _).trans ?_
      rw [norm_smul, Real.norm_eq_abs, hta, one_mul]
      push_cast
      linarith
  have h := key (L 3)
  have hp : ∏ t ∈ Finset.range (L 3), sg (x + t • e 3) 3 2 = -1 := by
    rw [← prod_sign (x 3)]
    refine Finset.prod_congr rfl fun t _ => ?_
    unfold sg
    rw [at_same]
    simp
  rw [nsmul_e, add_zero, hp, neg_one_smul, sub_neg_eq_add] at h
  exact h

/-! ### Combinations of the lines -/

/-- A combination of `1`, the two lines and their product. -/
def comb (U : Field L) (f : Fin 4 → ℝ) (x : Box L) : ℍ[ℝ] :=
  f 0 • (1:ℍ[ℝ]) + f 1 • qt (H U x 2) + f 2 • qt (H U x 3) + f 3 • (qt (H U x 2) * qt (H U x 3))

theorem norm_exact (f : Fin 4 → ℝ) :
    ‖f 0 • (1:ℍ[ℝ]) + f 1 • E1 + f 2 • E2 + f 3 • (E1 * E2)‖ ^ 2 = f 0 ^ 2 + f 1 ^ 2 + f 2 ^ 2 + f 3 ^ 2 := by
  rw [sq, ← Quaternion.normSq_eq_norm_mul_self, Quaternion.normSq_def']
  simp [E1, E2]

theorem abs4 {f : Fin 4 → ℝ} (hf : ∀ a, |f a| ≤ 1) {a b c d : ℍ[ℝ]} {A B C D : ℝ} (ha : ‖a‖ ≤ A) (hb : ‖b‖ ≤ B) (hc : ‖c‖ ≤ C)
    (hd : ‖d‖ ≤ D) : ‖f 0 • a + f 1 • b + f 2 • c + f 3 • d‖ ≤ A + B + C + D := by
  have s (r : ℝ) (q : ℍ[ℝ]) (Q : ℝ) (hr : |r| ≤ 1) (hq : ‖q‖ ≤ Q) : ‖r • q‖ ≤ Q := by
    rw [norm_smul, Real.norm_eq_abs]
    have := mul_le_mul hr hq (norm_nonneg _) zero_le_one
    linarith
  have t1 := norm_add_le (f 0 • a + f 1 • b + f 2 • c) (f 3 • d)
  have t2 := norm_add₃_le (a := f 0 • a) (b := f 1 • b) (c := f 2 • c)
  linarith [s _ _ _ (hf 0) ha, s _ _ _ (hf 1) hb, s _ _ _ (hf 2) hc, s _ _ _ (hf 3) hd]

omit [∀ i, NeZero (L i)] in
theorem comb_up (U : Field L) {f : Fin 4 → ℝ} (hf : ∀ a, |f a| ≤ 1) (x : Box L) : ‖comb U f x‖ ≤ 4 := by
  have h := abs4 hf (a := 1) (b := qt (H U x 2)) (c := qt (H U x 3)) (d := qt (H U x 2) * qt (H U x 3))
    (A := 1) (B := 1) (C := 1) (D := 1) (by simp) (norm_qt _).le (norm_qt _).le (by rw [norm_mul, norm_qt, norm_qt, one_mul])
  unfold comb; linarith

theorem comb_low {S : Set (Box L)} (hS : Thick S) {U : Field L} {τ : ℝ} (hτ : 0 ≤ τ) (hU : Small S U τ) {x : Box L} (hx : x ∈ S)
    {f : Fin 4 → ℝ} (hf : ∀ a, |f a| ≤ 1) {r : ℝ} (hr : r ^ 2 ≤ f 0 ^ 2 + f 1 ^ 2 + f 2 ^ 2 + f 3 ^ 2) :
    r - 6 * (L 3 * (L 2 * τ)) ≤ ‖comb U f x‖ := by
  have hA := anti hS hτ hU hx
  obtain ⟨θ, hθ⟩ : ∃ θ : ℝ, θ = L 3 * (L 2 * τ) := ⟨_, rfl⟩
  rw [← hθ] at hA ⊢
  -- the commutator
  have hc : dq (H U x 2 * H U x 3 * (H U x 2)⁻¹ * (H U x 3)⁻¹) mone ≤ θ := by
    have h1 : H U x 2 * H U x 3 * (H U x 2)⁻¹ * (H U x 3)⁻¹ = (H U x 3 * H U x 2 * (H U x 3)⁻¹ * (H U x 2)⁻¹)⁻¹ := by group
    rw [h1, ← mone_inv, dq_inv]
    have h2 := dq_mul_right (H U x 3 * H U x 2 * (H U x 3)⁻¹ * (H U x 2)⁻¹) mone (H U x 2)
    rw [inv_mul_cancel_right] at h2
    rw [← h2]
    unfold dq
    rw [qt_mul mone, qt_mone, neg_one_mul, sub_neg_eq_add]
    exact hA
  obtain ⟨g, g1, g2⟩ := pair_lemma (H U x 2) (H U x 3)
  have g1' : ‖qt (g * H U x 2 * g⁻¹) - E1‖ ≤ 2 * θ := by rw [← qt_q1]; exact g1.trans (by linarith)
  have g2' : ‖qt (g * H U x 3 * g⁻¹) - E2‖ ≤ θ := by rw [← qt_q2]; exact g2.trans hc
  have hg : qt g * qt g⁻¹ = 1 := by rw [← qt_mul, mul_inv_cancel, qt_one]
  have hg' : qt g⁻¹ * qt g = 1 := by rw [← qt_mul, inv_mul_cancel, qt_one]
  -- conjugate the combination
  have h3 : qt g * comb U f x * qt g⁻¹ = f 0 • (1:ℍ[ℝ]) + f 1 • qt (g * H U x 2 * g⁻¹) + f 2 • qt (g * H U x 3 * g⁻¹)
      + f 3 • (qt (g * H U x 2 * g⁻¹) * qt (g * H U x 3 * g⁻¹)) := by
    have h4 : qt (g * H U x 2 * g⁻¹) * qt (g * H U x 3 * g⁻¹) = qt g * (qt (H U x 2) * qt (H U x 3)) * qt g⁻¹ := by
      rw [← qt_mul, ← qt_mul, ← qt_mul, ← qt_mul]; congr 1; group
    rw [h4, qt_mul, qt_mul, qt_mul, qt_mul]
    unfold comb
    simp only [mul_add, add_mul, mul_smul_comm, smul_mul_assoc, mul_one, hg]
  have h5 : ‖comb U f x‖ = ‖qt g * comb U f x * qt g⁻¹‖ := by
    rw [norm_mul, norm_mul, norm_qt, norm_qt, one_mul, mul_one]
  rw [h5, h3]
  have h6 := norm_exact f
  obtain ⟨N, hN⟩ : ∃ N : ℝ, N = ‖f 0 • (1:ℍ[ℝ]) + f 1 • E1 + f 2 • E2 + f 3 • (E1 * E2)‖ := ⟨_, rfl⟩
  rw [← hN] at h6
  have h7 : r ≤ N := by
    have : r ^ 2 ≤ N ^ 2 := by rw [h6]; exact hr
    exact (le_abs_self r).trans (abs_le_of_sq_le_sq this (by rw [hN]; exact norm_nonneg _))
  have h8 : ‖qt (g * H U x 2 * g⁻¹) * qt (g * H U x 3 * g⁻¹) - E1 * E2‖ ≤ 3 * θ := by
    have h9 : qt (g * H U x 2 * g⁻¹) * qt (g * H U x 3 * g⁻¹) - E1 * E2
        = (qt (g * H U x 2 * g⁻¹) - E1) * qt (g * H U x 3 * g⁻¹) + E1 * (qt (g * H U x 3 * g⁻¹) - E2) := by noncomm_ring
    rw [h9]
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul, norm_mul, norm_qt, norm_E1, one_mul, mul_one]; linarith
  have h10 := abs4 hf (a := 0) (A := 0) (by simp) g1' g2' h8
  have h11 : f 0 • (0:ℍ[ℝ]) + f 1 • (qt (g * H U x 2 * g⁻¹) - E1) + f 2 • (qt (g * H U x 3 * g⁻¹) - E2)
      + f 3 • (qt (g * H U x 2 * g⁻¹) * qt (g * H U x 3 * g⁻¹) - E1 * E2)
      = (f 0 • (1:ℍ[ℝ]) + f 1 • qt (g * H U x 2 * g⁻¹) + f 2 • qt (g * H U x 3 * g⁻¹)
        + f 3 • (qt (g * H U x 2 * g⁻¹) * qt (g * H U x 3 * g⁻¹)))
        - (f 0 • (1:ℍ[ℝ]) + f 1 • E1 + f 2 • E2 + f 3 • (E1 * E2)) := by
    simp only [smul_sub, smul_zero]; abel
  rw [h11] at h10
  have h12 := norm_sub_norm_le (f 0 • (1:ℍ[ℝ]) + f 1 • E1 + f 2 • E2 + f 3 • (E1 * E2))
    (f 0 • (1:ℍ[ℝ]) + f 1 • qt (g * H U x 2 * g⁻¹) + f 2 • qt (g * H U x 3 * g⁻¹)
        + f 3 • (qt (g * H U x 2 * g⁻¹) * qt (g * H U x 3 * g⁻¹)))
  rw [norm_sub_rev, ← hN] at h12
  linarith

/-- The four signs of a link of direction `i`. -/
def sgv (x : Box L) (i : Fin 4) : Fin 4 → ℝ := ![1, sg x i 2, sg x i 3, sg x i 2 * sg x i 3]

/-- The transport of a quaternion along a link. -/
def tr (U : Field L) (x : Box L) (i : Fin 4) (q : ℍ[ℝ]) : ℍ[ℝ] := qt (U (x, i)) * q * qt (U (x, i))⁻¹

theorem comb_shift {S : Set (Box L)} (hS : Thick S) {U : Field L} {τ Λ : ℝ} (hτ : 0 ≤ τ) (hU : Small S U τ) (h2 : (L 2 : ℝ) ≤ Λ)
    (h3 : (L 3 : ℝ) ≤ Λ) {x : Box L} {i : Fin 4} (hx : x ∈ S) (hi : x + e i ∈ S) {f : Fin 4 → ℝ} (hf : ∀ a, |f a| ≤ 1) :
    ‖tr U x i (comb U f (x + e i)) - comb U (fun a => sgv x i a * f a) x‖ ≤ 4 * (Λ * τ) := by
  have p2 := (H_shift hS hτ hU (Or.inl rfl) hx hi).trans (mul_le_mul_of_nonneg_right h2 hτ)
  have p3 := (H_shift hS hτ hU (Or.inr rfl) hx hi).trans (mul_le_mul_of_nonneg_right h3 hτ)
  have hu : qt (U (x, i)) * qt (U (x, i))⁻¹ = 1 := by rw [← qt_mul, mul_inv_cancel, qt_one]
  have s2 := sg_abs x i 2
  have s3 := sg_abs x i 3
  have h4 : qt (U (x, i)) * (qt (H U (x + e i) 2) * qt (H U (x + e i) 3)) * qt (U (x, i))⁻¹
      = qt (U (x, i) * H U (x + e i) 2 * (U (x, i))⁻¹) * qt (U (x, i) * H U (x + e i) 3 * (U (x, i))⁻¹) := by
    rw [← qt_mul, ← qt_mul, ← qt_mul, ← qt_mul]; congr 1; group
  have h5 : tr U x i (comb U f (x + e i)) = f 0 • (1:ℍ[ℝ]) + f 1 • qt (U (x, i) * H U (x + e i) 2 * (U (x, i))⁻¹)
      + f 2 • qt (U (x, i) * H U (x + e i) 3 * (U (x, i))⁻¹)
      + f 3 • (qt (U (x, i) * H U (x + e i) 2 * (U (x, i))⁻¹) * qt (U (x, i) * H U (x + e i) 3 * (U (x, i))⁻¹)) := by
    rw [← h4, qt_mul, qt_mul, qt_mul, qt_mul]
    unfold tr comb
    simp only [mul_add, add_mul, mul_smul_comm, smul_mul_assoc, mul_one, hu]
  rw [h5]
  unfold comb sgv
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, one_mul]
  have nA' : ‖qt (U (x, i) * H U (x + e i) 2 * (U (x, i))⁻¹)‖ = 1 := norm_qt _
  have nB' : ‖qt (U (x, i) * H U (x + e i) 3 * (U (x, i))⁻¹)‖ = 1 := norm_qt _
  have nA : ‖qt (H U x 2)‖ = 1 := norm_qt _
  have nB : ‖qt (H U x 3)‖ = 1 := norm_qt _
  generalize qt (U (x, i) * H U (x + e i) 2 * (U (x, i))⁻¹) = A' at p2 nA' ⊢
  generalize qt (U (x, i) * H U (x + e i) 3 * (U (x, i))⁻¹) = B' at p3 nB' ⊢
  generalize qt (H U x 2) = A at p2 nA ⊢
  generalize qt (H U x 3) = B at p3 nB ⊢
  generalize sg x i 2 = s at p2 s2 ⊢
  generalize sg x i 3 = t at p3 s3 ⊢
  have h6 : ‖A' * B' - (s * t) • (A * B)‖ ≤ 2 * (Λ * τ) := by
    have h7 : A' * B' - (s * t) • (A * B) = (A' - s • A) * B' + (s • A) * (B' - t • B) := by
      rw [sub_mul, mul_sub, smul_mul_smul_comm]; abel
    rw [h7]
    refine (norm_add_le _ _).trans ?_
    rw [norm_mul, norm_mul, norm_smul, Real.norm_eq_abs, s2, nA, nB', mul_one, one_mul, one_mul]
    linarith
  have h8 := abs4 hf (a := 0) (A := 0) (by simp) p2 p3 h6
  have h9 : f 0 • (0:ℍ[ℝ]) + f 1 • (A' - s • A) + f 2 • (B' - t • B) + f 3 • (A' * B' - (s * t) • (A * B))
      = f 0 • (1:ℍ[ℝ]) + f 1 • A' + f 2 • B' + f 3 • (A' * B')
        - (f 0 • (1:ℍ[ℝ]) + (s * f 1) • A + (t * f 2) • B + (s * t * f 3) • (A * B)) := by
    simp only [smul_sub, smul_zero, smul_smul]
    rw [mul_comm (f 1) s, mul_comm (f 2) t, mul_comm (f 3) (s * t)]
    abel
  rw [h9] at h8
  linarith

omit [∀ i, NeZero (L i)] in
theorem comb_sub (U : Field L) (f f' : Fin 4 → ℝ) (x : Box L) : comb U f x - comb U f' x = comb U (fun a => f a - f' a) x := by
  unfold comb; simp only [sub_smul]; abel

omit [∀ i, NeZero (L i)] in
theorem comb_norm (U : Field L) (f : Fin 4 → ℝ) (x : Box L) {c : ℝ} (hf : ∀ a, |f a| ≤ c) : ‖comb U f x‖ ≤ 4 * c := by
  unfold comb
  have t1 := norm_add_le (f 0 • (1:ℍ[ℝ]) + f 1 • qt (H U x 2) + f 2 • qt (H U x 3)) (f 3 • (qt (H U x 2) * qt (H U x 3)))
  have t2 := norm_add₃_le (a := f 0 • (1:ℍ[ℝ])) (b := f 1 • qt (H U x 2)) (c := f 2 • qt (H U x 3))
  rw [norm_smul, norm_smul, norm_smul, norm_one, norm_qt, norm_qt, Real.norm_eq_abs, Real.norm_eq_abs, Real.norm_eq_abs] at t2
  rw [norm_smul (f 3), norm_mul, norm_qt, norm_qt, Real.norm_eq_abs] at t1
  linarith [hf 0, hf 1, hf 2, hf 3]

/-! ### Transport -/
omit [∀ i, NeZero (L i)] in
theorem tr_norm (U : Field L) (x : Box L) (i : Fin 4) (q : ℍ[ℝ]) : ‖tr U x i q‖ = ‖q‖ := by
  unfold tr; rw [norm_mul, norm_mul, norm_qt, norm_qt, one_mul, mul_one]
omit [∀ i, NeZero (L i)] in
theorem tr_sub (U : Field L) (x : Box L) (i : Fin 4) (p q : ℍ[ℝ]) : tr U x i (p - q) = tr U x i p - tr U x i q := by
  unfold tr; rw [mul_sub, sub_mul]
omit [∀ i, NeZero (L i)] in
theorem tr_smul (U : Field L) (x : Box L) (i : Fin 4) (r : ℝ) (q : ℍ[ℝ]) : tr U x i (r • q) = r • tr U x i q := by
  unfold tr; rw [mul_smul_comm, smul_mul_assoc]
omit [∀ i, NeZero (L i)] in
theorem qt_inv (u : SU2) : qt u⁻¹ = star (qt u) := by
  have h : qt u⁻¹ * qt u = 1 := by rw [← qt_mul, inv_mul_cancel, qt_one]
  have h' : star (qt u) * qt u = 1 := by rw [Quaternion.star_mul_self, normSq_qt]; simp
  have hne : qt u ≠ 0 := by
    intro h0; have := norm_qt u; rw [h0, norm_zero] at this; exact zero_ne_one this
  exact mul_right_cancel₀ hne (h.trans h'.symm)
omit [∀ i, NeZero (L i)] in
theorem tr_mul (U : Field L) (x : Box L) (i : Fin 4) (p q : ℍ[ℝ]) : tr U x i (p * q) = tr U x i p * tr U x i q := by
  have h : qt (U (x, i))⁻¹ * qt (U (x, i)) = 1 := by rw [← qt_mul, inv_mul_cancel, qt_one]
  unfold tr
  calc qt (U (x, i)) * (p * q) * qt (U (x, i))⁻¹ = qt (U (x, i)) * p * 1 * q * qt (U (x, i))⁻¹ := by noncomm_ring
    _ = qt (U (x, i)) * p * (qt (U (x, i))⁻¹ * qt (U (x, i))) * q * qt (U (x, i))⁻¹ := by rw [h]
    _ = _ := by noncomm_ring
omit [∀ i, NeZero (L i)] in
theorem tr_star (U : Field L) (x : Box L) (i : Fin 4) (q : ℍ[ℝ]) : tr U x i (star q) = star (tr U x i q) := by
  unfold tr; rw [star_mul, star_mul, qt_inv, star_star, mul_assoc]
omit [∀ i, NeZero (L i)] in
theorem tr_one (U : Field L) (x : Box L) (i : Fin 4) : tr U x i 1 = 1 := by
  unfold tr; rw [mul_one, ← qt_mul, mul_inv_cancel, qt_one]

end YMR110sd
#print axioms YMR110sd.comb_low
#print axioms YMR110sd.comb_shift
