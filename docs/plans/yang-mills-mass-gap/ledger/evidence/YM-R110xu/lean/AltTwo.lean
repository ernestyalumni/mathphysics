import Mathlib
import AltDiff
import AltGrid
import AltProduct
import AltNum
import AltFree
import Alternating

/-!
# YM-R110xu, part 1: the alternating sum for long boxes, from below and from above

Lemma 11 (YM-R110xa) compares two boxes of the lengths (3l, 6l) with one box (6l, 6l).  Here the lengths are (3ql, 6pl) and (6ql, 6pl).
`gridTwo P l` is the sum over the momenta `k₂ < 6P`, `m₃, m₄ < 2l`, not both even; `altGrid l P Q G` the alternating sum over
`k < 6Q` and the grid, `P = p l`, `Q = q l`.

* `free_upper`, `free_lower`: for `log w` the sum lies between `3.9 e^(-3πq)` and `99 p e^(-3πq)`.  From below: every line of the
  grid has the right sign, and one line, the lowest mode, is enough.  From above: `X ≥ e^(3π - 48/l)` for all lines gives the factor
  `e^(-3π(q-1))` against the sum of YM-R110xa, and a momentum of the finer grid is rounded towards 0;
* `corr_two`: the correction is at most `K / l`.  The momenta are a part of the grid of the length `p q l`;
* **`alternating_two`**: `3 e^(-3πq) ≤ -1/2 (alternating sum) ≤ 100 p e^(-3πq)` for all large `l`.
-/

set_option maxHeartbeats 1000000

open Finset Real

noncomputable section

namespace YMAlt

/-! ### The grid with two lengths -/

/-- The sum over `k₂ < 6P`, `m₃, m₄ < 2l`, not both even. -/
def gridTwo (P l : ℕ) (F : ℕ → ℕ → ℕ → ℝ) : ℝ :=
  ∑ k2 ∈ range (6 * P), ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l),
    if (Even m3 ∧ Even m4) then 0 else F k2 m3 m4

/-- The alternating sum over the grid of a function of the four momenta. -/
def altGrid (l P Q : ℕ) (G : ℝ → ℝ → ℝ → ℝ → ℝ) : ℝ :=
  gridTwo P l (fun k2 m3 m4 => ∑ k ∈ range (6 * Q),
    (-1 : ℝ) ^ k * G ((k : ℝ) * (π / (3 * Q))) (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l))

theorem pos_of_odd {m3 m4 : ℕ} (he : ¬(Even m3 ∧ Even m4)) : 0 < m3 ∨ 0 < m4 := by
  rcases Nat.eq_zero_or_pos m3 with h3 | h3
  · rcases Nat.eq_zero_or_pos m4 with h4 | h4
    · subst h3; subst h4; exact absurd ⟨⟨0, rfl⟩, ⟨0, rfl⟩⟩ he
    · exact Or.inr h4
  · exact Or.inl h3

theorem gridTwo_le {P l : ℕ} {F G : ℕ → ℕ → ℕ → ℝ}
    (h : ∀ k2 m3 m4, k2 < 6 * P → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) →
      F k2 m3 m4 ≤ G k2 m3 m4) :
    gridTwo P l F ≤ gridTwo P l G := by
  unfold gridTwo
  apply Finset.sum_le_sum; intro k2 hk2
  apply Finset.sum_le_sum; intro m3 hm3
  apply Finset.sum_le_sum; intro m4 hm4
  split_ifs with he
  · exact le_rfl
  · exact h k2 m3 m4 (Finset.mem_range.mp hk2) (Finset.mem_range.mp hm3)
      (Finset.mem_range.mp hm4) he

theorem gridTwo_congr {P l : ℕ} {F G : ℕ → ℕ → ℕ → ℝ}
    (h : ∀ k2 m3 m4, k2 < 6 * P → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) →
      F k2 m3 m4 = G k2 m3 m4) :
    gridTwo P l F = gridTwo P l G :=
  le_antisymm (gridTwo_le fun k2 m3 m4 h2 h3 h4 he => (h k2 m3 m4 h2 h3 h4 he).le)
    (gridTwo_le fun k2 m3 m4 h2 h3 h4 he => (h k2 m3 m4 h2 h3 h4 he).ge)

theorem abs_gridTwo_le {P l : ℕ} {F G : ℕ → ℕ → ℕ → ℝ}
    (h : ∀ k2 m3 m4, k2 < 6 * P → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) →
      |F k2 m3 m4| ≤ G k2 m3 m4) :
    |gridTwo P l F| ≤ gridTwo P l G := by
  unfold gridTwo
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  apply Finset.sum_le_sum; intro k2 hk2
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  apply Finset.sum_le_sum; intro m3 hm3
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  apply Finset.sum_le_sum; intro m4 hm4
  split_ifs with he
  · simp
  · exact h k2 m3 m4 (Finset.mem_range.mp hk2) (Finset.mem_range.mp hm3)
      (Finset.mem_range.mp hm4) he

theorem gridTwo_add (P l : ℕ) (F G : ℕ → ℕ → ℕ → ℝ) :
    gridTwo P l (fun a b c => F a b c + G a b c) = gridTwo P l F + gridTwo P l G := by
  unfold gridTwo
  simp only [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl; intro a _
  apply Finset.sum_congr rfl; intro b _
  apply Finset.sum_congr rfl; intro c _
  split_ifs <;> simp

theorem gridTwo_const_mul (P l : ℕ) (C : ℝ) (F : ℕ → ℕ → ℕ → ℝ) :
    gridTwo P l (fun a b c => C * F a b c) = C * gridTwo P l F := by
  unfold gridTwo
  simp only [Finset.mul_sum]
  apply Finset.sum_congr rfl; intro a _
  apply Finset.sum_congr rfl; intro b _
  apply Finset.sum_congr rfl; intro c _
  split_ifs <;> simp

theorem gridTwo_prod_le {P l : ℕ} (f1 f2 f3 : ℕ → ℝ) (h1 : ∀ k, 0 ≤ f1 k) (h2 : ∀ k, 0 ≤ f2 k)
    (h3 : ∀ k, 0 ≤ f3 k) :
    gridTwo P l (fun k2 m3 m4 => f1 k2 * f2 m3 * f3 m4)
      ≤ (∑ k ∈ range (6 * P), f1 k) * (∑ m ∈ range (2 * l), f2 m)
        * (∑ m ∈ range (2 * l), f3 m) := by
  rw [← triple_sum_eq]
  unfold gridTwo
  apply Finset.sum_le_sum; intro k2 _
  apply Finset.sum_le_sum; intro m3 _
  apply Finset.sum_le_sum; intro m4 _
  split_ifs
  · exact mul_nonneg (mul_nonneg (h1 _) (h2 _)) (h3 _)
  · exact le_rfl

theorem gridTwo_nonneg {P l : ℕ} {F : ℕ → ℕ → ℕ → ℝ}
    (h : ∀ k2 m3 m4, k2 < 6 * P → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) →
      0 ≤ F k2 m3 m4) : 0 ≤ gridTwo P l F := by
  unfold gridTwo
  refine Finset.sum_nonneg fun k2 hk2 => Finset.sum_nonneg fun m3 hm3 => Finset.sum_nonneg fun m4 hm4 => ?_
  split_ifs with he
  · exact le_rfl
  · exact h k2 m3 m4 (Finset.mem_range.mp hk2) (Finset.mem_range.mp hm3) (Finset.mem_range.mp hm4) he

/-- If all terms have the same sign, the term of the point (0, 1, 0) is a lower bound. -/
theorem gridTwo_single {P l : ℕ} {F : ℕ → ℕ → ℕ → ℝ} (hP : 0 < P) (hl : 0 < l)
    (h : ∀ k2 m3 m4, k2 < 6 * P → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) →
      0 ≤ F k2 m3 m4) : F 0 1 0 ≤ gridTwo P l F := by
  have t : ∀ k2 m3 m4, k2 ∈ range (6 * P) → m3 ∈ range (2 * l) → m4 ∈ range (2 * l) →
      0 ≤ (if (Even m3 ∧ Even m4) then 0 else F k2 m3 m4) := by
    intro k2 m3 m4 h2 h3 h4
    split_ifs with he
    · exact le_rfl
    · exact h k2 m3 m4 (Finset.mem_range.mp h2) (Finset.mem_range.mp h3) (Finset.mem_range.mp h4) he
  have r2 : 0 ∈ range (6 * P) := Finset.mem_range.mpr (by omega)
  have r3 : 1 ∈ range (2 * l) := Finset.mem_range.mpr (by omega)
  have r4 : 0 ∈ range (2 * l) := Finset.mem_range.mpr (by omega)
  have e : F 0 1 0 = (if (Even 1 ∧ Even 0) then 0 else F 0 1 0) := (if_neg (by decide)).symm
  have s1 : (if (Even 1 ∧ Even 0) then 0 else F 0 1 0)
      ≤ ∑ m4 ∈ range (2 * l), (if (Even 1 ∧ Even m4) then 0 else F 0 1 m4) :=
    Finset.single_le_sum (f := fun m4 => if (Even 1 ∧ Even m4) then 0 else F 0 1 m4)
      (fun m4 h4 => t 0 1 m4 r2 r3 h4) r4
  have s2 : ∑ m4 ∈ range (2 * l), (if (Even 1 ∧ Even m4) then 0 else F 0 1 m4)
      ≤ ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l), (if (Even m3 ∧ Even m4) then 0 else F 0 m3 m4) :=
    Finset.single_le_sum (f := fun m3 => ∑ m4 ∈ range (2 * l), (if (Even m3 ∧ Even m4) then 0 else F 0 m3 m4))
      (fun m3 h3 => Finset.sum_nonneg fun m4 h4 => t 0 m3 m4 r2 h3 h4) r3
  have s3 : ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l), (if (Even m3 ∧ Even m4) then 0 else F 0 m3 m4)
      ≤ gridTwo P l F :=
    Finset.single_le_sum (f := fun k2 => ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l),
        (if (Even m3 ∧ Even m4) then 0 else F k2 m3 m4))
      (fun k2 h2 => Finset.sum_nonneg fun m3 h3 => Finset.sum_nonneg fun m4 h4 => t k2 m3 m4 h2 h3 h4) r2
  rw [e]
  exact s1.trans (s2.trans s3)

/-- Every index `j < n` is `k / p` for `p` indices `k < n p`. -/
theorem sum_div (p n : ℕ) (hp : 0 < p) (f : ℕ → ℝ) :
    ∑ k ∈ range (n * p), f (k / p) = p * ∑ j ∈ range n, f j := by
  induction n with
  | zero => simp
  | succ n ih =>
    have e : (n + 1) * p = n * p + p := by ring
    have h : ∀ x ∈ range p, f ((n * p + x) / p) = f n := by
      intro x hx
      have hx' := Finset.mem_range.mp hx
      have e2 : (n * p + x) / p = n := by
        rw [Nat.add_comm, Nat.add_mul_div_right _ _ hp, Nat.div_eq_of_lt hx', Nat.zero_add]
      rw [e2]
    rw [e, Finset.sum_range_add, ih, Finset.sum_range_succ, mul_add, Finset.sum_congr rfl h,
      Finset.sum_const, Finset.card_range, nsmul_eq_mul]

theorem gridTwo_div {p l P : ℕ} (hP : P = p * l) (hp : 0 < p) (F : ℕ → ℕ → ℕ → ℝ) :
    gridTwo P l (fun k2 m3 m4 => F (k2 / p) m3 m4) = p * gridSum l F := by
  have e : 6 * P = 6 * l * p := by rw [hP]; ring
  unfold gridTwo gridSum
  rw [e]
  exact sum_div p (6 * l) hp fun j => ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l),
    if (Even m3 ∧ Even m4) then 0 else F j m3 m4

theorem gridTwo_refl (P l : ℕ) (F : ℕ → ℕ → ℕ → ℝ) :
    gridTwo P l (fun k2 m3 m4 => F (6 * P - 1 - k2) m3 m4) = gridTwo P l F := by
  unfold gridTwo
  exact Finset.sum_range_reflect (fun j => ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l),
    if (Even m3 ∧ Even m4) then 0 else F j m3 m4) (6 * P)

/-! ### The symbol at the points of the grid -/

theorem W3_low {l m3 m4 : ℕ} (hl : 0 < l) (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) (a : ℝ) :
    (π / (3 * (l : ℝ))) ^ 2 ≤ W3 a (π * m3 / l) (π * m4 / l) := by
  have h := W3_grid_low (k2 := 0) hl hm3 hm4 hm
  have e : cos (π * ((0 : ℕ) : ℝ) / (3 * (l : ℝ))) = 1 := by simp
  unfold W3 at h ⊢
  rw [e] at h
  linarith [cos_le_one a]

theorem W3_pos {l m3 m4 : ℕ} (hl : 0 < l) (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) (a : ℝ) :
    0 < W3 a (π * m3 / l) (π * m4 / l) := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  exact lt_of_lt_of_le (by positivity) (W3_low hl hm3 hm4 hm a)

theorem X_gt_one {l m3 m4 : ℕ} (hl : 0 < l) (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) (a : ℝ) :
    1 < Uof (W3 a (π * m3 / l) (π * m4 / l)) ^ (3 * l) :=
  one_lt_pow₀ (Uof_gt_one (W3_pos hl hm3 hm4 hm a)) (by omega)

theorem altGrid_congr {l P Q : ℕ} (hl : 0 < l) {G G' : ℝ → ℝ → ℝ → ℝ → ℝ}
    (h : ∀ t a b c, 0 < W3 a b c → G t a b c = G' t a b c) : altGrid l P Q G = altGrid l P Q G' := by
  unfold altGrid
  refine gridTwo_congr fun k2 m3 m4 _ hm3 hm4 he => Finset.sum_congr rfl fun k _ => ?_
  rw [h _ _ _ _ (W3_pos hl hm3 hm4 (pos_of_odd he) _)]

theorem Uof_mono {W W' : ℝ} (h0 : 0 ≤ W) (h : W ≤ W') : Uof W ≤ Uof W' := by
  have h1 : √(W + W ^ 2 / 4) ≤ √(W' + W' ^ 2 / 4) :=
    Real.sqrt_le_sqrt (by linarith [pow_le_pow_left₀ h0 h 2])
  unfold Uof
  linarith

/-- The cosine at a momentum that is not 0 is at most the cosine at the smallest one. -/
theorem cos_grid {l m : ℕ} (hm0 : 0 < m) (hm : m < 2 * l) : cos (π * m / l) ≤ cos (π / l) := by
  have hl : 0 < l := by omega
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hl0 : (l : ℝ) ≠ 0 := hlr.ne'
  have key : ∀ j : ℕ, 0 < j → j ≤ l → cos (π * j / l) ≤ cos (π / l) := by
    intro j hj hjl
    have h1 : (1 : ℝ) ≤ j := by exact_mod_cast hj
    have h2 : (j : ℝ) ≤ l := by exact_mod_cast hjl
    refine cos_le_cos_of_nonneg_of_le_pi (by positivity) ?_ ?_
    · rw [div_le_iff₀ hlr]; exact mul_le_mul_of_nonneg_left h2 pi_pos.le
    · exact div_le_div_of_nonneg_right (le_mul_of_one_le_right pi_pos.le h1) hlr.le
  rcases le_or_gt m l with h | h
  · exact key m hm0 h
  · have h1 := key (2 * l - m) (by omega) (by omega)
    have e : π * ((2 * l - m : ℕ) : ℝ) / l = 2 * π - π * m / l := by
      rw [Nat.cast_sub hm.le]; push_cast; fs_ring
    rw [e, cos_two_pi_sub] at h1
    exact h1

theorem W3_ge {l m3 m4 : ℕ} (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) (a : ℝ) :
    2 - 2 * cos (π / l) ≤ W3 a (π * m3 / l) (π * m4 / l) := by
  unfold W3
  rcases hm with h | h
  · linarith [cos_grid h hm3, cos_le_one a, cos_le_one (π * m4 / l)]
  · linarith [cos_grid h hm4, cos_le_one a, cos_le_one (π * m3 / l)]

/-- `(1 + sin(π/2l))^(6l)` is almost `e^(3π)`. -/
theorem X_base {l : ℕ} (hl : 0 < l) : Real.exp (3 * π - 48 / l) ≤ (1 + sin (π / (2 * l))) ^ (6 * l) := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hl0 : (l : ℝ) ≠ 0 := hlr.ne'
  have hl1 : (1 : ℝ) ≤ l := by exact_mod_cast hl
  have hπ := pi_pos
  have hπ4 := pi_le_four
  obtain ⟨x, hx⟩ : ∃ x : ℝ, x = π / (2 * l) := ⟨_, rfl⟩
  have hx0 : 0 < x := by rw [hx]; positivity
  have hx2 : x ≤ 2 := by
    rw [hx, div_le_iff₀ (by positivity)]; linarith
  have hN : 6 * (l : ℝ) * x = 3 * π := by rw [hx]; fs_ring
  have hxl : 3 * π * (2 * x) ≤ 48 / l := by
    have e : 3 * π * (2 * x) = 3 * π ^ 2 / l := by rw [hx]; fs_ring
    rw [e]
    exact div_le_div_of_nonneg_right (by nlinarith) hlr.le
  rw [← hx]
  have s1 : x - x ^ 3 / 6 ≤ sin x := (Real.sin_gt_sub_cube hx0).le
  have s2 : sin x ≤ x := Real.sin_le hx0.le
  have s0 : 0 ≤ sin x := by
    have h1 : x ^ 2 ≤ 4 := by nlinarith
    have h2 : 0 ≤ x * (4 - x ^ 2) := mul_nonneg hx0.le (by linarith)
    have h3 : x * (4 - x ^ 2) = 4 * x - x ^ 3 := by ring
    linarith
  refine le_trans ?_ (pow_ge_exp s0 (6 * l))
  apply Real.exp_le_exp.mpr
  have h1 : x * (1 - 2 * x) ≤ sin x / (1 + sin x) := by
    rw [le_div_iff₀ (by linarith)]
    rcases le_total (1 - 2 * x) 0 with h | h
    · have h4 : 0 ≤ x * ((2 * x - 1) * (1 + sin x)) :=
        mul_nonneg hx0.le (mul_nonneg (by linarith) (by linarith))
      have h5 : x * (1 - 2 * x) * (1 + sin x) = -(x * ((2 * x - 1) * (1 + sin x))) := by ring
      linarith
    · have h4 : 0 ≤ x * (1 - 2 * x) * (x - sin x) := mul_nonneg (mul_nonneg hx0.le h) (by linarith)
      have h5 : x * (1 - 2 * x) * (1 + sin x)
          = x - x ^ 2 - 2 * x ^ 3 - x * (1 - 2 * x) * (x - sin x) := by ring
      have h6 : 0 ≤ x ^ 2 := by positivity
      have h7 : 0 ≤ x ^ 3 := by positivity
      linarith
  have h2 : ((6 * l : ℕ) : ℝ) * (x * (1 - 2 * x)) = 3 * π - 3 * π * (2 * x) := by
    have e : ((6 * l : ℕ) : ℝ) = 6 * (l : ℝ) := by push_cast; rfl
    calc ((6 * l : ℕ) : ℝ) * (x * (1 - 2 * x)) = 6 * (l : ℝ) * x * (1 - 2 * x) := by rw [e]; ring
      _ = 3 * π * (1 - 2 * x) := by rw [hN]
      _ = 3 * π - 3 * π * (2 * x) := by ring
  have h3 := mul_le_mul_of_nonneg_left h1 (Nat.cast_nonneg (6 * l) : (0 : ℝ) ≤ ((6 * l : ℕ) : ℝ))
  linarith

/-- **All lines of the grid**: `X ≥ e^(3π - 48/l)`. -/
theorem X_ge {l m3 m4 : ℕ} (hl : 0 < l) (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) (a : ℝ) :
    Real.exp (3 * π - 48 / l) ≤ Uof (W3 a (π * m3 / l) (π * m4 / l)) ^ (3 * l) := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hl1 : (1 : ℝ) ≤ l := by exact_mod_cast hl
  have hπ := pi_pos
  have e : 2 - 2 * cos (π / l) = (2 * sin (π / (2 * l))) ^ 2 := by
    rw [two_sub_two_cos]
    have e1 : π / (l : ℝ) / 2 = π / (2 * l) := by rw [div_div, mul_comm]
    rw [e1]
  have hs : 0 ≤ sin (π / (2 * (l : ℝ))) := by
    refine sin_nonneg_of_nonneg_of_le_pi (by positivity) ?_
    exact div_le_self hπ.le (by linarith)
  have h0 : 0 ≤ 2 - 2 * cos (π / (l : ℝ)) := by linarith [cos_le_one (π / (l : ℝ))]
  have h1 : (1 + sin (π / (2 * l))) ^ 2 ≤ Uof (W3 a (π * m3 / l) (π * m4 / l)) := by
    have h2 := Uof_ge h0
    have h3 : √(2 - 2 * cos (π / (l : ℝ))) / 2 = sin (π / (2 * l)) := by
      rw [e, Real.sqrt_sq (by linarith)]; ring
    rw [h3] at h2
    exact h2.trans (Uof_mono h0 (W3_ge hm3 hm4 hm a))
  refine (X_base hl).trans ?_
  calc (1 + sin (π / (2 * (l : ℝ)))) ^ (6 * l) = ((1 + sin (π / (2 * l))) ^ 2) ^ (3 * l) := by
        rw [← pow_mul]; congr 1; ring
    _ ≤ Uof (W3 a (π * m3 / l) (π * m4 / l)) ^ (3 * l) := pow_le_pow_left₀ (by positivity) h1 _

/-! ### Numbers -/

theorem exp_three_pi : Real.exp (3 * π) ≤ 12400 := by
  have h1 : Real.exp (3 * π) ≤ Real.exp (((9 : ℕ) : ℝ) * 1 + 0.4248) :=
    Real.exp_le_exp.mpr (by push_cast; linarith [pi_lt_d6])
  have h2 : Real.exp (((9 : ℕ) : ℝ) * 1 + 0.4248) = Real.exp 1 ^ 9 * Real.exp 0.4248 := by
    rw [Real.exp_add, Real.exp_nat_mul]
  have h3 : Real.exp 1 ^ 9 ≤ 2.7182818286 ^ 9 := pow_le_pow_left₀ (Real.exp_pos 1).le Real.exp_one_lt_d9.le 9
  have h4 : Real.exp 0.4248 ≤ 1.5295 := by
    have h := Real.exp_bound' (x := 0.4248) (by norm_num) (by norm_num) (n := 5) (by norm_num)
    refine h.trans ?_
    norm_num [Finset.sum_range_succ, Nat.factorial]
  have h5 : (2.7182818286 : ℝ) ^ 9 ≤ 8104 := by norm_num
  have h6 : Real.exp 1 ^ 9 * Real.exp 0.4248 ≤ 8104 * 1.5295 :=
    mul_le_mul (h3.trans h5) h4 (Real.exp_pos _).le (by norm_num)
  have h7 : (8104 : ℝ) * 1.5295 ≤ 12400 := by norm_num
  rw [h2] at h1
  linarith

theorem exp_048 : Real.exp 0.048 ≤ 1.0505 := by
  have h := Real.exp_bound' (x := 0.048) (by norm_num) (by norm_num) (n := 3) (by norm_num)
  refine h.trans ?_
  norm_num [Finset.sum_range_succ, Nat.factorial]

/-- The factor that a longer box gives. -/
theorem Y_factor {l q : ℕ} (hl : 0 < l) (hlq : 1000 * q ≤ l) {Y : ℝ} (hY : Y = Real.exp (3 * π - 48 / l)) :
    Y / Y ^ q ≤ 13030 * Real.exp (-(3 * π * q)) := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hlq' : (1000 : ℝ) * q ≤ l := by exact_mod_cast hlq
  have e1 : Y / Y ^ q = Real.exp (3 * π - 48 / l - q * (3 * π - 48 / l)) := by
    rw [hY, Real.exp_sub _ ((q : ℝ) * (3 * π - 48 / l)), Real.exp_nat_mul]
  have a1 : 48 / (l : ℝ) * q ≤ 0.048 := by
    rw [div_mul_eq_mul_div, div_le_iff₀ hlr]; linarith
  have a2 : 0 ≤ 48 / (l : ℝ) := by positivity
  have e2 : 3 * π - 48 / l - q * (3 * π - 48 / l) = -(3 * π * q) + 3 * π + (48 / (l : ℝ) * q - 48 / l) := by ring
  have e3 : Real.exp (3 * π - 48 / l - q * (3 * π - 48 / l)) ≤ Real.exp (-(3 * π * q) + 3 * π + 0.048) := by
    rw [e2]; exact Real.exp_le_exp.mpr (by linarith)
  rw [e1]
  refine e3.trans ?_
  rw [Real.exp_add, Real.exp_add]
  have b3 : Real.exp (3 * π) * Real.exp 0.048 ≤ 12400 * 1.0505 :=
    mul_le_mul exp_three_pi exp_048 (Real.exp_pos _).le (by norm_num)
  have b5 : Real.exp (3 * π) * Real.exp 0.048 ≤ 13030 := b3.trans (by norm_num)
  have b4 := mul_le_mul_of_nonneg_left b5 (Real.exp_pos (-(3 * π * q))).le
  linarith

/-! ### One line of the grid -/

/-- One line for the length `Q = q l`, in terms of `X = U^(3l)`. -/
theorem line_two {q l Q : ℕ} (hQ : Q = q * l) (hq : 0 < q) (hl : 0 < l) (a b c : ℝ) (hW : 0 < W3 a b c) :
    -(∑ k ∈ range (6 * Q), (-1 : ℝ) ^ k * Real.log (wr ((k : ℝ) * (π / (3 * Q))) a b c))
      = 2 * Real.log ((Uof (W3 a b c) ^ (3 * l)) ^ q + 1)
        - 2 * Real.log ((Uof (W3 a b c) ^ (3 * l)) ^ q - 1) := by
  subst hQ
  have h := free_line (Nat.mul_pos hq hl) a b c hW
  have e : Uof (W3 a b c) ^ (3 * (q * l)) = (Uof (W3 a b c) ^ (3 * l)) ^ q := by
    rw [← pow_mul]; congr 1; ring
  rw [e] at h
  rw [h]; ring

theorem log_ratio_ge {X : ℝ} (hX : 1 < X) :
    4 / (X + 1) ≤ 2 * Real.log (X + 1) - 2 * Real.log (X - 1) := by
  have h1 : 0 < X - 1 := by linarith
  have h2 : 0 < X + 1 := by linarith
  have h20 : X + 1 ≠ 0 := h2.ne'
  have h3 := Real.log_le_sub_one_of_pos (div_pos h1 h2)
  rw [Real.log_div h1.ne' h2.ne'] at h3
  have e : (X - 1) / (X + 1) - 1 = -(2 / (X + 1)) := by fs_ring
  rw [e] at h3
  have e2 : 4 / (X + 1) = 2 * (2 / (X + 1)) := by ring
  rw [e2]; linarith

/-- The factor of a longer box, for one line. -/
theorem pow_term_le {X Y : ℝ} (hX : 1 < X) (hY : 0 < Y) (hYX : Y ≤ X) {q : ℕ} (hq : 0 < q) :
    4 / (X ^ q - 1) ≤ Y / Y ^ q * (4 / (X - 1)) := by
  obtain ⟨n, rfl⟩ : ∃ n, q = n + 1 := ⟨q - 1, by omega⟩
  have h1 : 0 < X - 1 := by linarith
  have h2 : 1 ≤ X ^ n := one_le_pow₀ hX.le
  have h3 : Y ^ n ≤ X ^ n := pow_le_pow_left₀ hY.le hYX n
  have h4 : 0 < Y ^ n := pow_pos hY n
  have h5 : Y ^ n * (X - 1) ≤ X ^ (n + 1) - 1 := by
    have h6 : Y ^ n * (X - 1) ≤ X ^ n * (X - 1) := mul_le_mul_of_nonneg_right h3 h1.le
    have h7 : X ^ n * (X - 1) = X ^ (n + 1) - X ^ n := by rw [pow_succ]; ring
    linarith
  have e : Y / Y ^ (n + 1) = 1 / Y ^ n := by
    rw [pow_succ, div_eq_div_iff (mul_pos h4 hY).ne' h4.ne']; ring
  rw [e, div_mul_div_comm, one_mul]
  exact div_le_div_of_nonneg_left (by norm_num) (mul_pos h4 h1) h5

/-! ### The sum of `4/(X - 1)` over the grid -/

/-- `4/(X - 1)` for the first momentum `a`. -/
def Tm (l : ℕ) (a : ℝ) (m3 m4 : ℕ) : ℝ := 4 / (Uof (W3 a (π * m3 / l) (π * m4 / l)) ^ (3 * l) - 1)

theorem Tm_nonneg {l m3 m4 : ℕ} (hl : 0 < l) (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) (a : ℝ) :
    0 ≤ Tm l a m3 m4 :=
  div_nonneg (by norm_num) (by linarith [X_gt_one hl hm3 hm4 hm a])

theorem Tm_mono {l m3 m4 : ℕ} (hl : 0 < l) (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) {a a' : ℝ}
    (h : cos a ≤ cos a') : Tm l a m3 m4 ≤ Tm l a' m3 m4 := by
  have h0 := W3_pos hl hm3 hm4 hm a'
  have h1 := X_gt_one hl hm3 hm4 hm a'
  have h2 : W3 a' (π * m3 / l) (π * m4 / l) ≤ W3 a (π * m3 / l) (π * m4 / l) := by unfold W3; linarith
  have h3 : Uof (W3 a' (π * m3 / l) (π * m4 / l)) ^ (3 * l) ≤ Uof (W3 a (π * m3 / l) (π * m4 / l)) ^ (3 * l) :=
    pow_le_pow_left₀ (by linarith [Uof_gt_one h0]) (Uof_mono h0.le h2) _
  unfold Tm
  exact div_le_div_of_nonneg_left (by norm_num) (by linarith) (by linarith)

/-- The bound of `free_point` (YM-R110xa) for `4/(X - 1)`. -/
theorem Tm_point {l k2 m3 m4 : ℕ} (hl : 0 < l) (hk2 : k2 < 6 * l) (hm3 : m3 < 2 * l)
    (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) (hQ : 2 ≤ (1 + 1 / 20000 : ℝ) ^ (6 * l)) :
    Tm l (π * k2 / (3 * l)) m3 m4
      ≤ 4.001 * Phi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4)
        + 8 / (1 + 1 / 20000 : ℝ) ^ (6 * l) := by
  have hPhi : 0 ≤ Phi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4) :=
    (Real.exp_pos _).le
  have hQ0 : (0 : ℝ) ≤ 8 / (1 + 1 / 20000 : ℝ) ^ (6 * l) := by positivity
  have hfold : 0 < fold (2 * l) m3 ∨ 0 < fold (2 * l) m4 := by
    rcases hm with h | h
    · left
      exact Nat.pos_of_ne_zero (fun h0 => by have := fold_eq_zero hm3 h0; omega)
    · right
      exact Nat.pos_of_ne_zero (fun h0 => by have := fold_eq_zero hm4 h0; omega)
  unfold Tm
  rcases point_bound hl hk2 hm3 hm4 with h | h
  · have hxi := xi_ge_one (n1 := fold (6 * l) k2) hfold
    have hE : (4001 : ℝ) ≤ Real.exp (2.999 * π * xi (fold (6 * l) k2) (fold (2 * l) m3)
        (fold (2 * l) m4)) := by
      refine exp_ge_4001.trans (Real.exp_le_exp.mpr ?_)
      have := mul_le_mul_of_nonneg_left hxi (by positivity : (0 : ℝ) ≤ 2.999 * π)
      linarith
    have h3 := term_near hE h
    have e : (Real.exp (2.999 * π * xi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4)))⁻¹
        = Phi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4) := by
      unfold Phi; rw [Real.exp_neg]
    rw [e] at h3
    linarith
  · have h3 := term_far hQ h
    linarith

theorem Tm_sum {l : ℕ} (hl : 0 < l) (hQ : 2 ≤ (1 + 1 / 20000 : ℝ) ^ (6 * l))
    (hfar : 24 * (l : ℝ) ^ 3 * (8 / (1 + 1 / 20000 : ℝ) ^ (6 * l)) ≤ 0.0002) :
    gridSum l (fun k2 m3 m4 => Tm l (π * k2 / (3 * l)) m3 m4) ≤ 0.00377 := by
  have hQ0 : (0 : ℝ) ≤ 8 / (1 + 1 / 20000 : ℝ) ^ (6 * l) := by positivity
  have step : gridSum l (fun k2 m3 m4 => Tm l (π * k2 / (3 * l)) m3 m4)
      ≤ gridSum l (fun k2 m3 m4 =>
          4.001 * Phi (fold (6 * l) k2) (fold (2 * l) m3) (fold (2 * l) m4)
            + 8 / (1 + 1 / 20000 : ℝ) ^ (6 * l)) := by
    apply gridSum_le
    intro k2 m3 m4 hk2 hm3 hm4 he
    exact Tm_point hl hk2 hm3 hm4 (pos_of_odd he) hQ
  refine step.trans ?_
  rw [gridSum_add, gridSum_const_mul]
  have h1 := G_bound l
  have h2 := gridSum_const_le l hQ0
  nlinarith [h1, h2, hfar]

/-! ### Rounding a momentum of the finer grid towards 0 -/

theorem cos_round {l p P : ℕ} (hP : P = p * l) (hl : 0 < l) (hp : 0 < p) {j k : ℕ} (h1 : j * p ≤ k)
    (h2 : k ≤ 3 * P) : cos (π * k / (3 * P)) ≤ cos (π * j / (3 * l)) := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hpr : (0 : ℝ) < p := by exact_mod_cast hp
  have hPr : (P : ℝ) = p * l := by rw [hP, Nat.cast_mul]
  have hP0 : (0 : ℝ) < P := by rw [hPr]; positivity
  have h1r : (j : ℝ) * p ≤ k := by exact_mod_cast h1
  have h2r : (k : ℝ) ≤ 3 * P := by exact_mod_cast h2
  refine cos_le_cos_of_nonneg_of_le_pi (by positivity) ?_ ?_
  · rw [div_le_iff₀ (by positivity)]
    exact mul_le_mul_of_nonneg_left h2r pi_pos.le
  · rw [div_le_div_iff₀ (by positivity) (by positivity), hPr]
    have h3 := mul_le_mul_of_nonneg_left h1r (by positivity : (0 : ℝ) ≤ π * (3 * l))
    calc π * (j : ℝ) * (3 * (p * l)) = π * (3 * l) * (j * p) := by ring
      _ ≤ π * (3 * l) * k := h3
      _ = π * k * (3 * l) := by ring

theorem cos_back {P k : ℕ} (hP : 0 < P) (hk : k ≤ 6 * P) :
    cos (π * k / (3 * P)) = cos (π * ((6 * P - k : ℕ) : ℝ) / (3 * P)) := by
  have hP0 : (P : ℝ) ≠ 0 := by exact_mod_cast hP.ne'
  have e : π * ((6 * P - k : ℕ) : ℝ) / (3 * P) = 2 * π - π * k / (3 * P) := by
    rw [Nat.cast_sub hk]; push_cast; fs_ring
  rw [e, cos_two_pi_sub]

theorem Tm_round {l p P k2 m3 m4 : ℕ} (hP : P = p * l) (hl : 0 < l) (hp : 0 < p) (hk2 : k2 < 6 * P)
    (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l) (hm : 0 < m3 ∨ 0 < m4) :
    Tm l (π * k2 / (3 * P)) m3 m4
      ≤ Tm l (π * ((k2 / p : ℕ) : ℝ) / (3 * l)) m3 m4
        + Tm l (π * (((6 * P - 1 - k2) / p : ℕ) : ℝ) / (3 * l)) m3 m4 := by
  have n1 := Tm_nonneg hl hm3 hm4 hm (π * ((k2 / p : ℕ) : ℝ) / (3 * l))
  have n2 := Tm_nonneg hl hm3 hm4 hm (π * (((6 * P - 1 - k2) / p : ℕ) : ℝ) / (3 * l))
  have hP0 : 0 < P := by rw [hP]; exact Nat.mul_pos hp hl
  rcases le_or_gt k2 (3 * P) with h | h
  · have h1 := Tm_mono hl hm3 hm4 hm (cos_round hP hl hp (Nat.div_mul_le_self k2 p) h)
    linarith
  · have h2 : (6 * P - 1 - k2) / p * p ≤ 6 * P - k2 := (Nat.div_mul_le_self _ p).trans (by omega)
    have h3 := cos_round hP hl hp h2 (by omega)
    rw [← cos_back hP0 hk2.le] at h3
    have h1 := Tm_mono hl hm3 hm4 hm h3
    linarith

theorem Tm_sum_two {l p P : ℕ} (hP : P = p * l) (hl : 0 < l) (hp : 0 < p)
    (hQ : 2 ≤ (1 + 1 / 20000 : ℝ) ^ (6 * l))
    (hfar : 24 * (l : ℝ) ^ 3 * (8 / (1 + 1 / 20000 : ℝ) ^ (6 * l)) ≤ 0.0002) :
    gridTwo P l (fun k2 m3 m4 => Tm l (π * k2 / (3 * P)) m3 m4) ≤ 0.00754 * p := by
  have h1 : gridTwo P l (fun k2 m3 m4 => Tm l (π * k2 / (3 * P)) m3 m4)
      ≤ gridTwo P l (fun k2 m3 m4 => Tm l (π * ((k2 / p : ℕ) : ℝ) / (3 * l)) m3 m4)
        + gridTwo P l (fun k2 m3 m4 => Tm l (π * (((6 * P - 1 - k2) / p : ℕ) : ℝ) / (3 * l)) m3 m4) := by
    rw [← gridTwo_add]
    exact gridTwo_le fun k2 m3 m4 hk2 hm3 hm4 he => Tm_round hP hl hp hk2 hm3 hm4 (pos_of_odd he)
  have h2 : gridTwo P l (fun k2 m3 m4 => Tm l (π * ((k2 / p : ℕ) : ℝ) / (3 * l)) m3 m4)
      = p * gridSum l (fun k2 m3 m4 => Tm l (π * k2 / (3 * l)) m3 m4) :=
    gridTwo_div hP hp (fun k2 m3 m4 => Tm l (π * k2 / (3 * l)) m3 m4)
  have h3 : gridTwo P l (fun k2 m3 m4 => Tm l (π * (((6 * P - 1 - k2) / p : ℕ) : ℝ) / (3 * l)) m3 m4)
      = gridTwo P l (fun k2 m3 m4 => Tm l (π * ((k2 / p : ℕ) : ℝ) / (3 * l)) m3 m4) :=
    gridTwo_refl P l (fun k2 m3 m4 => Tm l (π * ((k2 / p : ℕ) : ℝ) / (3 * l)) m3 m4)
  have h4 := mul_le_mul_of_nonneg_left (Tm_sum hl hQ hfar) (Nat.cast_nonneg p : (0 : ℝ) ≤ (p : ℝ))
  rw [h3, h2] at h1
  linarith

/-! ### The free part -/

/-- **The free part from above.** -/
theorem free_upper {l p q P Q : ℕ} (hP : P = p * l) (hQ : Q = q * l) (hl : 0 < l) (hp : 0 < p) (hq : 0 < q)
    (hlq : 1000 * q ≤ l) (h2 : 2 ≤ (1 + 1 / 20000 : ℝ) ^ (6 * l))
    (hfar : 24 * (l : ℝ) ^ 3 * (8 / (1 + 1 / 20000 : ℝ) ^ (6 * l)) ≤ 0.0002) :
    -gridTwo P l (fun k2 m3 m4 => ∑ k ∈ range (6 * Q), (-1 : ℝ) ^ k
        * Real.log (wr ((k : ℝ) * (π / (3 * Q))) (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)))
      ≤ 99 * p * Real.exp (-(3 * π * q)) := by
  obtain ⟨Y, hY⟩ : ∃ Y : ℝ, Y = Real.exp (3 * π - 48 / l) := ⟨_, rfl⟩
  have hY0 : 0 < Y := by rw [hY]; exact Real.exp_pos _
  have hYq := Y_factor (q := q) hl hlq hY
  rw [← neg_one_mul, ← gridTwo_const_mul]
  have step : gridTwo P l (fun k2 m3 m4 => -1 * ∑ k ∈ range (6 * Q), (-1 : ℝ) ^ k
        * Real.log (wr ((k : ℝ) * (π / (3 * Q))) (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)))
      ≤ gridTwo P l (fun k2 m3 m4 => Y / Y ^ q * Tm l (π * k2 / (3 * P)) m3 m4) := by
    apply gridTwo_le
    intro k2 m3 m4 _ hm3 hm4 he
    have hm := pos_of_odd he
    have hX := X_gt_one hl hm3 hm4 hm (π * k2 / (3 * P))
    have hXY := X_ge hl hm3 hm4 hm (π * k2 / (3 * P))
    rw [← hY] at hXY
    rw [neg_one_mul, line_two hQ hq hl _ _ _ (W3_pos hl hm3 hm4 hm _)]
    exact (log_ratio_le (one_lt_pow₀ hX hq.ne')).trans (pow_term_le hX hY0 hXY hq)
  refine step.trans ?_
  rw [gridTwo_const_mul]
  have h5 := Tm_sum_two hP hl hp h2 hfar
  have h6 : 0 ≤ gridTwo P l (fun k2 m3 m4 => Tm l (π * k2 / (3 * P)) m3 m4) :=
    gridTwo_nonneg fun k2 m3 m4 _ hm3 hm4 he => Tm_nonneg hl hm3 hm4 (pos_of_odd he) _
  have h7 := mul_le_mul hYq h5 h6 (by positivity)
  refine h7.trans ?_
  have h8 : 0 ≤ (p : ℝ) * Real.exp (-(3 * π * q)) := by positivity
  linarith

/-- `U(t²) ≤ e^t`. -/
theorem Uof_le_exp {t : ℝ} (ht : 0 ≤ t) : Uof (t ^ 2) ≤ Real.exp t := by
  have h1 := Real.sum_le_exp_of_nonneg ht 4
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at h1
  norm_num at h1
  have h2 : √(t ^ 2 + (t ^ 2) ^ 2 / 4) ≤ t * (1 + t ^ 2 / 8) := by
    have h3 : t ^ 2 + (t ^ 2) ^ 2 / 4 ≤ (t * (1 + t ^ 2 / 8)) ^ 2 := by
      have e : (t * (1 + t ^ 2 / 8)) ^ 2 = t ^ 2 + (t ^ 2) ^ 2 / 4 + (t ^ 3) ^ 2 / 64 := by ring
      rw [e]; linarith [sq_nonneg (t ^ 3)]
    have h4 := Real.sqrt_le_sqrt h3
    rwa [Real.sqrt_sq (by positivity)] at h4
  have h5 : t * (1 + t ^ 2 / 8) = t + t ^ 3 / 8 := by ring
  have h6 : 0 ≤ t ^ 3 := by positivity
  unfold Uof
  linarith

/-- The lowest mode: `X ≤ e^(3π)`. -/
theorem X_top {l : ℕ} (hl : 0 < l) : Uof (2 - 2 * cos (π / l)) ^ (3 * l) ≤ Real.exp (3 * π) := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hl0 : (l : ℝ) ≠ 0 := hlr.ne'
  have hl1 : (1 : ℝ) ≤ l := by exact_mod_cast hl
  have hπ := pi_pos
  have h0 : 0 ≤ π / (l : ℝ) / 2 := by positivity
  have hle : π / (l : ℝ) ≤ π := div_le_self hπ.le hl1
  have hs : 0 ≤ sin (π / (l : ℝ) / 2) := sin_nonneg_of_nonneg_of_le_pi h0 (by linarith)
  have h1 := Uof_le_exp (t := 2 * sin (π / (l : ℝ) / 2)) (by linarith)
  have h2 : 2 * sin (π / (l : ℝ) / 2) ≤ π / l := by linarith [Real.sin_le h0]
  have h3 : Uof ((2 * sin (π / (l : ℝ) / 2)) ^ 2) ≤ Real.exp (π / l) := h1.trans (Real.exp_le_exp.mpr h2)
  have h4 : 0 ≤ Uof ((2 * sin (π / (l : ℝ) / 2)) ^ 2) := by unfold Uof; positivity
  rw [two_sub_two_cos]
  refine (pow_le_pow_left₀ h4 h3 _).trans (le_of_eq ?_)
  rw [← Real.exp_nat_mul]; congr 1; push_cast; fs_ring

/-- **The free part from below.** -/
theorem free_lower {l p q P Q : ℕ} (hP : P = p * l) (hQ : Q = q * l) (hl : 0 < l) (hp : 0 < p) (hq : 0 < q) :
    3.9 * Real.exp (-(3 * π * q))
      ≤ -gridTwo P l (fun k2 m3 m4 => ∑ k ∈ range (6 * Q), (-1 : ℝ) ^ k
        * Real.log (wr ((k : ℝ) * (π / (3 * Q))) (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l))) := by
  have hP0 : 0 < P := by rw [hP]; exact Nat.mul_pos hp hl
  have e0 : ∀ F : ℕ → ℕ → ℕ → ℝ, -gridTwo P l F = gridTwo P l (fun k2 m3 m4 => -1 * F k2 m3 m4) := fun F => by
    rw [gridTwo_const_mul, neg_one_mul]
  rw [e0]
  have pt : ∀ k2 m3 m4 : ℕ, m3 < 2 * l → m4 < 2 * l → (0 < m3 ∨ 0 < m4) →
      4 / ((Uof (W3 (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)) ^ (3 * l)) ^ q + 1)
        ≤ -1 * ∑ k ∈ range (6 * Q), (-1 : ℝ) ^ k
          * Real.log (wr ((k : ℝ) * (π / (3 * Q))) (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)) := by
    intro k2 m3 m4 hm3 hm4 hm
    rw [neg_one_mul, line_two hQ hq hl _ _ _ (W3_pos hl hm3 hm4 hm _)]
    exact log_ratio_ge (one_lt_pow₀ (X_gt_one hl hm3 hm4 hm _) hq.ne')
  have nn : ∀ k2 m3 m4 : ℕ, k2 < 6 * P → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) →
      0 ≤ -1 * ∑ k ∈ range (6 * Q), (-1 : ℝ) ^ k
          * Real.log (wr ((k : ℝ) * (π / (3 * Q))) (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)) := by
    intro k2 m3 m4 _ hm3 hm4 he
    refine le_trans ?_ (pt k2 m3 m4 hm3 hm4 (pos_of_odd he))
    have hX := X_gt_one hl hm3 hm4 (pos_of_odd he) (π * k2 / (3 * P))
    exact div_nonneg (by norm_num) (by linarith [pow_pos (lt_trans one_pos hX) q])
  have hsum := gridTwo_single (F := fun k2 m3 m4 => -1 * ∑ k ∈ range (6 * Q), (-1 : ℝ) ^ k
      * Real.log (wr ((k : ℝ) * (π / (3 * Q))) (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l))) hP0 hl nn
  refine le_trans ?_ hsum
  refine le_trans ?_ (pt 0 1 0 (by omega) (by omega) (Or.inl one_pos))
  have e : W3 (π * ((0 : ℕ) : ℝ) / (3 * P)) (π * ((1 : ℕ) : ℝ) / l) (π * ((0 : ℕ) : ℝ) / l) = 2 - 2 * cos (π / l) := by
    unfold W3; simp
  rw [e]
  have hw : 0 ≤ 2 - 2 * cos (π / (l : ℝ)) := by linarith [cos_le_one (π / (l : ℝ))]
  have hU : 0 ≤ Uof (2 - 2 * cos (π / (l : ℝ))) ^ (3 * l) := by
    refine pow_nonneg ?_ _
    unfold Uof
    linarith [Real.sqrt_nonneg (2 - 2 * cos (π / (l : ℝ)) + (2 - 2 * cos (π / (l : ℝ))) ^ 2 / 4)]
  have h5 : (Uof (2 - 2 * cos (π / (l : ℝ))) ^ (3 * l)) ^ q ≤ Real.exp (3 * π * q) := by
    refine (pow_le_pow_left₀ hU (X_top hl) q).trans (le_of_eq ?_)
    rw [← Real.exp_nat_mul]; congr 1; ring
  have h6 : 0 ≤ (Uof (2 - 2 * cos (π / (l : ℝ))) ^ (3 * l)) ^ q := pow_nonneg hU q
  have hq1 : (1 : ℝ) ≤ q := by exact_mod_cast hq
  have h7 : (4001 : ℝ) ≤ Real.exp (3 * π * q) := by
    refine exp_ge_4001.trans (Real.exp_le_exp.mpr ?_)
    have := mul_le_mul_of_nonneg_left hq1 (by positivity : (0 : ℝ) ≤ 3 * π)
    linarith [pi_pos]
  have h8 : 0 < Real.exp (3 * π * q) := Real.exp_pos _
  rw [Real.exp_neg, ← div_eq_mul_inv, div_le_div_iff₀ h8 (by linarith)]
  linarith

/-! ### The correction -/

theorem ff_anti {j j' : ℕ} (h : j ≤ j') : ff j' ≤ ff j := by
  have h1 : (j : ℝ) ≤ j' := by exact_mod_cast h
  unfold ff
  exact one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀ (by positivity) (by linarith) 2)

theorem uu_scale {a N k : ℕ} (ha : 0 < a) (hk : k < N) : uu (a * N) (a * k) ≤ uu N k := by
  obtain ⟨d, rfl⟩ : ∃ d, N = k + 1 + d := ⟨N - 1 - k, by omega⟩
  have h1 : k ≤ a * k := Nat.le_mul_of_pos_left k ha
  have h2 : d ≤ a * d := Nat.le_mul_of_pos_left d ha
  have e : a * (k + 1 + d) = a * k + a + a * d := by ring
  unfold uu
  refine add_le_add (ff_anti h1) (ff_anti ?_)
  rw [e]; omega

/-- The bound for one point, from the grid of the length `p q l`. -/
theorem point_two {l p q P Q : ℕ} (hP : P = p * l) (hQ : Q = q * l) (hl : 0 < l) (hp : 0 < p) (hq : 0 < q)
    {k k2 m3 m4 : ℕ} (hk : k < 6 * Q) (hk2 : k2 < 6 * P) (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l)
    (hm : 0 < m3 ∨ 0 < m4) :
    ((π / (3 * Q)) ^ 2 / wr ((k : ℝ) * (π / (3 * Q))) (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)) ^ 4
      ≤ 65536 * (uu (6 * Q) k * ((p : ℝ) ^ 8 * (uu (6 * P) k2 * uu (2 * l) m3 * uu (2 * l) m4))) := by
  subst hP hQ
  have hl0 : (l : ℝ) ≠ 0 := by exact_mod_cast hl.ne'
  have hp0 : (p : ℝ) ≠ 0 := by exact_mod_cast hp.ne'
  have hq0 : (q : ℝ) ≠ 0 := by exact_mod_cast hq.ne'
  have hpq : 0 < p * q := Nat.mul_pos hp hq
  have a1 : p * k < 6 * (p * q * l) := lt_of_lt_of_eq (mul_lt_mul_of_pos_left hk hp) (by ring)
  have a2 : q * k2 < 6 * (p * q * l) := lt_of_lt_of_eq (mul_lt_mul_of_pos_left hk2 hq) (by ring)
  have a3 : p * q * m3 < 2 * (p * q * l) := lt_of_lt_of_eq (mul_lt_mul_of_pos_left hm3 hpq) (by ring)
  have a4 : p * q * m4 < 2 * (p * q * l) := lt_of_lt_of_eq (mul_lt_mul_of_pos_left hm4 hpq) (by ring)
  have a5 : 0 < p * q * m3 ∨ 0 < p * q * m4 := hm.imp (Nat.mul_pos hpq) (Nat.mul_pos hpq)
  have h := grid_point_bound (Nat.mul_pos hpq hl) a1 a2 a3 a4 a5
  have e1 : ((p * k : ℕ) : ℝ) * (π / (3 * ((p * q * l : ℕ) : ℝ))) = (k : ℝ) * (π / (3 * ((q * l : ℕ) : ℝ))) := by
    push_cast; fs_ring
  have e2 : π * ((q * k2 : ℕ) : ℝ) / (3 * ((p * q * l : ℕ) : ℝ)) = π * k2 / (3 * ((p * l : ℕ) : ℝ)) := by
    push_cast; fs_ring
  have e3 : π * ((p * q * m3 : ℕ) : ℝ) / ((p * q * l : ℕ) : ℝ) = π * m3 / l := by push_cast; fs_ring
  have e4 : π * ((p * q * m4 : ℕ) : ℝ) / ((p * q * l : ℕ) : ℝ) = π * m4 / l := by push_cast; fs_ring
  have e5 : (π / (3 * ((q * l : ℕ) : ℝ))) ^ 2 = (p : ℝ) ^ 2 * (π / (3 * ((p * q * l : ℕ) : ℝ))) ^ 2 := by
    push_cast; fs_ring
  rw [e1, e2, e3, e4] at h
  have s1 : uu (6 * (p * q * l)) (p * k) ≤ uu (6 * (q * l)) k := by
    have h := uu_scale hp hk
    rwa [show p * (6 * (q * l)) = 6 * (p * q * l) by ring] at h
  have s2 : uu (6 * (p * q * l)) (q * k2) ≤ uu (6 * (p * l)) k2 := by
    have h := uu_scale hq hk2
    rwa [show q * (6 * (p * l)) = 6 * (p * q * l) by ring] at h
  have s3 : uu (2 * (p * q * l)) (p * q * m3) ≤ uu (2 * l) m3 := by
    have h := uu_scale hpq hm3
    rwa [show p * q * (2 * l) = 2 * (p * q * l) by ring] at h
  have s4 : uu (2 * (p * q * l)) (p * q * m4) ≤ uu (2 * l) m4 := by
    have h := uu_scale hpq hm4
    rwa [show p * q * (2 * l) = 2 * (p * q * l) by ring] at h
  have hprod : uu (6 * (p * q * l)) (p * k) * uu (6 * (p * q * l)) (q * k2) * uu (2 * (p * q * l)) (p * q * m3)
      * uu (2 * (p * q * l)) (p * q * m4) ≤ uu (6 * (q * l)) k * uu (6 * (p * l)) k2 * uu (2 * l) m3 * uu (2 * l) m4 :=
    mul_le_mul (mul_le_mul (mul_le_mul s1 s2 (uu_nonneg _ _) (uu_nonneg _ _)) s3 (uu_nonneg _ _)
      (mul_nonneg (uu_nonneg _ _) (uu_nonneg _ _))) s4 (uu_nonneg _ _)
      (mul_nonneg (mul_nonneg (uu_nonneg _ _) (uu_nonneg _ _)) (uu_nonneg _ _))
  have h9 := mul_le_mul_of_nonneg_left (h.trans (mul_le_mul_of_nonneg_left hprod (by norm_num)))
    (by positivity : (0 : ℝ) ≤ ((p : ℝ) ^ 2) ^ 4)
  rw [e5, mul_div_assoc, mul_pow]
  refine h9.trans (le_of_eq ?_)
  ring

/-- **The correction.** -/
theorem corr_two {c B : ℝ} (hc : 0 < c) (hB : 0 ≤ B) (r : ℝ → ℝ → ℝ → ℂ → ℂ)
    (hper : ∀ a b c' z, r a b c' (z + ((2 * π : ℝ) : ℂ)) = r a b c' z)
    (hr : ∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c * √(wr t a b c') →
        DifferentiableAt ℂ (r a b c') z ∧ ‖r a b c' z‖ ≤ B * √(wr t a b c'))
    {l p q P Q : ℕ} (hP : P = p * l) (hQ : Q = q * l) (hl : 0 < l) (hp : 0 < p) (hq : 0 < q) :
    |gridTwo P l (fun k2 m3 m4 => ∑ k ∈ range (6 * Q),
        (-1 : ℝ) ^ k * (r (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)
          (((k : ℝ) * (π / (3 * Q)) : ℝ) : ℂ)).re)|
      ≤ 350000 * (p : ℝ) ^ 8 * B * (100 / c) ^ 9 / l := by
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl
  have hl0 : (l : ℝ) ≠ 0 := hlr.ne'
  have hQ1 : l ≤ Q := by rw [hQ]; exact Nat.le_mul_of_pos_left l hq
  have hQr : (l : ℝ) ≤ Q := by exact_mod_cast hQ1
  have hQ0 : (0 : ℝ) < Q := by linarith
  have hQ0' : (Q : ℝ) ≠ 0 := hQ0.ne'
  have hh : 0 < π / (3 * (Q : ℝ)) := by positivity
  have hhl : π / (3 * (Q : ℝ)) ≤ π / (3 * (l : ℝ)) :=
    div_le_div_of_nonneg_left pi_pos.le (by positivity) (by linarith)
  have hN : Even (6 * Q) := ⟨3 * Q, by ring⟩
  have hNh : ((6 * Q : ℕ) : ℝ) * (π / (3 * Q)) = 2 * π := by push_cast; fs_ring
  have hC : 0 ≤ 1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) * 4 * (p : ℝ) ^ 8 := by positivity
  have step1 : |gridTwo P l (fun k2 m3 m4 => ∑ k ∈ range (6 * Q),
        (-1 : ℝ) ^ k * (r (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)
          (((k : ℝ) * (π / (3 * Q)) : ℝ) : ℂ)).re)|
      ≤ gridTwo P l (fun k2 m3 m4 =>
          (1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) * 4 * (p : ℝ) ^ 8 * uu (6 * P) k2)
            * uu (2 * l) m3 * uu (2 * l) m4) := by
    apply abs_gridTwo_le
    intro k2 m3 m4 hk2 hm3 hm4 he
    have hm := pos_of_odd he
    have hWlow : (π / (3 * (Q : ℝ))) ^ 2 ≤ W3 (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l) :=
      (pow_le_pow_left₀ hh.le hhl 2).trans (W3_low hl hm3 hm4 hm _)
    have hW0 : 0 < W3 (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l) := W3_pos hl hm3 hm4 hm _
    have hU : 0 ≤ (p : ℝ) ^ 8 * (uu (6 * P) k2 * uu (2 * l) m3 * uu (2 * l) m4) :=
      mul_nonneg (by positivity) (mul_nonneg (mul_nonneg (uu_nonneg _ _) (uu_nonneg _ _)) (uu_nonneg _ _))
    have h7 := corr_point hc hB hh (r (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)) hN hNh
      (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)
      ((p : ℝ) ^ 8 * (uu (6 * P) k2 * uu (2 * l) m3 * uu (2 * l) m4)) hU hWlow
      (fun k hk => point_two hP hQ hl hp hq hk hk2 hm3 hm4 hm)
      (hper _ _ _) (fun t z hz => hr _ _ _ t z hW0 hz)
    refine h7.trans ?_
    have h8 : 1280 * B * (100 / c) ^ 9 * (π / (3 * (Q : ℝ))) ≤ 1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) :=
      mul_le_mul_of_nonneg_left hhl (by positivity)
    exact (mul_le_mul_of_nonneg_right h8 (mul_nonneg (by norm_num) hU)).trans (le_of_eq (by ring))
  refine step1.trans ?_
  refine (gridTwo_prod_le (fun k => 1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) * 4 * (p : ℝ) ^ 8 * uu (6 * P) k)
    (uu (2 * l)) (uu (2 * l)) (fun k => mul_nonneg hC (uu_nonneg _ _)) (uu_nonneg _) (uu_nonneg _)).trans ?_
  rw [← Finset.mul_sum]
  have s1 := uu_sum_le (6 * P)
  have s2 := uu_sum_le (2 * l)
  have s2' : 0 ≤ ∑ k ∈ range (2 * l), uu (2 * l) k := Finset.sum_nonneg (fun k _ => uu_nonneg _ _)
  have h8 : 1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) * 4 * (p : ℝ) ^ 8 * (∑ k ∈ range (6 * P), uu (6 * P) k)
      * (∑ m ∈ range (2 * l), uu (2 * l) m) * (∑ m ∈ range (2 * l), uu (2 * l) m)
      ≤ 1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) * 4 * (p : ℝ) ^ 8 * 4 * 4 * 4 :=
    mul_le_mul (mul_le_mul (mul_le_mul_of_nonneg_left s1 hC) s2 s2' (by positivity)) s2 s2'
      (by positivity)
  refine h8.trans ?_
  have hD : 0 ≤ (p : ℝ) ^ 8 * B * (100 / c) ^ 9 / l := by positivity
  have e1 : 1280 * B * (100 / c) ^ 9 * (π / (3 * (l : ℝ))) * 4 * (p : ℝ) ^ 8 * 4 * 4 * 4
      = 327680 * π / 3 * ((p : ℝ) ^ 8 * B * (100 / c) ^ 9 / l) := by fs_ring
  have e2 : 350000 * (p : ℝ) ^ 8 * B * (100 / c) ^ 9 / l = 350000 * ((p : ℝ) ^ 8 * B * (100 / c) ^ 9 / l) := by ring
  rw [e1, e2]
  refine mul_le_mul_of_nonneg_right ?_ hD
  linarith [pi_lt_d6]

/-! ### The statement -/

/-- **The alternating sum for long boxes.**  `r a b c` is as in `alternating_core` (YM-R110xa). -/
theorem alternating_two {c B : ℝ} (hc : 0 < c) (hB : 0 ≤ B) {p q : ℕ} (hp : 0 < p) (hq : 0 < q) :
    ∃ l0 : ℕ, ∀ (r : ℝ → ℝ → ℝ → ℂ → ℂ),
      (∀ a b c' z, r a b c' (z + ((2 * π : ℝ) : ℂ)) = r a b c' z) →
      (∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c * √(wr t a b c') →
          DifferentiableAt ℂ (r a b c') z ∧ ‖r a b c' z‖ ≤ B * √(wr t a b c')) →
      ∀ l P Q : ℕ, l0 ≤ l → P = p * l → Q = q * l →
        3 * Real.exp (-(3 * π * q))
            ≤ -(1 / 2) * altGrid l P Q (fun t a b c' => 2 * Real.log (wr t a b c') + (r a b c' (t : ℂ)).re)
          ∧ -(1 / 2) * altGrid l P Q (fun t a b c' => 2 * Real.log (wr t a b c') + (r a b c' (t : ℂ)).re)
            ≤ 100 * p * Real.exp (-(3 * π * q)) := by
  obtain ⟨l1, hl1⟩ := far_small
  obtain ⟨K, hK⟩ : ∃ K : ℝ, K = 350000 * (p : ℝ) ^ 8 * B * (100 / c) ^ 9 := ⟨_, rfl⟩
  obtain ⟨E, hE⟩ : ∃ E : ℝ, E = Real.exp (-(3 * π * q)) := ⟨_, rfl⟩
  have hE0 : 0 < E := by rw [hE]; exact Real.exp_pos _
  refine ⟨max (max l1 (1000 * q)) (Nat.ceil (K / E) + 1), fun r hper hr l P Q hl hP hQ => ?_⟩
  have hl1' : l1 ≤ l := ((le_max_left _ _).trans (le_max_left _ _)).trans hl
  have hlq : 1000 * q ≤ l := ((le_max_right _ _).trans (le_max_left _ _)).trans hl
  have hl2 : Nat.ceil (K / E) + 1 ≤ l := (le_max_right _ _).trans hl
  have hl0 : 0 < l := by omega
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl0
  obtain ⟨h2, hfar⟩ := hl1 l hl1' hl0
  have hup := free_upper hP hQ hl0 hp hq hlq h2 hfar
  have hlow := free_lower hP hQ hl0 hp hq
  have hcorr := corr_two hc hB r hper hr hP hQ hl0 hp hq
  rw [← hK] at hcorr
  rw [← hE] at hup hlow ⊢
  have hKl : K / l ≤ E := by
    have h1 : K / E ≤ (Nat.ceil (K / E) : ℝ) := Nat.le_ceil _
    have h3 : ((Nat.ceil (K / E) + 1 : ℕ) : ℝ) ≤ l := by exact_mod_cast hl2
    push_cast at h3
    have h4 : K / E ≤ l := by linarith
    rw [div_le_iff₀ hE0] at h4
    rw [div_le_iff₀ hlr]; linarith
  have hdec : altGrid l P Q (fun t a b c' => 2 * Real.log (wr t a b c') + (r a b c' (t : ℂ)).re)
      = 2 * gridTwo P l (fun k2 m3 m4 => ∑ k ∈ range (6 * Q), (-1 : ℝ) ^ k
            * Real.log (wr ((k : ℝ) * (π / (3 * Q))) (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)))
        + gridTwo P l (fun k2 m3 m4 => ∑ k ∈ range (6 * Q),
            (-1 : ℝ) ^ k * (r (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)
              (((k : ℝ) * (π / (3 * Q)) : ℝ) : ℂ)).re) := by
    unfold altGrid
    rw [← gridTwo_const_mul, ← gridTwo_add]
    congr 1
    funext k2 m3 m4
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro k _
    try beta_reduce
    ring
  rw [hdec]
  have hc2 := abs_le.mp hcorr
  have hp1 : (1 : ℝ) ≤ p := by exact_mod_cast hp
  have hpE : E ≤ p * E := le_mul_of_one_le_left hE0.le hp1
  constructor
  · linarith [hc2.1, hc2.2]
  · linarith [hc2.1, hc2.2]

end YMAlt

end
#print axioms YMAlt.alternating_two
