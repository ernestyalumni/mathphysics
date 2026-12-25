import Mathlib
import AltDiff
import AltGrid
import AltProduct
import AltNum
import AltFree
import Alternating
import AltTwo

/-!
# YM-R110yf, part 1: the alternating sum for a long direction of any number of cells

`alternating_two` (YM-R110xu) bounds the alternating sum over the momenta of a box whose second long side has `6 p` cells of side `l`, that is
over the momenta `2π k₂ / (6 p l)`, `k₂ < 6 p l`.  A side of `c` cells has the momenta `2π k₂ / (c l)`, `k₂ < c l`: with `p = c` they are every
sixth point of that grid.

* `gridSix`: the sum over every sixth point.  It is at most the whole sum if no term is negative (`gridSix_le`), and it contains the point
  `(0, 1, 0)` (`gridSix_single`);
* `corr_six`: the correction, from `corr_two` applied to `r` multiplied by the sign of the sum on each line;
* **`alternating_six`**: `3 e^(-3πq) ≤ S ≤ 100 c e^(-3πq)` for every `c ≥ 1`, for `l` large.
-/

set_option maxHeartbeats 1000000

open Finset Real

noncomputable section

namespace YMAlt

/-! ### Every sixth point -/

/-- The sum over the points `6 k₂`, `k₂ < P`, of the grid of `gridTwo P l`. -/
def gridSix (P l : ℕ) (F : ℕ → ℕ → ℕ → ℝ) : ℝ :=
  ∑ k2 ∈ range P, ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l),
    if (Even m3 ∧ Even m4) then 0 else F (6 * k2) m3 m4

/-- The alternating sum over the grid of a function of the four momenta.  The second momentum is `π 6 k₂ / (3 P) = 2π k₂ / P`. -/
def altSix (l P Q : ℕ) (G : ℝ → ℝ → ℝ → ℝ → ℝ) : ℝ :=
  gridSix P l (fun k2 m3 m4 => ∑ k ∈ range (6 * Q),
    (-1 : ℝ) ^ k * G ((k : ℝ) * (π / (3 * Q))) (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l))

theorem gridSix_mono {P l : ℕ} {F G : ℕ → ℕ → ℕ → ℝ}
    (h : ∀ k2 m3 m4, k2 < 6 * P → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) → F k2 m3 m4 ≤ G k2 m3 m4) :
    gridSix P l F ≤ gridSix P l G := by
  unfold gridSix
  refine Finset.sum_le_sum fun k2 hk2 => Finset.sum_le_sum fun m3 hm3 => Finset.sum_le_sum fun m4 hm4 => ?_
  have h2 := Finset.mem_range.1 hk2
  split_ifs with he
  · exact le_rfl
  · exact h (6 * k2) m3 m4 (by omega) (Finset.mem_range.1 hm3) (Finset.mem_range.1 hm4) he

theorem gridSix_congr {P l : ℕ} {F G : ℕ → ℕ → ℕ → ℝ}
    (h : ∀ k2 m3 m4, k2 < 6 * P → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) → F k2 m3 m4 = G k2 m3 m4) :
    gridSix P l F = gridSix P l G :=
  le_antisymm (gridSix_mono fun k2 m3 m4 h2 h3 h4 he => (h k2 m3 m4 h2 h3 h4 he).le)
    (gridSix_mono fun k2 m3 m4 h2 h3 h4 he => (h k2 m3 m4 h2 h3 h4 he).ge)

theorem abs_gridSix_le (P l : ℕ) (F : ℕ → ℕ → ℕ → ℝ) : |gridSix P l F| ≤ gridSix P l fun k2 m3 m4 => |F k2 m3 m4| := by
  unfold gridSix
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun k2 _ => ?_)
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun m3 _ => ?_)
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun m4 _ => ?_)
  split_ifs
  · simp
  · exact le_rfl

theorem gridSix_add (P l : ℕ) (F G : ℕ → ℕ → ℕ → ℝ) :
    gridSix P l (fun a b c => F a b c + G a b c) = gridSix P l F + gridSix P l G := by
  unfold gridSix
  simp only [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun c _ => ?_
  split_ifs <;> simp

theorem gridSix_const_mul (P l : ℕ) (C : ℝ) (F : ℕ → ℕ → ℕ → ℝ) :
    gridSix P l (fun a b c => C * F a b c) = C * gridSix P l F := by
  unfold gridSix
  simp only [Finset.mul_sum]
  refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun c _ => ?_
  split_ifs <;> simp

/-- **Every sixth point has at most the whole sum**, if no term is negative. -/
theorem gridSix_le {P l : ℕ} {F : ℕ → ℕ → ℕ → ℝ}
    (h : ∀ k2 m3 m4, k2 < 6 * P → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) → 0 ≤ F k2 m3 m4) :
    gridSix P l F ≤ gridTwo P l F := by
  obtain ⟨g, hg⟩ : ∃ g : ℕ → ℝ, ∀ k, g k = ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l),
      if (Even m3 ∧ Even m4) then 0 else F k m3 m4 := ⟨_, fun _ => rfl⟩
  have g0 : ∀ k ∈ range (6 * P), 0 ≤ g k := by
    intro k hk
    rw [hg]
    refine Finset.sum_nonneg fun m3 hm3 => Finset.sum_nonneg fun m4 hm4 => ?_
    split_ifs with he
    · exact le_rfl
    · exact h k m3 m4 (Finset.mem_range.1 hk) (Finset.mem_range.1 hm3) (Finset.mem_range.1 hm4) he
  have e1 : gridSix P l F = ∑ k2 ∈ range P, g (6 * k2) := by
    unfold gridSix; exact Finset.sum_congr rfl fun k2 _ => (hg _).symm
  have e2 : gridTwo P l F = ∑ k ∈ range (6 * P), g k := by
    unfold gridTwo; exact Finset.sum_congr rfl fun k _ => (hg _).symm
  have e3 : ∑ k2 ∈ range P, g (6 * k2) = ∑ k ∈ (range P).image (fun k2 => 6 * k2), g k :=
    (Finset.sum_image fun a _ b _ hab => Nat.eq_of_mul_eq_mul_left (by norm_num : 0 < 6) hab).symm
  rw [e1, e2, e3]
  refine Finset.sum_le_sum_of_subset_of_nonneg ?_ fun k hk _ => g0 k hk
  intro k hk
  obtain ⟨a, ha, rfl⟩ := Finset.mem_image.1 hk
  have ha' := Finset.mem_range.1 ha
  exact Finset.mem_range.2 (by omega)

/-- If no term is negative, the term of the point (0, 1, 0) is a lower bound. -/
theorem gridSix_single {P l : ℕ} {F : ℕ → ℕ → ℕ → ℝ} (hP : 0 < P) (hl : 0 < l)
    (h : ∀ k2 m3 m4, k2 < 6 * P → m3 < 2 * l → m4 < 2 * l → ¬(Even m3 ∧ Even m4) → 0 ≤ F k2 m3 m4) :
    F 0 1 0 ≤ gridSix P l F := by
  have t : ∀ k2 m3 m4, k2 ∈ range P → m3 ∈ range (2 * l) → m4 ∈ range (2 * l) →
      0 ≤ (if (Even m3 ∧ Even m4) then 0 else F (6 * k2) m3 m4) := by
    intro k2 m3 m4 h2 h3 h4
    have h2' := Finset.mem_range.1 h2
    split_ifs with he
    · exact le_rfl
    · exact h (6 * k2) m3 m4 (by omega) (Finset.mem_range.1 h3) (Finset.mem_range.1 h4) he
  have r2 : 0 ∈ range P := Finset.mem_range.2 hP
  have r3 : 1 ∈ range (2 * l) := Finset.mem_range.2 (by omega)
  have r4 : 0 ∈ range (2 * l) := Finset.mem_range.2 (by omega)
  have e : F 0 1 0 = (if (Even 1 ∧ Even 0) then 0 else F (6 * 0) 1 0) := (if_neg (by decide)).symm
  have s1 : (if (Even 1 ∧ Even 0) then 0 else F (6 * 0) 1 0)
      ≤ ∑ m4 ∈ range (2 * l), (if (Even 1 ∧ Even m4) then 0 else F (6 * 0) 1 m4) :=
    Finset.single_le_sum (f := fun m4 => if (Even 1 ∧ Even m4) then 0 else F (6 * 0) 1 m4)
      (fun m4 h4 => t 0 1 m4 r2 r3 h4) r4
  have s2 : ∑ m4 ∈ range (2 * l), (if (Even 1 ∧ Even m4) then 0 else F (6 * 0) 1 m4)
      ≤ ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l), (if (Even m3 ∧ Even m4) then 0 else F (6 * 0) m3 m4) :=
    Finset.single_le_sum (f := fun m3 => ∑ m4 ∈ range (2 * l), (if (Even m3 ∧ Even m4) then 0 else F (6 * 0) m3 m4))
      (fun m3 h3 => Finset.sum_nonneg fun m4 h4 => t 0 m3 m4 r2 h3 h4) r3
  have s3 : ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l), (if (Even m3 ∧ Even m4) then 0 else F (6 * 0) m3 m4)
      ≤ gridSix P l F :=
    Finset.single_le_sum (f := fun k2 => ∑ m3 ∈ range (2 * l), ∑ m4 ∈ range (2 * l),
        (if (Even m3 ∧ Even m4) then 0 else F (6 * k2) m3 m4))
      (fun k2 h2 => Finset.sum_nonneg fun m3 h3 => Finset.sum_nonneg fun m4 h4 => t k2 m3 m4 h2 h3 h4) r2
  rw [e]
  exact s1.trans (s2.trans s3)

theorem altSix_congr {l P Q : ℕ} (hl : 0 < l) {G G' : ℝ → ℝ → ℝ → ℝ → ℝ}
    (h : ∀ t a b c, 0 < W3 a b c → G t a b c = G' t a b c) : altSix l P Q G = altSix l P Q G' := by
  unfold altSix
  refine gridSix_congr fun k2 m3 m4 _ hm3 hm4 he => Finset.sum_congr rfl fun k _ => ?_
  rw [h _ _ _ _ (W3_pos hl hm3 hm4 (pos_of_odd he) _)]

/-! ### The free part -/

/-- The free part of one line, with the sign that makes it positive. -/
def lineF (l P Q : ℕ) (k2 m3 m4 : ℕ) : ℝ :=
  -1 * ∑ k ∈ range (6 * Q), (-1 : ℝ) ^ k
    * Real.log (wr ((k : ℝ) * (π / (3 * Q))) (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l))

theorem lineF_ge {l q P Q : ℕ} (hQ : Q = q * l) (hl : 0 < l) (hq : 0 < q) {k2 m3 m4 : ℕ} (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l)
    (hm : 0 < m3 ∨ 0 < m4) :
    4 / ((Uof (W3 (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)) ^ (3 * l)) ^ q + 1) ≤ lineF l P Q k2 m3 m4 := by
  unfold lineF
  rw [neg_one_mul, line_two hQ hq hl _ _ _ (W3_pos hl hm3 hm4 hm _)]
  exact log_ratio_ge (one_lt_pow₀ (X_gt_one hl hm3 hm4 hm _) hq.ne')

theorem lineF_nonneg {l q P Q : ℕ} (hQ : Q = q * l) (hl : 0 < l) (hq : 0 < q) {k2 m3 m4 : ℕ} (hm3 : m3 < 2 * l) (hm4 : m4 < 2 * l)
    (hm : 0 < m3 ∨ 0 < m4) : 0 ≤ lineF l P Q k2 m3 m4 := by
  refine le_trans ?_ (lineF_ge hQ hl hq hm3 hm4 hm)
  have hX := X_gt_one hl hm3 hm4 hm (π * k2 / (3 * P))
  exact div_nonneg (by norm_num) (by linarith [pow_pos (lt_trans one_pos hX) q])

/-- **The free part from above.** -/
theorem free_six_upper {l c q P Q : ℕ} (hP : P = c * l) (hQ : Q = q * l) (hl : 0 < l) (hc : 0 < c) (hq : 0 < q)
    (hlq : 1000 * q ≤ l) (h2 : 2 ≤ (1 + 1 / 20000 : ℝ) ^ (6 * l))
    (hfar : 24 * (l : ℝ) ^ 3 * (8 / (1 + 1 / 20000 : ℝ) ^ (6 * l)) ≤ 0.0002) :
    gridSix P l (lineF l P Q) ≤ 99 * c * Real.exp (-(3 * π * q)) := by
  refine (gridSix_le fun k2 m3 m4 _ hm3 hm4 he => lineF_nonneg hQ hl hq hm3 hm4 (pos_of_odd he)).trans ?_
  have h := free_upper hP hQ hl hc hq hlq h2 hfar
  rw [← neg_one_mul, ← gridTwo_const_mul] at h
  exact h

/-- **The free part from below.** -/
theorem free_six_lower {l c q P Q : ℕ} (hP : P = c * l) (hQ : Q = q * l) (hl : 0 < l) (hc : 0 < c) (hq : 0 < q) :
    3.9 * Real.exp (-(3 * π * q)) ≤ gridSix P l (lineF l P Q) := by
  have hP0 : 0 < P := by rw [hP]; exact Nat.mul_pos hc hl
  refine le_trans ?_ (gridSix_single hP0 hl fun k2 m3 m4 _ hm3 hm4 he => lineF_nonneg hQ hl hq hm3 hm4 (pos_of_odd he))
  refine le_trans ?_ (lineF_ge hQ hl hq (by omega) (by omega) (Or.inl one_pos))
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

/-- The alternating sum of `r` on one line. -/
def lineR (r : ℝ → ℝ → ℝ → ℂ → ℂ) (Q : ℕ) (a b c' : ℝ) : ℝ :=
  ∑ k ∈ range (6 * Q), (-1 : ℝ) ^ k * (r a b c' (((k : ℝ) * (π / (3 * Q)) : ℝ) : ℂ)).re

/-- **The correction**: `corr_two` for `r` times the sign of the sum on each line. -/
theorem corr_six {c₁ B : ℝ} (hc₁ : 0 < c₁) (hB : 0 ≤ B) (r : ℝ → ℝ → ℝ → ℂ → ℂ)
    (hper : ∀ a b c' z, r a b c' (z + ((2 * π : ℝ) : ℂ)) = r a b c' z)
    (hr : ∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c₁ * √(wr t a b c') →
        DifferentiableAt ℂ (r a b c') z ∧ ‖r a b c' z‖ ≤ B * √(wr t a b c'))
    {l c q P Q : ℕ} (hP : P = c * l) (hQ : Q = q * l) (hl : 0 < l) (hc : 0 < c) (hq : 0 < q) :
    |gridSix P l (fun k2 m3 m4 => lineR r Q (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l))|
      ≤ 350000 * (c : ℝ) ^ 8 * B * (100 / c₁) ^ 9 / l := by
  obtain ⟨s, hs⟩ : ∃ s : ℝ → ℝ → ℝ → ℝ, ∀ a b c', s a b c' = if 0 ≤ lineR r Q a b c' then 1 else -1 := ⟨_, fun _ _ _ => rfl⟩
  have s1 : ∀ a b c', |s a b c'| = 1 := by
    intro a b c'; rw [hs]; split_ifs <;> simp
  have s2 : ∀ a b c', s a b c' * lineR r Q a b c' = |lineR r Q a b c'| := by
    intro a b c'; rw [hs]
    split_ifs with h
    · rw [one_mul, abs_of_nonneg h]
    · rw [neg_one_mul, abs_of_neg (not_le.1 h)]
  have h := corr_two hc₁ hB (fun a b c' z => ((s a b c' : ℝ) : ℂ) * r a b c' z)
    (fun a b c' z => by rw [hper]) (fun a b c' t z hW hz => by
      obtain ⟨h1, h2⟩ := hr a b c' t z hW hz
      refine ⟨h1.const_mul _, ?_⟩
      rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, s1, one_mul]
      exact h2) hP hQ hl hc hq
  have e : ∀ a b c' : ℝ, ∑ k ∈ range (6 * Q), (-1 : ℝ) ^ k * (((s a b c' : ℝ) : ℂ) * r a b c' (((k : ℝ) * (π / (3 * Q)) : ℝ) : ℂ)).re =
      |lineR r Q a b c'| := by
    intro a b c'
    rw [← s2]
    unfold lineR
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Complex.re_ofReal_mul]; ring
  have e2 : gridTwo P l (fun k2 m3 m4 => ∑ k ∈ range (6 * Q), (-1 : ℝ) ^ k *
        (((s (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l) : ℝ) : ℂ) * r (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)
          (((k : ℝ) * (π / (3 * Q)) : ℝ) : ℂ)).re) =
      gridTwo P l fun k2 m3 m4 => |lineR r Q (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)| :=
    gridTwo_congr fun k2 m3 m4 _ _ _ _ => e _ _ _
  refine (abs_gridSix_le P l _).trans ((gridSix_le fun k2 m3 m4 _ _ _ _ => abs_nonneg _).trans ?_)
  rw [← e2]
  exact (le_abs_self _).trans h

/-! ### The statement -/

/-- **The alternating sum for a side of `c` cells.** -/
theorem alternating_six {c₁ B : ℝ} (hc₁ : 0 < c₁) (hB : 0 ≤ B) {c q : ℕ} (hc : 0 < c) (hq : 0 < q) :
    ∃ l0 : ℕ, ∀ (r : ℝ → ℝ → ℝ → ℂ → ℂ),
      (∀ a b c' z, r a b c' (z + ((2 * π : ℝ) : ℂ)) = r a b c' z) →
      (∀ a b c' (t : ℝ) (z : ℂ), 0 < W3 a b c' → ‖z - t‖ < c₁ * √(wr t a b c') →
          DifferentiableAt ℂ (r a b c') z ∧ ‖r a b c' z‖ ≤ B * √(wr t a b c')) →
      ∀ l P Q : ℕ, l0 ≤ l → P = c * l → Q = q * l →
        3 * Real.exp (-(3 * π * q))
            ≤ -(1 / 2) * altSix l P Q (fun t a b c' => 2 * Real.log (wr t a b c') + (r a b c' (t : ℂ)).re)
          ∧ -(1 / 2) * altSix l P Q (fun t a b c' => 2 * Real.log (wr t a b c') + (r a b c' (t : ℂ)).re)
            ≤ 100 * c * Real.exp (-(3 * π * q)) := by
  obtain ⟨l1, hl1⟩ := far_small
  obtain ⟨K, hK⟩ : ∃ K : ℝ, K = 350000 * (c : ℝ) ^ 8 * B * (100 / c₁) ^ 9 := ⟨_, rfl⟩
  obtain ⟨E, hE⟩ : ∃ E : ℝ, E = Real.exp (-(3 * π * q)) := ⟨_, rfl⟩
  have hE0 : 0 < E := by rw [hE]; exact Real.exp_pos _
  refine ⟨max (max l1 (1000 * q)) (Nat.ceil (K / E) + 1), fun r hper hr l P Q hl hP hQ => ?_⟩
  have hl1' : l1 ≤ l := ((le_max_left _ _).trans (le_max_left _ _)).trans hl
  have hlq : 1000 * q ≤ l := ((le_max_right _ _).trans (le_max_left _ _)).trans hl
  have hl2 : Nat.ceil (K / E) + 1 ≤ l := (le_max_right _ _).trans hl
  have hl0 : 0 < l := by omega
  have hlr : (0 : ℝ) < l := by exact_mod_cast hl0
  obtain ⟨h2, hfar⟩ := hl1 l hl1' hl0
  have hup := free_six_upper hP hQ hl0 hc hq hlq h2 hfar
  have hlow := free_six_lower hP hQ hl0 hc hq
  have hcorr := corr_six hc₁ hB r hper hr hP hQ hl0 hc hq
  rw [← hK] at hcorr
  rw [← hE] at hup hlow ⊢
  have hKl : K / l ≤ E := by
    have h1 : K / E ≤ (Nat.ceil (K / E) : ℝ) := Nat.le_ceil _
    have h3 : ((Nat.ceil (K / E) + 1 : ℕ) : ℝ) ≤ l := by exact_mod_cast hl2
    push_cast at h3
    have h4 : K / E ≤ l := by linarith
    rw [div_le_iff₀ hE0] at h4
    rw [div_le_iff₀ hlr]; linarith
  have hdec : altSix l P Q (fun t a b c' => 2 * Real.log (wr t a b c') + (r a b c' (t : ℂ)).re)
      = -2 * gridSix P l (lineF l P Q)
        + gridSix P l (fun k2 m3 m4 => lineR r Q (π * k2 / (3 * P)) (π * m3 / l) (π * m4 / l)) := by
    unfold altSix
    rw [← gridSix_const_mul, ← gridSix_add]
    refine gridSix_congr fun k2 m3 m4 _ _ _ _ => ?_
    unfold lineF lineR
    rw [← mul_assoc, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun k _ => ?_
    ring
  rw [hdec]
  have hc2 := abs_le.mp hcorr
  have hp1 : (1 : ℝ) ≤ c := by exact_mod_cast hc
  have hpE : E ≤ c * E := le_mul_of_one_le_left hE0.le hp1
  constructor
  · linarith [hc2.1, hc2.2]
  · linarith [hc2.1, hc2.2]

end YMAlt

end
#print axioms YMAlt.alternating_six
