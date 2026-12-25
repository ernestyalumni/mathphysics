import Mathlib
/-!
# YM-R110sd, part 3: the profile functions

`Sm st ρ K G`: the function `G` of four real variables is bounded by 1, its differences along the four steps `st i` are at
most `K ρ`, and its second differences at most `K ρ²`.  Products of such functions are of this kind.  `kc k` is
`cos (k π t)` with `t` cut off at 0 and 1; for `k = 1, 2` its second differences are of second order also at the cuts.

`Fv a`, `a = 0, 1, 2, 3`: the coefficients of `1`, the two lines and their product in the map of the note.  The sum of the
squares is at least 3/4.  Needs Mathlib only.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110sd

/-- Bounded, with small first and second differences along the steps. -/
structure Sm (st : Fin 4 → Fin 4 → ℝ) (ρ K : ℝ) (G : (Fin 4 → ℝ) → ℝ) : Prop where
  le : ∀ y, |G y| ≤ 1
  d1 : ∀ y i, |G (y + st i) - G y| ≤ K * ρ
  d2 : ∀ y i j, |G (y + st i + st j) - G (y + st i) - G (y + st j) + G y| ≤ K * ρ ^ 2

variable {st : Fin 4 → Fin 4 → ℝ} {ρ K : ℝ}

theorem Sm.mono {K' : ℝ} {G : (Fin 4 → ℝ) → ℝ} (h : Sm st ρ K G) (hρ : 0 ≤ ρ) (hK : K ≤ K') : Sm st ρ K' G :=
  ⟨h.le, fun y i => (h.d1 y i).trans (mul_le_mul_of_nonneg_right hK hρ),
    fun y i j => (h.d2 y i j).trans (mul_le_mul_of_nonneg_right hK (by positivity))⟩

theorem Sm.mul {G G' : (Fin 4 → ℝ) → ℝ} (h : Sm st ρ K G) (h' : Sm st ρ K G') (hρ : 0 ≤ ρ) (hK : 1 ≤ K) :
    Sm st ρ (6 * K ^ 2) fun y => G y * G' y := by
  have K0 : 0 ≤ K := by linarith
  have KK : K ≤ K ^ 2 := by nlinarith
  have mm (a b A B : ℝ) (ha : |a| ≤ A) (hb : |b| ≤ B) : |a * b| ≤ A * B := by
    rw [abs_mul]; exact mul_le_mul ha hb (abs_nonneg _) ((abs_nonneg _).trans ha)
  refine ⟨fun y => ?_, fun y i => ?_, fun y i j => ?_⟩
  · have := mm _ _ _ _ (h.le y) (h'.le y); linarith
  · have e : G (y + st i) * G' (y + st i) - G y * G' y
        = (G (y + st i) - G y) * G' (y + st i) + G y * (G' (y + st i) - G' y) := by ring
    rw [e]
    have a1 := mm _ _ _ _ (h.d1 y i) (h'.le (y + st i))
    have a2 := mm _ _ _ _ (h.le y) (h'.d1 y i)
    have a3 := abs_add_le ((G (y + st i) - G y) * G' (y + st i)) (G y * (G' (y + st i) - G' y))
    nlinarith [mul_nonneg (sub_nonneg.2 KK) hρ, mul_nonneg K0 hρ]
  · have e : G (y + st i + st j) * G' (y + st i + st j) - G (y + st i) * G' (y + st i) - G (y + st j) * G' (y + st j) + G y * G' y
        = (G (y + st i + st j) - G (y + st i) - G (y + st j) + G y) * G' (y + st i + st j)
          + (G (y + st i) - G y) * (G' (y + st j) - G' y) + (G (y + st j) - G y) * (G' (y + st i) - G' y)
          + (G (y + st i) + G (y + st j) - G y) * (G' (y + st i + st j) - G' (y + st i) - G' (y + st j) + G' y) := by ring
    rw [e]
    have b : |G (y + st i) + G (y + st j) - G y| ≤ 3 := by
      have h1 := abs_le.1 (h.le (y + st i)); have h2 := abs_le.1 (h.le (y + st j)); have h3 := abs_le.1 (h.le y)
      rw [abs_le]; constructor <;> linarith [h1.1, h1.2, h2.1, h2.2, h3.1, h3.2]
    have a1 := mm _ _ _ _ (h.d2 y i j) (h'.le (y + st i + st j))
    have a2 := mm _ _ _ _ (h.d1 y i) (h'.d1 y j)
    have a3 := mm _ _ _ _ (h.d1 y j) (h'.d1 y i)
    have a4 := mm _ _ _ _ b (h'.d2 y i j)
    generalize (G (y + st i + st j) - G (y + st i) - G (y + st j) + G y) * G' (y + st i + st j) = t1 at *
    generalize (G (y + st i) - G y) * (G' (y + st j) - G' y) = t2 at *
    generalize (G (y + st j) - G y) * (G' (y + st i) - G' y) = t3 at *
    generalize (G (y + st i) + G (y + st j) - G y) * (G' (y + st i + st j) - G' (y + st i) - G' (y + st j) + G' y) = t4 at *
    have s1 := abs_add_le (t1 + t2 + t3) t4
    have s2 := abs_add_le (t1 + t2) t3
    have s3 := abs_add_le t1 t2
    have r2 : 0 ≤ ρ ^ 2 := sq_nonneg _
    have k1 : K * ρ ^ 2 ≤ K ^ 2 * ρ ^ 2 := mul_le_mul_of_nonneg_right KK r2
    have k2 : K * ρ * (K * ρ) = K ^ 2 * ρ ^ 2 := by ring
    rw [k2] at a2 a3
    calc |t1 + t2 + t3 + t4| ≤ K * ρ ^ 2 * 1 + K ^ 2 * ρ ^ 2 + K ^ 2 * ρ ^ 2 + 3 * (K * ρ ^ 2) := by linarith
      _ ≤ 6 * K ^ 2 * ρ ^ 2 := by linarith

theorem abs_cos_sub_le (a b : ℝ) : |Real.cos a - Real.cos b| ≤ |a - b| := by
  have h := Real.lipschitzWith_cos.dist_le_mul a b
  simpa [Real.dist_eq] using h
theorem abs_sin_sub_le (a b : ℝ) : |Real.sin a - Real.sin b| ≤ |a - b| := by
  have h := Real.lipschitzWith_sin.dist_le_mul a b
  simpa [Real.dist_eq] using h
theorem abs_sin_le' (a : ℝ) : |Real.sin a| ≤ |a| := by
  have h := abs_sin_sub_le a 0
  simpa using h

theorem cos_second (a u v : ℝ) :
    |Real.cos (a + u + v) - Real.cos (a + u) - Real.cos (a + v) + Real.cos a| ≤ |u| * |v| := by
  have e : Real.cos (a + u + v) - Real.cos (a + u) - Real.cos (a + v) + Real.cos a
      = -2 * Real.sin (v / 2) * (Real.sin (a + u + v / 2) - Real.sin (a + v / 2)) := by
    have h1 := Real.cos_sub_cos (a + u + v) (a + u)
    have h2 := Real.cos_sub_cos (a + v) a
    have e1 : (a + u + v + (a + u)) / 2 = a + u + v / 2 := by ring
    have e2 : (a + u + v - (a + u)) / 2 = v / 2 := by ring
    have e3 : (a + v + a) / 2 = a + v / 2 := by ring
    have e4 : (a + v - a) / 2 = v / 2 := by ring
    rw [e1, e2] at h1; rw [e3, e4] at h2
    linear_combination h1 - h2
  rw [e, abs_mul, abs_mul]
  have h1 := abs_sin_le' (v / 2)
  have h2 := abs_sin_sub_le (a + u + v / 2) (a + v / 2)
  have e5 : a + u + v / 2 - (a + v / 2) = u := by ring
  rw [e5] at h2
  have e6 : |v / 2| = |v| / 2 := by rw [abs_div]; norm_num
  rw [e6] at h1
  have e7 : |(-2:ℝ)| = 2 := by norm_num
  rw [e7]
  have h3 := mul_le_mul h1 h2 (abs_nonneg _) (by positivity)
  nlinarith

theorem Sm_cos (k : Fin 4) (c : ℝ) (hρ : 0 ≤ ρ) (h : ∀ i, |st i k| ≤ ρ) : Sm st ρ 1 fun y => Real.cos (y k + c) := by
  refine ⟨fun y => Real.abs_cos_le_one _, fun y i => ?_, fun y i j => ?_⟩
  · refine (abs_cos_sub_le _ _).trans ?_
    have e : (y + st i) k + c - (y k + c) = st i k := by simp only [Pi.add_apply]; ring
    rw [e, one_mul]; exact h i
  · have h1 := cos_second (y k + c) (st i k) (st j k)
    have e1 : (y + st i + st j) k + c = y k + c + st i k + st j k := by simp only [Pi.add_apply]; ring
    have e2 : (y + st i) k + c = y k + c + st i k := by simp only [Pi.add_apply]; ring
    have e3 : (y + st j) k + c = y k + c + st j k := by simp only [Pi.add_apply]; ring
    rw [e1, e2, e3]
    refine h1.trans ?_
    have := mul_le_mul (h i) (h j) (abs_nonneg _) hρ
    linarith

theorem Sm_sin (k : Fin 4) (hρ : 0 ≤ ρ) (h : ∀ i, |st i k| ≤ ρ) : Sm st ρ 1 fun y => Real.sin (y k) := by
  have h1 := Sm_cos (st := st) k (-(Real.pi / 2)) hρ h
  have e : (fun y : Fin 4 → ℝ => Real.sin (y k)) = fun y => Real.cos (y k + -(Real.pi / 2)) := by
    funext y; rw [← sub_eq_add_neg, Real.cos_sub_pi_div_two]
  rw [e]; exact h1

/-! ### The cut cosine -/

/-- The cut at 0 and 1. -/
def cl (t : ℝ) : ℝ := max 0 (min 1 t)

theorem cl_nonneg (t : ℝ) : 0 ≤ cl t := le_max_left _ _
theorem cl_le_one (t : ℝ) : cl t ≤ 1 := max_le zero_le_one (min_le_left _ _)
theorem cl_low {t : ℝ} (h : t ≤ 0) : cl t = 0 := max_eq_left ((min_le_right _ _).trans h)
theorem cl_high {t : ℝ} (h : 1 ≤ t) : cl t = 1 := by unfold cl; rw [min_eq_left h]; exact max_eq_right zero_le_one
theorem cl_mid {t : ℝ} (h0 : 0 ≤ t) (h1 : t ≤ 1) : cl t = t := by unfold cl; rw [min_eq_right h1]; exact max_eq_right h0

theorem cl_lip (a b : ℝ) : |cl a - cl b| ≤ |a - b| := by
  unfold cl
  simp only [max_def, min_def]
  split_ifs <;> rw [abs_le] <;> constructor <;> rcases abs_cases (a - b) with ⟨h, _⟩ | ⟨h, _⟩ <;> linarith

/-- `cos (k π t)`, constant outside `[0,1]`. -/
def kc (k : ℕ) (t : ℝ) : ℝ := Real.cos (k * Real.pi * cl t)

theorem kc_le (k : ℕ) (t : ℝ) : |kc k t| ≤ 1 := Real.abs_cos_le_one _

theorem kc_lip (k : ℕ) (a b : ℝ) : |kc k a - kc k b| ≤ k * Real.pi * |a - b| := by
  unfold kc
  refine (abs_cos_sub_le _ _).trans ?_
  rw [← mul_sub, abs_mul, abs_of_nonneg (by positivity : (0:ℝ) ≤ k * Real.pi)]
  exact mul_le_mul_of_nonneg_left (cl_lip a b) (by positivity)

theorem cos_shift_pi (k : ℕ) (x : ℝ) : Real.cos (k * Real.pi + x) = Real.cos (k * Real.pi) * Real.cos x := by
  rw [Real.cos_add, Real.sin_nat_mul_pi]; ring

/-- `1 - cos` is quadratically small. -/
theorem near_top {w x W : ℝ} (hw : |w| ≤ 1) (hx : |x| ≤ W) : |w - w * Real.cos x| ≤ W ^ 2 / 2 := by
  have h1 := Real.one_sub_sq_div_two_le_cos (x := x)
  have h2 := Real.cos_le_one x
  have h3 : x ^ 2 ≤ W ^ 2 := by rw [← sq_abs x]; exact pow_le_pow_left₀ (abs_nonneg _) hx 2
  have e : w - w * Real.cos x = w * (1 - Real.cos x) := by ring
  rw [e, abs_mul, abs_of_nonneg (by linarith : (0:ℝ) ≤ 1 - Real.cos x)]
  have := mul_le_mul hw (by linarith : 1 - Real.cos x ≤ W ^ 2 / 2) (by linarith) zero_le_one
  linarith

/-- The cut changes the cosine by little near the interval. -/
theorem cut_near (k : ℕ) {t h : ℝ} (h0 : -h ≤ t) (h1 : t ≤ 1 + h) (hh : 0 ≤ h) :
    |kc k t - Real.cos (k * Real.pi * t)| ≤ (k * Real.pi * h) ^ 2 / 2 := by
  have pk : (0:ℝ) ≤ k * Real.pi := by positivity
  unfold kc
  rcases le_total t 0 with a | a
  · rw [cl_low a, mul_zero, Real.cos_zero]
    have := near_top (w := 1) (x := k * Real.pi * t) (W := k * Real.pi * h) (by norm_num) (by
      rw [abs_mul, abs_of_nonneg pk, abs_of_nonpos a]; exact mul_le_mul_of_nonneg_left (by linarith) pk)
    rwa [one_mul] at this
  · rcases le_total t 1 with b | b
    · rw [cl_mid a b, sub_self, abs_zero]; positivity
    · rw [cl_high b, mul_one]
      have e : k * Real.pi * t = k * Real.pi + k * Real.pi * (t - 1) := by ring
      rw [e, cos_shift_pi]
      exact near_top (Real.abs_cos_le_one _) (by
        rw [abs_mul, abs_of_nonneg pk, abs_of_nonneg (by linarith : (0:ℝ) ≤ t - 1)]
        exact mul_le_mul_of_nonneg_left (by linarith) pk)

theorem kc_second (k : ℕ) (t : ℝ) {h : ℝ} (hh : 0 ≤ h) :
    |kc k (t + h + h) - kc k (t + h) - kc k (t + h) + kc k t| ≤ 2 * (k * Real.pi * h) ^ 2 := by
  have pk : (0:ℝ) ≤ k * Real.pi := by positivity
  have sq0 : 0 ≤ (k * Real.pi * h) ^ 2 := sq_nonneg _
  rcases le_total (t + h) 0 with a | a
  · have e1 : kc k (t + h) = 1 := by unfold kc; rw [cl_low a]; simp
    have e2 : kc k t = 1 := by unfold kc; rw [cl_low (by linarith)]; simp
    rw [e1, e2]
    have c0 := cl_nonneg (t + h + h)
    have c1 : cl (t + h + h) ≤ h := by
      have := cl_lip (t + h + h) (t + h)
      rw [cl_low a, sub_zero, abs_of_nonneg c0] at this
      have e : t + h + h - (t + h) = h := by ring
      rwa [e, abs_of_nonneg hh] at this
    have n := near_top (w := 1) (x := k * Real.pi * cl (t + h + h)) (W := k * Real.pi * h) (by norm_num) (by
      rw [abs_of_nonneg (mul_nonneg pk c0)]; exact mul_le_mul_of_nonneg_left c1 pk)
    rw [one_mul] at n
    have e : kc k (t + h + h) - 1 - 1 + 1 = -(1 - Real.cos (k * Real.pi * cl (t + h + h))) := by unfold kc; ring
    rw [e, abs_neg]; linarith
  · rcases le_total 1 (t + h) with b | b
    · have e1 : kc k (t + h) = Real.cos (k * Real.pi) := by unfold kc; rw [cl_high b, mul_one]
      have e2 : kc k (t + h + h) = Real.cos (k * Real.pi) := by unfold kc; rw [cl_high (by linarith), mul_one]
      rw [e1, e2]
      have c0 := cl_le_one t
      have c1 : 1 - cl t ≤ h := by
        have := cl_lip (t + h) t
        rw [cl_high b, abs_of_nonneg (by linarith)] at this
        have e : t + h - t = h := by ring
        rwa [e, abs_of_nonneg hh] at this
      have n := near_top (w := Real.cos (k * Real.pi)) (x := k * Real.pi * (cl t - 1)) (W := k * Real.pi * h) (Real.abs_cos_le_one _) (by
        rw [abs_mul, abs_of_nonneg pk, abs_of_nonpos (by linarith)]
        exact mul_le_mul_of_nonneg_left (by linarith) pk)
      have e : k * Real.pi + k * Real.pi * (cl t - 1) = k * Real.pi * cl t := by ring
      rw [← cos_shift_pi, e] at n
      have e' : Real.cos (k * Real.pi) - Real.cos (k * Real.pi) - Real.cos (k * Real.pi) + kc k t
          = -(Real.cos (k * Real.pi) - Real.cos (k * Real.pi * cl t)) := by unfold kc; ring
      rw [e', abs_neg]; linarith
    · have n1 := cut_near k (t := t + h + h) (h := h) (by linarith) (by linarith) hh
      have n2 := cut_near k (t := t) (h := h) (by linarith) (by linarith) hh
      have e1 : kc k (t + h) = Real.cos (k * Real.pi * (t + h)) := by unfold kc; rw [cl_mid a b]
      have c := cos_second (k * Real.pi * t) (k * Real.pi * h) (k * Real.pi * h)
      have e2 : k * Real.pi * t + k * Real.pi * h + k * Real.pi * h = k * Real.pi * (t + h + h) := by ring
      have e3 : k * Real.pi * t + k * Real.pi * h = k * Real.pi * (t + h) := by ring
      rw [e2, e3, abs_of_nonneg (mul_nonneg pk hh)] at c
      rw [e1]
      generalize Real.cos (k * Real.pi * (t + h + h)) = A at *
      generalize Real.cos (k * Real.pi * (t + h)) = B at *
      generalize Real.cos (k * Real.pi * t) = D at *
      have e4 : kc k (t + h + h) - B - B + kc k t = (kc k (t + h + h) - A) + (A - B - B + D) + (kc k t - D) := by ring
      rw [e4]
      have s1 := abs_add_le (kc k (t + h + h) - A + (A - B - B + D)) (kc k t - D)
      have s2 := abs_add_le (kc k (t + h + h) - A) (A - B - B + D)
      have e5 : k * Real.pi * h * (k * Real.pi * h) = (k * Real.pi * h) ^ 2 := by ring
      rw [e5] at c
      linarith

/-- The cut cosine of one of the variables.  All steps move this variable by 0 or by the same `h`. -/
theorem Sm_kc {k : ℕ} (hk : k ≤ 2) (l : Fin 4) {h : ℝ} (hh : 0 ≤ h) (hρ : h ≤ ρ) (hst : ∀ i, st i l = 0 ∨ st i l = h) :
    Sm st ρ 80 fun y => kc k (y l) := by
  have ρ0 : 0 ≤ ρ := hh.trans hρ
  have k2 : (k:ℝ) ≤ 2 := by exact_mod_cast hk
  have k0 : (0:ℝ) ≤ k := Nat.cast_nonneg k
  have pi0 := Real.pi_pos
  have pi4 := Real.pi_lt_d2
  have kp : k * Real.pi ≤ 6.3 := by nlinarith
  have kp0 : 0 ≤ k * Real.pi := by positivity
  refine ⟨fun y => kc_le _ _, fun y i => ?_, fun y i j => ?_⟩
  · have h1 := kc_lip k ((y + st i) l) (y l)
    have e : (y + st i) l - y l = st i l := by simp only [Pi.add_apply]; ring
    rw [e] at h1
    have h2 : |st i l| ≤ ρ := by
      rcases hst i with h3 | h3 <;> rw [h3]
      · simpa using ρ0
      · rwa [abs_of_nonneg hh]
    have h4 := mul_le_mul kp h2 (abs_nonneg _) (by norm_num)
    refine h1.trans (h4.trans ?_)
    linarith
  · have e1 : (y + st i + st j) l = y l + st i l + st j l := rfl
    have e2 : (y + st i) l = y l + st i l := rfl
    have e3 : (y + st j) l = y l + st j l := rfl
    rw [e1, e2, e3]
    rcases hst i with h1 | h1 <;> rcases hst j with h2 | h2 <;> rw [h1, h2]
    · simp only [add_zero, sub_self, zero_sub, neg_add_cancel, abs_zero]; positivity
    · have e4 : kc k (y l + 0 + h) - kc k (y l + 0) - kc k (y l + h) + kc k (y l) = 0 := by rw [add_zero]; ring
      rw [e4, abs_zero]; positivity
    · have e4 : kc k (y l + h + 0) - kc k (y l + h) - kc k (y l + 0) + kc k (y l) = 0 := by rw [add_zero, add_zero]; ring
      rw [e4, abs_zero]; positivity
    · refine (kc_second k (y l) hh).trans ?_
      have h3 : k * Real.pi * h ≤ 6.3 * ρ := mul_le_mul kp hρ hh (by norm_num)
      have h4 := pow_le_pow_left₀ (mul_nonneg kp0 hh) h3 2
      nlinarith [sq_nonneg ρ]

/-- `(1 - cos (2 π t)) / 2`, cut: the square of `sin (π t)`. -/
def ks (t : ℝ) : ℝ := (1 - kc 2 t) / 2
/-- `(1 - cos (π t)) / 2`, cut: from 0 to 1. -/
def kr (t : ℝ) : ℝ := (1 - kc 1 t) / 2

theorem Sm_half {G : (Fin 4 → ℝ) → ℝ} (h : Sm st ρ K G) (hρ : 0 ≤ ρ) (hK : 0 ≤ K) : Sm st ρ K fun y => (1 - G y) / 2 := by
  refine ⟨fun y => ?_, fun y i => ?_, fun y i j => ?_⟩
  · have := abs_le.1 (h.le y); rw [abs_le]; constructor <;> linarith [this.1, this.2]
  · have := abs_le.1 (h.d1 y i); have p := mul_nonneg hK hρ
    rw [abs_le]; constructor <;> linarith [this.1, this.2]
  · have := abs_le.1 (h.d2 y i j); have p := mul_nonneg hK (sq_nonneg ρ)
    rw [abs_le]; constructor <;> linarith [this.1, this.2]

/-! ### The coefficients of the map -/

/-- The coefficients of `1`, `H 2`, `H 3`, `H 2 * H 3`. -/
def Fv (a : Fin 4) (y : Fin 4 → ℝ) : ℝ :=
  ![kc 1 (y 1), ks (y 1) * Real.cos (y 3), ks (y 1) * Real.cos (y 2), ks (y 1) * (Real.sin (y 2) * Real.sin (y 3))] a

/-- The constant for the differences of the coefficients. -/
def KF : ℝ := 6 * (6 * 80 ^ 2) ^ 2

theorem Sm_Fv {h : ℝ} (hh : 0 ≤ h) (hρ : h ≤ ρ) (h1 : ∀ i, st i 1 = 0 ∨ st i 1 = h) (h2 : ∀ i, |st i 2| ≤ ρ)
    (h3 : ∀ i, |st i 3| ≤ ρ) (a : Fin 4) : Sm st ρ KF (Fv a) := by
  have ρ0 : 0 ≤ ρ := hh.trans hρ
  have c0 : Sm st ρ 80 fun y => kc 1 (y 1) := Sm_kc (by norm_num) 1 hh hρ h1
  have s0 : Sm st ρ 80 fun y => ks (y 1) := Sm_half (Sm_kc le_rfl 1 hh hρ h1) ρ0 (by norm_num)
  have c2 : Sm st ρ 80 fun y => Real.cos (y 2) := by
    have := Sm_cos (st := st) 2 0 ρ0 h2
    simp only [add_zero] at this
    exact this.mono ρ0 (by norm_num)
  have c3 : Sm st ρ 80 fun y => Real.cos (y 3) := by
    have := Sm_cos (st := st) 3 0 ρ0 h3
    simp only [add_zero] at this
    exact this.mono ρ0 (by norm_num)
  have t2 : Sm st ρ 80 fun y => Real.sin (y 2) := (Sm_sin (st := st) 2 ρ0 h2).mono ρ0 (by norm_num)
  have t3 : Sm st ρ 80 fun y => Real.sin (y 3) := (Sm_sin (st := st) 3 ρ0 h3).mono ρ0 (by norm_num)
  have k80 : (1:ℝ) ≤ 80 := by norm_num
  fin_cases a
  · exact c0.mono ρ0 (by unfold KF; norm_num)
  · exact (s0.mul c3 ρ0 k80).mono ρ0 (by unfold KF; norm_num)
  · exact (s0.mul c2 ρ0 k80).mono ρ0 (by unfold KF; norm_num)
  · have q := t2.mul t3 ρ0 k80
    have q' := (s0.mono ρ0 (by norm_num : (80:ℝ) ≤ 6 * 80 ^ 2)).mul q ρ0 (by norm_num)
    exact q'.mono ρ0 (by unfold KF; norm_num)

theorem Fv_low (y : Fin 4 → ℝ) : (17/20:ℝ) ^ 2 ≤ Fv 0 y ^ 2 + Fv 1 y ^ 2 + Fv 2 y ^ 2 + Fv 3 y ^ 2 := by
  have e0 : Fv 0 y = kc 1 (y 1) := rfl
  have e1 : Fv 1 y = ks (y 1) * Real.cos (y 3) := rfl
  have e2 : Fv 2 y = ks (y 1) * Real.cos (y 2) := rfl
  have e3 : Fv 3 y = ks (y 1) * (Real.sin (y 2) * Real.sin (y 3)) := rfl
  rw [e0, e1, e2, e3]
  have hs : ks (y 1) = 1 - kc 1 (y 1) ^ 2 := by
    unfold ks kc
    have e : ((2:ℕ):ℝ) * Real.pi * cl (y 1) = 2 * (((1:ℕ):ℝ) * Real.pi * cl (y 1)) := by push_cast; ring
    rw [e, Real.cos_two_mul]; ring
  have p2 := Real.sin_sq_add_cos_sq (y 2)
  have p3 := Real.sin_sq_add_cos_sq (y 3)
  generalize Real.sin (y 2) = a at *
  generalize Real.cos (y 2) = b at *
  generalize Real.sin (y 3) = c at *
  generalize Real.cos (y 3) = d at *
  generalize kc 1 (y 1) = z at *
  rw [hs]
  have h : z ^ 2 + ((1 - z ^ 2) * d) ^ 2 + ((1 - z ^ 2) * b) ^ 2 + ((1 - z ^ 2) * (a * c)) ^ 2
      = z ^ 2 + (1 - z ^ 2) ^ 2 * (1 + b ^ 2 * d ^ 2) := by
    have ea : a ^ 2 = 1 - b ^ 2 := by linarith
    have ec : c ^ 2 = 1 - d ^ 2 := by linarith
    have : ((1 - z ^ 2) * (a * c)) ^ 2 = (1 - z ^ 2) ^ 2 * (a ^ 2 * c ^ 2) := by ring
    rw [this, ea, ec]; ring
  rw [h]
  nlinarith [sq_nonneg (z ^ 2 - 1/2), mul_nonneg (sq_nonneg (1 - z ^ 2)) (mul_nonneg (sq_nonneg b) (sq_nonneg d))]

end YMR110sd
#print axioms YMR110sd.Sm_Fv
#print axioms YMR110sd.Fv_low
