import Numbers
/-!
# YM-R110xz: the errors are small when the coupling is weak, for any number `K` of copies

The generalization of `Numbers.lean` (YM-R110x) from 36 copies to `K` copies.  `b` is the bar, `l` the period with
`100 ((log b)² + 1) ≤ l ≤ C (log b)^q`, `m = exp ((log log b)²)` and `t = m b^(-1/2)` the threshold.  The sides of the boxes of
a cover are at most `K l`, whatever the cover is.

* `NumsK`: the list of the conditions that `PairLaplace.lean` uses;  `nums_evK`: they hold for all large `b`.

New against the old file: the radius `raK` is `7 K³ l⁶ rbK` (it was `15552 l⁶ rb`), and `mass` has a free constant `M`, because the
common factor of the weights of the sectors depends on the number of components of the group.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Pairs
open Filter
open YMR110x (KE NS mm Bas)

/-- A field without large plaquettes lies, up to a gauge transformation, so near to a flat field. -/
def rbK (K : ℕ) (Cf : ℝ) (kf l : ℕ) (t : ℝ) : ℝ := 2 * (Cf * ((K * l : ℕ) : ℝ) ^ kf * ((K : ℝ) * t))
/-- The radius of the gauge transformations in the lower bound for the average. -/
def raK (K : ℕ) (Cf : ℝ) (kf l : ℕ) (t : ℝ) : ℝ := 7 * (K : ℝ) ^ 3 * (l : ℝ) ^ 6 * rbK K Cf kf l t
/-- The radius in the upper bound for the average. -/
def rcK (K : ℕ) (Cn : ℝ) (kn l : ℕ) (t : ℝ) : ℝ := 2 * (Cn * ((K * l : ℕ) : ℝ) ^ kn * (5/2 * (t / 20))) + t / 20
/-- The logarithm of the rough bound for the Gaussian integrals. -/
def bigK (K : ℕ) (c0 c b : ℝ) (l : ℕ) : ℝ :=
  (K : ℝ) * (l : ℝ) ^ 4 * (6 * Real.log b + 31 + 4 * c ^ 2 + 12 * ((K * l : ℕ) : ℝ) ^ 2 + 3 * |Real.log c0|)

structure NumsK (K : ℕ) (η c0 Cf Cb Cn lam lin σ c θ M : ℝ) (kf kb kn l0 : ℕ) (b : ℝ) (l : ℕ) (t : ℝ) : Prop where
  b_one : 1 ≤ b
  b_card : (K : ℝ) ≤ b
  l_one : 1 ≤ l
  l_large : l0 ≤ l
  flat : Cf * ((K * l : ℕ) : ℝ) ^ kf * ((K : ℝ) * t) ≤ 1/2
  rad : 4 * (raK K Cf kf l t + rbK K Cf kf l t) ≤ 1/40
  rest : (l : ℝ) ^ 4 * b ^ (-(11/10) : ℝ) ≤ η
  loops : (l : ℝ) ^ 4 * (b * (c * t ^ 3 + c * t ^ 4) + 2 * mm b ^ θ * t ^ 2) ≤ η
  cubB : b / (2 * (K : ℝ)) * (KE σ c * ((K : ℝ) * (l : ℝ) ^ 4) * (4 * (raK K Cf kf l t + rbK K Cf kf l t)) ^ 3) ≤ η
  orbB : b / (2 * (K : ℝ)) * ((K : ℝ) * (l : ℝ) ^ 4 * (25200 * (raK K Cf kf l t + rbK K Cf kf l t) ^ 3)) ≤ η
  denB : (K : ℝ) * (l : ℝ) ^ 4 * raK K Cf kf l t ^ 2 ≤ η
  tailB : Real.exp (-(3/4) * (b / (2 * (K : ℝ))) * (4 / ((K * l : ℕ) : ℝ) ^ 2) ^ 2 * (raK K Cf kf l t / 2) ^ 2) *
    2 ^ (3 * (K * l ^ 4)) ≤ η
  stab : Cn * ((K * l : ℕ) : ℝ) ^ kn * (5/2 * (t / 20)) ≤ 1/2
  radD : rcK K Cn kn l t ≤ 1/40
  cubD : b / (2 * (K : ℝ)) * (KE σ c * ((K : ℝ) * (l : ℝ) ^ 4) * (t / 20) ^ 3) ≤ η
  orbD : b / (2 * (K : ℝ)) * ((K : ℝ) * (l : ℝ) ^ 4 * (25200 * rcK K Cn kn l t ^ 3)) ≤ η
  denD : 4 * ((K : ℝ) * (l : ℝ) ^ 4) * (t / 20) ^ 2 ≤ 4 * η
  tailD : Real.exp (-(3/4) * (b / (2 * (K : ℝ))) * (lam * (4 / ((K * l : ℕ) : ℝ) ^ 2)) * (t / 20) ^ 2) *
    2 ^ (12 * (K * l ^ 4)) ≤ η
  twist : Cb * ((K * l : ℕ) : ℝ) ^ kb * ((K : ℝ) * t) < 1
  gas : Real.exp ((l : ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ)))) - 1 ≤ 2
  far : bigK K c0 c b l + 22 ≤ b * (NS⁻¹ * (lin * t ^ 2))
  mass : 23 + M * (l : ℝ) ^ 4 + bigK K c0 c b l ≤ b / 2

theorem bigK_le {K : ℕ} {c0 c b : ℝ} {l : ℕ} (hl : 1 ≤ (l : ℝ)) (hb : 0 ≤ Real.log b) :
    bigK K c0 c b l ≤ (K : ℝ) * (37 + 12 * (K : ℝ) ^ 2 + 4 * c ^ 2 + 3 * |Real.log c0|) * (l : ℝ) ^ 6 * (1 + Real.log b) := by
  unfold bigK
  have h1 : (1 : ℝ) ≤ (l : ℝ) ^ 2 := one_le_pow₀ hl
  have h2 : 0 ≤ 4 * c ^ 2 + 3 * |Real.log c0| := by positivity
  have h3 : 6 * Real.log b + 31 + 4 * c ^ 2 + 12 * ((K * l : ℕ) : ℝ) ^ 2 + 3 * |Real.log c0| ≤
      (37 + 12 * (K : ℝ) ^ 2 + 4 * c ^ 2 + 3 * |Real.log c0|) * ((l : ℝ) ^ 2 * (1 + Real.log b)) := by
    push_cast
    set B := Real.log b
    set D := 4 * c ^ 2 + 3 * |Real.log c0| with hD
    set X := (l : ℝ) ^ 2 * (1 + B) with hX
    have h4 : (l : ℝ) ^ 2 ≤ X := by rw [hX]; exact le_mul_of_one_le_right (by positivity) (by linarith)
    have h5 : 1 ≤ X := h1.trans h4
    have h6 : B ≤ X := by
      calc B ≤ 1 * (1 + B) := by linarith
        _ ≤ X := by rw [hX]; exact mul_le_mul_of_nonneg_right h1 (by linarith)
    have h7 : D * 1 ≤ D * X := mul_le_mul_of_nonneg_left h5 h2
    have h8 : 12 * (K : ℝ) ^ 2 * (l : ℝ) ^ 2 ≤ 12 * (K : ℝ) ^ 2 * X := mul_le_mul_of_nonneg_left h4 (by positivity)
    calc 6 * B + 31 + 4 * c ^ 2 + 12 * ((K : ℝ) * l) ^ 2 + 3 * |Real.log c0|
        = 6 * B + 31 + D * 1 + 12 * (K : ℝ) ^ 2 * (l : ℝ) ^ 2 := by rw [hD]; ring
      _ ≤ 6 * X + 31 * X + D * X + 12 * (K : ℝ) ^ 2 * X := by linarith
      _ = (37 + 12 * (K : ℝ) ^ 2 + 4 * c ^ 2 + 3 * |Real.log c0|) * X := by rw [hD]; ring
  calc _ ≤ (K : ℝ) * (l : ℝ) ^ 4 * ((37 + 12 * (K : ℝ) ^ 2 + 4 * c ^ 2 + 3 * |Real.log c0|) * ((l : ℝ) ^ 2 * (1 + Real.log b))) :=
        mul_le_mul_of_nonneg_left h3 (by positivity)
    _ = _ := by ring

/-- `b / (2 K) * (K Y) = b / 2 * Y`. -/
theorem half_mul {b κ : ℝ} (h : κ ≠ 0) (Y : ℝ) : b / (2 * κ) * (κ * Y) = b / 2 * Y := by
  have h2 : 2 * κ ≠ 0 := mul_ne_zero two_ne_zero h
  rw [div_mul_eq_mul_div, div_mul_eq_mul_div, div_eq_div_iff h2 two_ne_zero]
  ring

theorem cK (K l k : ℕ) : ((K * l : ℕ) : ℝ) ^ k = (K : ℝ) ^ k * (l : ℝ) ^ k := by push_cast; rw [mul_pow]

theorem eBK (K : ℕ) (Cf : ℝ) (kf l : ℕ) (t : ℝ) :
    rbK K Cf kf l t = 2 * Cf * (K : ℝ) ^ (kf + 1) * (l : ℝ) ^ kf * t := by unfold rbK; rw [cK]; ring

theorem eCK (K : ℕ) (Cn : ℝ) (kn l : ℕ) (t : ℝ) :
    rcK K Cn kn l t = (Cn * (K : ℝ) ^ kn * (l : ℝ) ^ kn / 4 + 1/20) * t := by unfold rcK; rw [cK]; ring

section
variable {K : ℕ} {b m s t : ℝ} {l : ℕ} (hK : 1 ≤ (K : ℝ)) (H : Bas b m s t l)
include hK H

theorem B0K {Cf : ℝ} (hCf : 0 < Cf) (kf : ℕ) : 0 < rbK K Cf kf l t := by
  have h := H.t0
  have h1 : 0 < (l : ℝ) := by linarith [H.l1]
  have h2 : 0 < (K : ℝ) := by linarith
  rw [eBK]; positivity

theorem A0K {Cf : ℝ} (hCf : 0 < Cf) (kf : ℕ) : 0 < raK K Cf kf l t := by
  have h := B0K hK H hCf kf
  have h1 : 0 < (l : ℝ) := by linarith [H.l1]
  have h2 : 0 < (K : ℝ) := by linarith
  unfold raK; positivity

theorem hRK {Cf : ℝ} (hCf : 0 < Cf) (kf : ℕ) :
    raK K Cf kf l t + rbK K Cf kf l t ≤ 16 * Cf * (K : ℝ) ^ (kf + 4) * (l : ℝ) ^ (kf + 6) * t := by
  have h1 := B0K hK H hCf kf
  have h2 : 1 ≤ (K : ℝ) ^ 3 * (l : ℝ) ^ 6 := one_le_mul_of_one_le_of_one_le (one_le_pow₀ hK) (one_le_pow₀ H.l1)
  have h3 := mul_le_mul_of_nonneg_right h2 h1.le
  have h : raK K Cf kf l t + rbK K Cf kf l t ≤ 8 * ((K : ℝ) ^ 3 * (l : ℝ) ^ 6) * rbK K Cf kf l t := by
    unfold raK; linarith
  refine h.trans (le_of_eq ?_)
  rw [eBK]; ring

theorem C0K {Cn : ℝ} (hCn : 0 ≤ Cn) (kn : ℕ) : 0 < rcK K Cn kn l t := by
  have h := H.t0
  have h2 : 0 < (K : ℝ) := by linarith
  rw [eCK]; positivity

theorem hCK {Cn : ℝ} (hCn : 0 ≤ Cn) (kn : ℕ) : rcK K Cn kn l t ≤ (Cn * (K : ℝ) ^ kn / 4 + 1/20) * (l : ℝ) ^ kn * t := by
  have lk : 1 ≤ (l : ℝ) ^ kn := one_le_pow₀ H.l1
  rw [eCK]
  refine mul_le_mul_of_nonneg_right ?_ H.t0.le
  linarith

omit hK in
theorem denK {η D R : ℝ} {j : ℕ} (R0 : 0 ≤ R) (hR : R ≤ D * (l : ℝ) ^ j * t)
    (h : (K : ℝ) * D ^ 2 * (l : ℝ) ^ (2 * j + 4) * m ^ 2 * s ≤ η) : (K : ℝ) * (l : ℝ) ^ 4 * R ^ 2 ≤ η := by
  refine le_trans ?_ h
  calc _ ≤ (K : ℝ) * (l : ℝ) ^ 4 * (D * (l : ℝ) ^ j * t) ^ 2 := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ R0 hR 2) (by positivity)
    _ = (K : ℝ) * D ^ 2 * (l : ℝ) ^ (2 * j + 4) * t ^ 2 := by ring
    _ ≤ (K : ℝ) * D ^ 2 * (l : ℝ) ^ (2 * j + 4) * (m ^ 2 * s) := mul_le_mul_of_nonneg_left H.t2 (by positivity)
    _ = _ := by ring

theorem tailBK {η Cf B : ℝ} (kf : ℕ) (hη : 0 < η) (hCf : 0 < Cf) (hB : 0 ≤ B)
    (h : (3 * (K : ℝ) + |Real.log η|) * (l : ℝ) ^ 4 * (1 + B) ≤ 294 * Cf ^ 2 * m) :
    Real.exp (-(3/4) * (b / (2 * (K : ℝ))) * (4 / ((K * l : ℕ) : ℝ) ^ 2) ^ 2 * (raK K Cf kf l t / 2) ^ 2) *
      2 ^ (3 * (K * l ^ 4)) ≤ η := by
  have l1 := H.l1
  have l0 : (l : ℝ) ≠ 0 := (by linarith : (0 : ℝ) < l).ne'
  have k0 : (K : ℝ) ≠ 0 := (by linarith : (0 : ℝ) < K).ne'
  have b0 := H.b0
  have t0 := H.t0
  have e : -(3/4) * (b / (2 * (K : ℝ))) * (4 / ((K * l : ℕ) : ℝ) ^ 2) ^ 2 * (raK K Cf kf l t / 2) ^ 2 =
      -(147/2 * (K : ℝ) * b * (l : ℝ) ^ 8 * rbK K Cf kf l t ^ 2) := by
    unfold raK; push_cast; field_simp <;> ring
  rw [e]
  refine YMR110x.tail_small hη ?_
  have a1 : 2 * Cf * t ≤ rbK K Cf kf l t := by
    have a2 : 1 ≤ (K : ℝ) ^ (kf + 1) * (l : ℝ) ^ kf := one_le_mul_of_one_le_of_one_le (one_le_pow₀ hK) (one_le_pow₀ l1)
    have a3 := mul_le_mul_of_nonneg_left a2 (by positivity : 0 ≤ 2 * Cf * t)
    rw [eBK]
    calc 2 * Cf * t = 2 * Cf * t * 1 := (mul_one _).symm
      _ ≤ 2 * Cf * t * ((K : ℝ) ^ (kf + 1) * (l : ℝ) ^ kf) := a3
      _ = _ := by ring
  have a2 : (2 * Cf * t) ^ 2 ≤ rbK K Cf kf l t ^ 2 := pow_le_pow_left₀ (by positivity) a1 2
  have a3 : 1 ≤ (K : ℝ) * (l : ℝ) ^ 8 := one_le_mul_of_one_le_of_one_le hK (one_le_pow₀ l1)
  have a4 : 294 * Cf ^ 2 * m ^ 2 ≤ 147/2 * (K : ℝ) * b * (l : ℝ) ^ 8 * rbK K Cf kf l t ^ 2 := by
    calc 294 * Cf ^ 2 * m ^ 2 = 147/2 * b * 1 * (2 * Cf * t) ^ 2 := by rw [← H.bt2]; ring
      _ ≤ 147/2 * b * ((K : ℝ) * (l : ℝ) ^ 8) * rbK K Cf kf l t ^ 2 :=
          mul_le_mul (mul_le_mul_of_nonneg_left a3 (by positivity)) a2 (by positivity) (by positivity)
      _ = _ := by ring
  refine le_trans ?_ a4
  have a5 : 294 * Cf ^ 2 * m ≤ 294 * Cf ^ 2 * m ^ 2 := mul_le_mul_of_nonneg_left H.m2 (by positivity)
  refine le_trans ?_ (h.trans a5)
  push_cast
  have a6 := abs_nonneg (Real.log η)
  have l4 : 1 ≤ (l : ℝ) ^ 4 := one_le_pow₀ l1
  have a7 : (3 * (K : ℝ) + |Real.log η|) * (l : ℝ) ^ 4 ≤ (3 * (K : ℝ) + |Real.log η|) * (l : ℝ) ^ 4 * (1 + B) :=
    le_mul_of_one_le_right (by positivity) (by linarith)
  have a8 := mul_le_mul_of_nonneg_left l4 a6
  linarith

theorem tailDK {η lam B : ℝ} (hη : 0 < η) (hlam : 0 < lam) (hB : 0 ≤ B)
    (h : (12 * (K : ℝ) + |Real.log η|) * (l : ℝ) ^ 6 * (1 + B) ≤ 3 * lam / (800 * (K : ℝ) ^ 3) * m) :
    Real.exp (-(3/4) * (b / (2 * (K : ℝ))) * (lam * (4 / ((K * l : ℕ) : ℝ) ^ 2)) * (t / 20) ^ 2) *
      2 ^ (12 * (K * l ^ 4)) ≤ η := by
  have l1 := H.l1
  have l0' : 0 < (l : ℝ) := by linarith
  have k0' : 0 < (K : ℝ) := by linarith
  have l0 := l0'.ne'
  have k0 := k0'.ne'
  have e : -(3/4) * (b / (2 * (K : ℝ))) * (lam * (4 / ((K * l : ℕ) : ℝ) ^ 2)) * (t / 20) ^ 2 =
      -(3 * lam / (800 * (K : ℝ) ^ 3) * (b * t ^ 2) / (l : ℝ) ^ 2) := by
    push_cast; field_simp <;> ring
  rw [e, H.bt2]
  refine YMR110x.tail_small hη ?_
  rw [le_div_iff₀ (by positivity)]
  have a5 : 3 * lam / (800 * (K : ℝ) ^ 3) * m ≤ 3 * lam / (800 * (K : ℝ) ^ 3) * m ^ 2 :=
    mul_le_mul_of_nonneg_left H.m2 (by positivity)
  refine le_trans ?_ (h.trans a5)
  push_cast
  have a6 := abs_nonneg (Real.log η)
  have a7 : (12 * (K : ℝ) + |Real.log η|) * (l : ℝ) ^ 6 ≤ (12 * (K : ℝ) + |Real.log η|) * (l : ℝ) ^ 6 * (1 + B) :=
    le_mul_of_one_le_right (by positivity) (by linarith)
  have a8 : (l : ℝ) ^ 2 ≤ (l : ℝ) ^ 6 := pow_le_pow_right₀ l1 (by norm_num)
  have a9 := mul_le_mul_of_nonneg_left a8 a6
  calc _ = 12 * (K : ℝ) * (l : ℝ) ^ 6 + |Real.log η| * (l : ℝ) ^ 2 := by ring
    _ ≤ (12 * (K : ℝ) + |Real.log η|) * (l : ℝ) ^ 6 := by linarith
    _ ≤ _ := a7

omit hK in
theorem massK {K' M B X : ℝ} (hB : 0 ≤ B) (hX : X ≤ K' * (l : ℝ) ^ 6 * (1 + B))
    (h : (K' + 23 + |M|) * (l : ℝ) ^ 6 * (1 + B) ≤ 1/2 * m) (hm : m ≤ b) : 23 + M * (l : ℝ) ^ 4 + X ≤ b / 2 := by
  have l6 : 1 ≤ (l : ℝ) ^ 6 := one_le_pow₀ H.l1
  have l46 : (l : ℝ) ^ 4 ≤ (l : ℝ) ^ 6 := pow_le_pow_right₀ H.l1 (by norm_num)
  have a1 : (l : ℝ) ^ 6 ≤ (l : ℝ) ^ 6 * (1 + B) := le_mul_of_one_le_right (by positivity) (by linarith)
  have a2 : M * (l : ℝ) ^ 4 ≤ |M| * ((l : ℝ) ^ 6 * (1 + B)) := by
    calc M * (l : ℝ) ^ 4 ≤ |M| * (l : ℝ) ^ 4 := mul_le_mul_of_nonneg_right (le_abs_self M) (by positivity)
      _ ≤ |M| * ((l : ℝ) ^ 6 * (1 + B)) := mul_le_mul_of_nonneg_left (l46.trans a1) (abs_nonneg M)
  have a3 : (K' + 23 + |M|) * (l : ℝ) ^ 6 * (1 + B) =
      K' * (l : ℝ) ^ 6 * (1 + B) + 23 * ((l : ℝ) ^ 6 * (1 + B)) + |M| * ((l : ℝ) ^ 6 * (1 + B)) := by ring
  rw [a3] at h
  linarith
end

variable {η c0 Cf Cb Cn lam lin σ c θ M Cq : ℝ} {K kf kb kn l0 q : ℕ}

/-- The conditions that concern the upper bound. -/
theorem evBK (hK : 1 ≤ (K : ℝ)) (hη : 0 < η) (hCf : 0 < Cf) (hσ : 0 < σ) (hc : 0 ≤ c) : ∀ᶠ b in atTop, ∀ l : ℕ,
    100 * ((Real.log b) ^ 2 + 1) ≤ (l : ℝ) → (l : ℝ) ≤ Cq * Real.log b ^ q → ∀ t, t = mm b * (√b)⁻¹ →
      4 * (raK K Cf kf l t + rbK K Cf kf l t) ≤ 1/40 ∧
      b / (2 * (K : ℝ)) * (KE σ c * ((K : ℝ) * (l : ℝ) ^ 4) * (4 * (raK K Cf kf l t + rbK K Cf kf l t)) ^ 3) ≤ η ∧
      b / (2 * (K : ℝ)) * ((K : ℝ) * (l : ℝ) ^ 4 * (25200 * (raK K Cf kf l t + rbK K Cf kf l t) ^ 3)) ≤ η ∧
      (K : ℝ) * (l : ℝ) ^ 4 * raK K Cf kf l t ^ 2 ≤ η ∧
      Real.exp (-(3/4) * (b / (2 * (K : ℝ))) * (4 / ((K * l : ℕ) : ℝ) ^ 2) ^ 2 * (raK K Cf kf l t / 2) ^ 2) *
        2 ^ (3 * (K * l ^ 4)) ≤ η := by
  have hKE := YMR110x.KE_nonneg hσ hc
  have k0 : (K : ℝ) ≠ 0 := (by linarith : (0 : ℝ) < K).ne'
  filter_upwards [YMR110x.ev_small Cq (16 * Cf * (K : ℝ) ^ (kf + 4)) (1/160) q (kf + 6) 1 (by norm_num),
    YMR110x.ev_small Cq (32 * KE σ c * (16 * Cf * (K : ℝ) ^ (kf + 4)) ^ 3) η q (3 * (kf + 6) + 4) 3 hη,
    YMR110x.ev_small Cq (12600 * (16 * Cf * (K : ℝ) ^ (kf + 4)) ^ 3) η q (3 * (kf + 6) + 4) 3 hη,
    YMR110x.ev_small Cq ((K : ℝ) * (16 * Cf * (K : ℝ) ^ (kf + 4)) ^ 2) η q (2 * (kf + 6) + 4) 2 hη,
    YMR110x.ev_large Cq (3 * (K : ℝ) + |Real.log η|) (294 * Cf ^ 2) q 4 (by positivity),
    eventually_ge_atTop (1 : ℝ)] with b h1 h4 h5 h6 h7 h19 l hl0 hl t ht
  have H := YMR110x.bas_of h19 hl0
  rw [← ht] at H
  have hR := hRK hK H hCf kf
  have A0 := A0K hK H hCf kf
  have B0 := B0K hK H hCf kf
  have hlog : 0 ≤ Real.log b := Real.log_nonneg h19
  have R0 : 0 ≤ raK K Cf kf l t + rbK K Cf kf l t := by linarith
  refine ⟨?_, H.cub (K := 32 * KE σ c) (by positivity) R0 hR ?_ (h4 l hl), H.cub (K := 12600) (by norm_num) R0 hR ?_ (h5 l hl),
    denK H A0.le (by linarith) (h6 l hl), tailBK hK H kf hη hCf hlog (h7 l hl)⟩
  · have e1 : 16 * Cf * (K : ℝ) ^ (kf + 4) * (l : ℝ) ^ (kf + 6) * mm b ^ 1 * (√b)⁻¹ =
        16 * Cf * (K : ℝ) ^ (kf + 4) * (l : ℝ) ^ (kf + 6) * t := by rw [ht]; ring
    have h1' := h1 l hl
    rw [e1] at h1'
    linarith
  · have e2 : KE σ c * ((K : ℝ) * (l : ℝ) ^ 4) * (4 * (raK K Cf kf l t + rbK K Cf kf l t)) ^ 3 =
        (K : ℝ) * (KE σ c * (l : ℝ) ^ 4 * (4 * (raK K Cf kf l t + rbK K Cf kf l t)) ^ 3) := by ring
    rw [e2, half_mul k0]; ring
  · have e3 : (K : ℝ) * (l : ℝ) ^ 4 * (25200 * (raK K Cf kf l t + rbK K Cf kf l t) ^ 3) =
        (K : ℝ) * ((l : ℝ) ^ 4 * (25200 * (raK K Cf kf l t + rbK K Cf kf l t) ^ 3)) := by ring
    rw [e3, half_mul k0]; ring

/-- The conditions that concern the lower bound. -/
theorem evDK (hK : 1 ≤ (K : ℝ)) (hη : 0 < η) (hCn : 0 ≤ Cn) (hlam : 0 < lam) (hσ : 0 < σ) (hc : 0 ≤ c) : ∀ᶠ b in atTop, ∀ l : ℕ,
    100 * ((Real.log b) ^ 2 + 1) ≤ (l : ℝ) → (l : ℝ) ≤ Cq * Real.log b ^ q → ∀ t, t = mm b * (√b)⁻¹ → rcK K Cn kn l t ≤ 1/40 ∧
      b / (2 * (K : ℝ)) * (KE σ c * ((K : ℝ) * (l : ℝ) ^ 4) * (t / 20) ^ 3) ≤ η ∧
      b / (2 * (K : ℝ)) * ((K : ℝ) * (l : ℝ) ^ 4 * (25200 * rcK K Cn kn l t ^ 3)) ≤ η ∧
      4 * ((K : ℝ) * (l : ℝ) ^ 4) * (t / 20) ^ 2 ≤ 4 * η ∧
      Real.exp (-(3/4) * (b / (2 * (K : ℝ))) * (lam * (4 / ((K * l : ℕ) : ℝ) ^ 2)) * (t / 20) ^ 2) *
        2 ^ (12 * (K * l ^ 4)) ≤ η := by
  have hKE := YMR110x.KE_nonneg hσ hc
  have k0' : 0 < (K : ℝ) := by linarith
  have k0 := k0'.ne'
  filter_upwards [YMR110x.ev_small Cq (Cn * (K : ℝ) ^ kn / 4 + 1/20) (1/40) q kn 1 (by norm_num),
    YMR110x.ev_small Cq (KE σ c / 16000) η q 4 3 hη,
    YMR110x.ev_small Cq (12600 * (Cn * (K : ℝ) ^ kn / 4 + 1/20) ^ 3) η q (3 * kn + 4) 3 hη,
    YMR110x.ev_small Cq ((K : ℝ) / 100) (4 * η) q 4 2 (by positivity),
    YMR110x.ev_large Cq (12 * (K : ℝ) + |Real.log η|) (3 * lam / (800 * (K : ℝ) ^ 3)) q 6 (by positivity),
    eventually_ge_atTop (1 : ℝ)] with b h8 h9 h10 h11 h12 h19 l hl0 hl t ht
  have H := YMR110x.bas_of h19 hl0
  rw [← ht] at H
  have hC := hCK hK H hCn kn
  have C0 := C0K hK H hCn kn
  have hlog : 0 ≤ Real.log b := Real.log_nonneg h19
  refine ⟨?_, ?_, H.cub (K := 12600) (by norm_num) C0.le hC ?_ (h10 l hl), ?_, tailDK hK H hη hlam hlog (h12 l hl)⟩
  · have e8 : (Cn * (K : ℝ) ^ kn / 4 + 1/20) * (l : ℝ) ^ kn * mm b ^ 1 * (√b)⁻¹ =
        (Cn * (K : ℝ) ^ kn / 4 + 1/20) * (l : ℝ) ^ kn * t := by rw [ht]; ring
    have h8' := h8 l hl
    rw [e8] at h8'
    exact hC.trans h8'
  · have e2 : KE σ c * ((K : ℝ) * (l : ℝ) ^ 4) * (t / 20) ^ 3 = (K : ℝ) * (KE σ c * (l : ℝ) ^ 4 * (t / 20) ^ 3) := by ring
    refine le_trans (le_of_eq ?_) (h9 l hl)
    rw [e2, half_mul k0]
    calc _ = KE σ c / 16000 * (l : ℝ) ^ 4 * (b * t ^ 3) := by ring
      _ = _ := by rw [H.bt3]; ring
  · have e3 : (K : ℝ) * (l : ℝ) ^ 4 * (25200 * rcK K Cn kn l t ^ 3) = (K : ℝ) * ((l : ℝ) ^ 4 * (25200 * rcK K Cn kn l t ^ 3)) := by ring
    rw [e3, half_mul k0]; ring
  · refine le_trans ?_ (h11 l hl)
    calc _ = (K : ℝ) / 100 * (l : ℝ) ^ 4 * t ^ 2 := by ring
      _ ≤ (K : ℝ) / 100 * (l : ℝ) ^ 4 * (mm b ^ 2 * (√b)⁻¹) := mul_le_mul_of_nonneg_left H.t2 (by positivity)
      _ = _ := by ring

/-- The conditions about the density, the large plaquettes and the total mass. -/
theorem evFK (hη : 0 < η) (hlin : 0 < lin) (hc : 0 ≤ c) (hθ1 : θ ≤ 1) : ∀ᶠ b in atTop, ∀ l : ℕ,
    100 * ((Real.log b) ^ 2 + 1) ≤ (l : ℝ) → (l : ℝ) ≤ Cq * Real.log b ^ q → ∀ t, t = mm b * (√b)⁻¹ → l0 ≤ l ∧
      (l : ℝ) ^ 4 * b ^ (-(11/10) : ℝ) ≤ η ∧ (l : ℝ) ^ 4 * (b * (c * t ^ 3 + c * t ^ 4) + 2 * mm b ^ θ * t ^ 2) ≤ η ∧
      Cb * ((K * l : ℕ) : ℝ) ^ kb * ((K : ℝ) * t) < 1 ∧ Real.exp ((l : ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ)))) - 1 ≤ 2 ∧
      bigK K c0 c b l + 22 ≤ b * (NS⁻¹ * (lin * t ^ 2)) ∧ 23 + M * (l : ℝ) ^ 4 + bigK K c0 c b l ≤ b / 2 := by
  have hN := YMR110x.NS_pos
  filter_upwards [YMR110x.ev_small Cq 1 η q 4 0 hη, YMR110x.ev_small Cq (2 * c + 2) η q 4 4 hη,
    YMR110x.ev_small Cq (Cb * (K : ℝ) ^ (kb + 1)) (1/2) q kb 1 (by norm_num), YMR110x.ev_gas Cq 1 1 (1/5) q 4 one_pos (by norm_num),
    YMR110x.ev_large Cq ((K : ℝ) * (37 + 12 * (K : ℝ) ^ 2 + 4 * c ^ 2 + 3 * |Real.log c0|) + 22) (NS⁻¹ * lin) q 6 (by positivity),
    YMR110x.ev_large Cq ((K : ℝ) * (37 + 12 * (K : ℝ) ^ 2 + 4 * c ^ 2 + 3 * |Real.log c0|) + 23 + |M|) (1/2) q 6 (by norm_num),
    YMR110x.ev_small Cq 1 1 q 0 1 one_pos, Real.tendsto_log_atTop.eventually_ge_atTop (l0 : ℝ), eventually_ge_atTop (1 : ℝ)]
    with b h2 h3 h13 h14 h15 h16 h17 h18 h19 l hl0 hl t ht
  have H := YMR110x.bas_of h19 hl0
  rw [← ht] at H
  have hlog : 0 ≤ Real.log b := Real.log_nonneg h19
  have hbig := bigK_le (K := K) (c0 := c0) (c := c) H.l1 hlog
  refine ⟨?_, H.rest rfl (h2 l hl), H.loops hc hθ1 (h3 l hl), ?_, ?_, ?_, massK H hlog hbig (h16 l hl) (H.m_le_b (h17 l hl))⟩
  · have h : (l0 : ℝ) ≤ l := by nlinarith [sq_nonneg (Real.log b - 1)]
    exact_mod_cast h
  · have e : Cb * ((K * l : ℕ) : ℝ) ^ kb * ((K : ℝ) * t) = Cb * (K : ℝ) ^ (kb + 1) * (l : ℝ) ^ kb * mm b ^ 1 * (√b)⁻¹ := by
      rw [cK, ht]; ring
    rw [e]; linarith [h13 l hl]
  · have h14' := h14 l hl
    rw [one_mul] at h14'
    have := Real.exp_le_exp.2 h14'
    linarith [Real.exp_one_lt_d9]
  · have e : b * (NS⁻¹ * (lin * t ^ 2)) = NS⁻¹ * lin * (b * t ^ 2) := by ring
    rw [e, H.bt2]
    exact H.far (by positivity) hlog hbig (h15 l hl)

/-- **All conditions hold for large `b`.** -/
theorem nums_evK (hK : 1 ≤ (K : ℝ)) (hη : 0 < η) (hCf : 0 < Cf) (hCn : 0 ≤ Cn) (hlam : 0 < lam) (hlin : 0 < lin) (hσ : 0 < σ)
    (hc : 0 ≤ c) (hθ1 : θ ≤ 1) :
    ∀ᶠ b in atTop, ∀ l : ℕ, 100 * ((Real.log b) ^ 2 + 1) ≤ (l : ℝ) → (l : ℝ) ≤ Cq * Real.log b ^ q →
      NumsK K η c0 Cf Cb Cn lam lin σ c θ M kf kb kn l0 b l (mm b * (√b)⁻¹) := by
  filter_upwards [evBK (Cq := Cq) (q := q) (kf := kf) hK hη hCf hσ hc, evDK (Cq := Cq) (q := q) (kn := kn) hK hη hCn hlam hσ hc,
    evFK (K := K) (c0 := c0) (Cb := Cb) (Cq := Cq) (kb := kb) (l0 := l0) (q := q) (M := M) hη hlin hc hθ1,
    eventually_ge_atTop (1 : ℝ), eventually_ge_atTop (K : ℝ)] with b h1 h2 h3 h19 h20 l hl0 hl
  have H := YMR110x.bas_of h19 hl0
  obtain ⟨p1, p2, p3, p4, p5⟩ := h1 l hl0 hl _ rfl
  obtain ⟨q1, q2, q3, q4, q5⟩ := h2 l hl0 hl _ rfl
  obtain ⟨r1, r2, r3, r4, r5, r6, r7⟩ := h3 l hl0 hl _ rfl
  have A0 := A0K hK H hCf kf
  have t0 := H.t0
  refine ⟨h19, h20, by exact_mod_cast H.l1, r1, ?_, p1, r2, r3, p2, p3, p4, p5, ?_, q1, q2, q3, q4, q5, r4, r5, r6, r7⟩
  · have h : 2 * (Cf * ((K * l : ℕ) : ℝ) ^ kf * ((K : ℝ) * (mm b * (√b)⁻¹))) = rbK K Cf kf l (mm b * (√b)⁻¹) := rfl
    linarith
  · have h : 2 * (Cn * ((K * l : ℕ) : ℝ) ^ kn * (5/2 * (mm b * (√b)⁻¹ / 20))) + mm b * (√b)⁻¹ / 20 =
        rcK K Cn kn l (mm b * (√b)⁻¹) := rfl
    linarith
end YM.Pairs
#print axioms YM.Pairs.nums_evK
