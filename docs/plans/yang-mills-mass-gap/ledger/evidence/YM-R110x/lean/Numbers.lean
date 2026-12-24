import Limit
import Expand
/-!
# YM-R110x, for Section 6: the errors are small when the coupling is weak

`b` is the bar, `l` the period with `100 ((log b)² + 1) ≤ l ≤ C (log b)^q`, `m = exp ((log log b)²)` and `t = m b^(-1/2)` the threshold.

* `Nums`: the list of the conditions that `Laplace.lean` uses;
* `nums_ev`: they hold for all large `b`.  The three limits are those of `Limit.lean` (YM-R110xf).
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YMR110x
open Filter

/-- `exp ((log log b)²)`. -/
def mm (b : ℝ) : ℝ := Real.exp ((Real.log (Real.log b)) ^ 2)
/-- A field without large plaquettes lies, up to a gauge transformation, so near to a flat field. -/
def rb (Cf : ℝ) (kf l : ℕ) (t : ℝ) : ℝ := 2 * (Cf * ((6 * l : ℕ) : ℝ) ^ kf * (5 * t))
/-- The radius of the gauge transformations in the lower bound for the average. -/
def ra (Cf : ℝ) (kf l : ℕ) (t : ℝ) : ℝ := 15552 * (l:ℝ) ^ 6 * rb Cf kf l t
/-- The radius in the upper bound for the average. -/
def rc (Cn : ℝ) (kn l : ℕ) (t : ℝ) : ℝ := 2 * (Cn * ((6 * l : ℕ) : ℝ) ^ kn * (5/2 * (t / 20))) + t / 20
/-- The logarithm of the rough bound for the Gaussian integrals. -/
def big (c0 c b : ℝ) (l : ℕ) : ℝ :=
  36 * (l:ℝ) ^ 4 * (6 * Real.log b + 7 + 4 * c ^ 2 + 12 * ((6 * l : ℕ) : ℝ) ^ 2 + 3 * |Real.log c0|)

structure Nums (η c0 Cf Cb Cn lam lin σ c θ : ℝ) (kf kb kn l0 : ℕ) (b : ℝ) (l : ℕ) (t : ℝ) : Prop where
  b_one : 1 ≤ b
  l_one : 1 ≤ l
  l_large : l0 ≤ l
  flat : Cf * ((6 * l : ℕ) : ℝ) ^ kf * (5 * t) ≤ 1/2
  rad : 4 * (ra Cf kf l t + rb Cf kf l t) ≤ 1/40
  rest : (l:ℝ) ^ 4 * b ^ (-(11/10) : ℝ) ≤ η
  loops : (l:ℝ) ^ 4 * (b * (c * t ^ 3 + c * t ^ 4) + 2 * mm b ^ θ * t ^ 2) ≤ η
  cubB : b / 72 * (KE σ c * (36 * (l:ℝ) ^ 4) * (4 * (ra Cf kf l t + rb Cf kf l t)) ^ 3) ≤ η
  orbB : b / 72 * (36 * (l:ℝ) ^ 4 * (25200 * (ra Cf kf l t + rb Cf kf l t) ^ 3)) ≤ η
  denB : 36 * (l:ℝ) ^ 4 * ra Cf kf l t ^ 2 ≤ η
  tailB : Real.exp (-(3/4) * (b / 72) * (4 / ((6 * l : ℕ) : ℝ) ^ 2) ^ 2 * (ra Cf kf l t / 2) ^ 2) * 2 ^ (3 * (36 * l ^ 4)) ≤ η
  stab : Cn * ((6 * l : ℕ) : ℝ) ^ kn * (5/2 * (t / 20)) ≤ 1/2
  radD : rc Cn kn l t ≤ 1/40
  cubD : b / 72 * (KE σ c * (36 * (l:ℝ) ^ 4) * (t / 20) ^ 3) ≤ η
  orbD : b / 72 * (36 * (l:ℝ) ^ 4 * (25200 * rc Cn kn l t ^ 3)) ≤ η
  denD : 4 * (36 * (l:ℝ) ^ 4) * (t / 20) ^ 2 ≤ 4 * η
  tailD : Real.exp (-(3/4) * (b / 72) * (lam * (4 / ((6 * l : ℕ) : ℝ) ^ 2)) * (t / 20) ^ 2) * 2 ^ (12 * (36 * l ^ 4)) ≤ η
  twist : Cb * ((6 * l : ℕ) : ℝ) ^ kb * (5 * t) < 1
  gas : Real.exp ((l:ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ)))) - 1 ≤ 2
  far : big c0 c b l + 22 ≤ b * (NS⁻¹ * (lin * t ^ 2))
  mass : 23 + 29 * (l:ℝ) ^ 4 + big c0 c b l ≤ b / 2

/-! ### The limits, for all large b -/
theorem ev_small (C K ε : ℝ) (q k m : ℕ) (hε : 0 < ε) : ∀ᶠ b in atTop, ∀ l : ℕ, (l:ℝ) ≤ C * Real.log b ^ q →
    K * (l:ℝ) ^ k * mm b ^ m * (√b)⁻¹ ≤ ε := by
  obtain ⟨b0, h⟩ := lim_small C K ε q k m hε
  filter_upwards [eventually_ge_atTop b0] with b hb l hl
  exact h b hb l (Nat.cast_nonneg l) hl
theorem ev_large (C K ε : ℝ) (q k : ℕ) (hε : 0 < ε) : ∀ᶠ b in atTop, ∀ l : ℕ, (l:ℝ) ≤ C * Real.log b ^ q →
    K * (l:ℝ) ^ k * (1 + Real.log b) ≤ ε * mm b := by
  obtain ⟨b0, h⟩ := lim_large C K ε q k hε
  filter_upwards [eventually_ge_atTop b0] with b hb l hl
  exact h b hb l (Nat.cast_nonneg l) hl
theorem ev_gas (C K ε a : ℝ) (q k : ℕ) (hε : 0 < ε) (ha : 0 < a) : ∀ᶠ b in atTop, ∀ l : ℕ, (l:ℝ) ≤ C * Real.log b ^ q →
    K * (l:ℝ) ^ k * Real.exp (-(mm b ^ a)) ≤ ε := by
  obtain ⟨b0, h⟩ := lim_gas C K ε a q k hε ha
  filter_upwards [eventually_ge_atTop b0] with b hb l hl
  exact h b hb l (Nat.cast_nonneg l) hl

theorem tail_small {X η : ℝ} {N : ℕ} (hη : 0 < η) (h : (N:ℝ) + |Real.log η| ≤ X) : Real.exp (-X) * 2 ^ N ≤ η := by
  have h1 : (2:ℝ) ^ N ≤ Real.exp N := by
    have h2 : (2:ℝ) ≤ Real.exp 1 := by linarith [Real.exp_one_gt_d9]
    calc (2:ℝ) ^ N ≤ Real.exp 1 ^ N := pow_le_pow_left₀ (by norm_num) h2 N
      _ = Real.exp N := by rw [← Real.exp_nat_mul, mul_one]
  calc Real.exp (-X) * 2 ^ N ≤ Real.exp (-X) * Real.exp N := mul_le_mul_of_nonneg_left h1 (Real.exp_pos _).le
    _ = Real.exp (-X + N) := (Real.exp_add _ _).symm
    _ ≤ Real.exp (Real.log η) := Real.exp_le_exp.2 (by linarith [neg_abs_le (Real.log η)])
    _ = η := Real.exp_log hη

theorem KE_nonneg {σ c : ℝ} (hσ : 0 < σ) (hc : 0 ≤ c) : 0 ≤ KE σ c := by unfold KE KR1; positivity

theorem big_le {c0 c b : ℝ} {l : ℕ} (hl : 1 ≤ (l:ℝ)) (hb : 0 ≤ Real.log b) :
    big c0 c b l ≤ 36 * (445 + 4 * c ^ 2 + 3 * |Real.log c0|) * (l:ℝ) ^ 6 * (1 + Real.log b) := by
  unfold big
  have h1 : (1:ℝ) ≤ (l:ℝ) ^ 2 := one_le_pow₀ hl
  have h2 : 0 ≤ 4 * c ^ 2 + 3 * |Real.log c0| := by positivity
  have h3 : 6 * Real.log b + 7 + 4 * c ^ 2 + 12 * ((6 * l : ℕ) : ℝ) ^ 2 + 3 * |Real.log c0| ≤
      (445 + 4 * c ^ 2 + 3 * |Real.log c0|) * (l:ℝ) ^ 2 * (1 + Real.log b) := by
    push_cast
    set B := Real.log b
    set D := 4 * c ^ 2 + 3 * |Real.log c0| with hD
    have e : (445 + 4 * c ^ 2 + 3 * |Real.log c0|) * (l:ℝ) ^ 2 * (1 + B) = (445 + D) * ((l:ℝ) ^ 2 * (1 + B)) := by rw [hD]; ring
    rw [e]
    have h4 : (l:ℝ) ^ 2 + B ≤ (l:ℝ) ^ 2 * (1 + B) := by nlinarith
    have h5 : 1 ≤ (l:ℝ) ^ 2 * (1 + B) := by nlinarith
    nlinarith
  calc _ ≤ 36 * (l:ℝ) ^ 4 * ((445 + 4 * c ^ 2 + 3 * |Real.log c0|) * (l:ℝ) ^ 2 * (1 + Real.log b)) :=
        mul_le_mul_of_nonneg_left h3 (by positivity)
    _ = _ := by ring

/-- The relations between the numbers. -/
structure Bas (b m s t : ℝ) (l : ℕ) : Prop where
  b1 : 1 ≤ b
  l1 : 1 ≤ (l:ℝ)
  m1 : 1 ≤ m
  s0 : 0 < s
  s1 : s ≤ 1
  bs : b * s ^ 2 = 1
  ht : t = m * s

namespace Bas
variable {b m s t : ℝ} {l : ℕ} (H : Bas b m s t l)
include H

theorem b0 : 0 < b := by linarith [H.b1]
theorem t0 : 0 < t := by have := H.s0; have := H.m1; rw [H.ht]; positivity
theorem bt2 : b * t ^ 2 = m ^ 2 := by rw [H.ht]; linear_combination m ^ 2 * H.bs
theorem bt3 : b * t ^ 3 = m ^ 3 * s := by rw [H.ht]; linear_combination m ^ 3 * s * H.bs
theorem m2 : m ≤ m ^ 2 := by nlinarith [H.m1]
theorem ss : s ^ 2 ≤ s := by nlinarith [H.s0, H.s1]
theorem t2 : t ^ 2 ≤ m ^ 2 * s := by rw [H.ht, mul_pow]; exact mul_le_mul_of_nonneg_left H.ss (by positivity)

omit H in
theorem c6 (k : ℕ) : ((6 * l : ℕ) : ℝ) ^ k = 6 ^ k * (l:ℝ) ^ k := by push_cast; rw [mul_pow]

theorem B0 {Cf : ℝ} (hCf : 0 < Cf) (kf : ℕ) : 0 < rb Cf kf l t := by
  have h := H.t0
  have h1 := H.l1
  have : 0 < ((6 * l : ℕ) : ℝ) := by push_cast; linarith
  unfold rb; positivity
theorem A0 {Cf : ℝ} (hCf : 0 < Cf) (kf : ℕ) : 0 < ra Cf kf l t := by
  have h := H.B0 hCf kf
  have h1 := H.l1
  have : 0 < (l:ℝ) := by linarith
  unfold ra; positivity
omit H in
theorem eB (Cf : ℝ) (kf : ℕ) : rb Cf kf l t = 10 * Cf * 6 ^ kf * (l:ℝ) ^ kf * t := by unfold rb; rw [c6]; ring
theorem hR {Cf : ℝ} (hCf : 0 < Cf) (kf : ℕ) :
    ra Cf kf l t + rb Cf kf l t ≤ 155530 * Cf * 6 ^ kf * (l:ℝ) ^ (kf + 6) * t := by
  have h1 := H.B0 hCf kf
  have l6 : 1 ≤ (l:ℝ) ^ 6 := one_le_pow₀ H.l1
  have h : ra Cf kf l t + rb Cf kf l t ≤ 15553 * (l:ℝ) ^ 6 * rb Cf kf l t := by unfold ra; nlinarith
  refine h.trans (le_of_eq ?_)
  rw [eB]; ring
omit H in
theorem eC (Cn : ℝ) (kn : ℕ) : rc Cn kn l t = (Cn * 6 ^ kn * (l:ℝ) ^ kn / 4 + 1/20) * t := by unfold rc; rw [c6]; ring
theorem C0 {Cn : ℝ} (hCn : 0 ≤ Cn) (kn : ℕ) : 0 < rc Cn kn l t := by have := H.t0; rw [eC]; positivity
theorem hC {Cn : ℝ} (hCn : 0 ≤ Cn) (kn : ℕ) : rc Cn kn l t ≤ (Cn * 6 ^ kn / 4 + 1/20) * (l:ℝ) ^ kn * t := by
  have lk : 1 ≤ (l:ℝ) ^ kn := one_le_pow₀ H.l1
  rw [eC]
  refine mul_le_mul_of_nonneg_right ?_ H.t0.le
  nlinarith

theorem rest {η : ℝ} (hs : s = (√b)⁻¹) (h : 1 * (l:ℝ) ^ 4 * m ^ 0 * s ≤ η) : (l:ℝ) ^ 4 * b ^ (-(11/10) : ℝ) ≤ η := by
  have h1 : b ^ (-(11/10) : ℝ) ≤ s := by
    have e : s = b ^ (-(1/2) : ℝ) := by rw [hs, Real.sqrt_eq_rpow, Real.rpow_neg H.b0.le]
    rw [e]; exact Real.rpow_le_rpow_of_exponent_le H.b1 (by norm_num)
  calc _ ≤ (l:ℝ) ^ 4 * s := mul_le_mul_of_nonneg_left h1 (by positivity)
    _ = 1 * (l:ℝ) ^ 4 * m ^ 0 * s := by ring
    _ ≤ η := h

theorem loops {η c θ : ℝ} (hc : 0 ≤ c) (hθ1 : θ ≤ 1) (h : (2 * c + 2) * (l:ℝ) ^ 4 * m ^ 4 * s ≤ η) :
    (l:ℝ) ^ 4 * (b * (c * t ^ 3 + c * t ^ 4) + 2 * m ^ θ * t ^ 2) ≤ η := by
  have m1 := H.m1
  have s0 := H.s0
  refine le_trans ?_ h
  have a1 : b * t ^ 4 ≤ m ^ 4 * s := by
    have e : b * t ^ 4 = m ^ 4 * s ^ 2 := by rw [H.ht]; linear_combination m ^ 4 * s ^ 2 * H.bs
    rw [e]; exact mul_le_mul_of_nonneg_left H.ss (by positivity)
  have a2 : b * t ^ 3 ≤ m ^ 4 * s := by
    rw [H.bt3]; exact mul_le_mul_of_nonneg_right (pow_le_pow_right₀ m1 (by norm_num)) s0.le
  have a3 : m ^ θ ≤ m := by
    calc m ^ θ ≤ m ^ (1:ℝ) := Real.rpow_le_rpow_of_exponent_le m1 hθ1
      _ = m := Real.rpow_one m
  have a4 : m ^ θ * t ^ 2 ≤ m ^ 4 * s := by
    calc m ^ θ * t ^ 2 ≤ m * (m ^ 2 * s) := mul_le_mul a3 H.t2 (by positivity) (by linarith)
      _ = m ^ 3 * s := by ring
      _ ≤ m ^ 4 * s := mul_le_mul_of_nonneg_right (pow_le_pow_right₀ m1 (by norm_num)) s0.le
  have a5 : b * (c * t ^ 3 + c * t ^ 4) + 2 * m ^ θ * t ^ 2 ≤ (2 * c + 2) * (m ^ 4 * s) := by
    have q1 := mul_le_mul_of_nonneg_left a1 hc
    have q2 := mul_le_mul_of_nonneg_left a2 hc
    linarith
  calc _ ≤ (l:ℝ) ^ 4 * ((2 * c + 2) * (m ^ 4 * s)) := mul_le_mul_of_nonneg_left a5 (by positivity)
    _ = _ := by ring

theorem cub {η K X R : ℝ} {j : ℕ} {D : ℝ} (hK : 0 ≤ K) (R0 : 0 ≤ R) (hR : R ≤ D * (l:ℝ) ^ j * t)
    (hX : X = K * (l:ℝ) ^ 4 * b * R ^ 3) (h : K * D ^ 3 * (l:ℝ) ^ (3 * j + 4) * m ^ 3 * s ≤ η) : X ≤ η := by
  have b0 := H.b0
  refine le_trans ?_ h
  rw [hX]
  calc _ ≤ K * (l:ℝ) ^ 4 * b * (D * (l:ℝ) ^ j * t) ^ 3 := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ R0 hR 3) (by positivity)
    _ = K * D ^ 3 * (l:ℝ) ^ (3 * j + 4) * (b * t ^ 3) := by ring
    _ = _ := by rw [H.bt3]; ring

theorem denB {η D R : ℝ} {j : ℕ} (R0 : 0 ≤ R) (hR : R ≤ D * (l:ℝ) ^ j * t) (h : 36 * D ^ 2 * (l:ℝ) ^ (2 * j + 4) * m ^ 2 * s ≤ η) :
    36 * (l:ℝ) ^ 4 * R ^ 2 ≤ η := by
  refine le_trans ?_ h
  calc _ ≤ 36 * (l:ℝ) ^ 4 * (D * (l:ℝ) ^ j * t) ^ 2 := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ R0 hR 2) (by positivity)
    _ = 36 * D ^ 2 * (l:ℝ) ^ (2 * j + 4) * t ^ 2 := by ring
    _ ≤ 36 * D ^ 2 * (l:ℝ) ^ (2 * j + 4) * (m ^ 2 * s) := mul_le_mul_of_nonneg_left H.t2 (by positivity)
    _ = _ := by ring

theorem tailB {η Cf B : ℝ} (kf : ℕ) (hη : 0 < η) (hCf : 0 < Cf) (hB : 0 ≤ B)
    (h : (108 + |Real.log η|) * (l:ℝ) ^ 4 * (1 + B) ≤ 777600 * Cf ^ 2 * m) :
    Real.exp (-(3/4) * (b / 72) * (4 / ((6 * l : ℕ) : ℝ) ^ 2) ^ 2 * (ra Cf kf l t / 2) ^ 2) * 2 ^ (3 * (36 * l ^ 4)) ≤ η := by
  have l1 := H.l1
  have l0 : (l:ℝ) ≠ 0 := by linarith
  have b0 := H.b0
  have t0 := H.t0
  have e : -(3/4) * (b / 72) * (4 / ((6 * l : ℕ) : ℝ) ^ 2) ^ 2 * (ra Cf kf l t / 2) ^ 2 = -(7776 * b * (l:ℝ) ^ 8 * rb Cf kf l t ^ 2) := by
    unfold ra; push_cast; field_simp; ring
  rw [e]
  refine tail_small hη ?_
  have a1 : 10 * Cf * t ≤ rb Cf kf l t := by
    rw [eB]
    have a2 : 1 ≤ (6:ℝ) ^ kf * (l:ℝ) ^ kf := by rw [← mul_pow]; exact one_le_pow₀ (by linarith)
    have a3 := mul_le_mul_of_nonneg_left a2 (by positivity : 0 ≤ 10 * Cf * t)
    linarith
  have a2 : (10 * Cf * t) ^ 2 ≤ rb Cf kf l t ^ 2 := pow_le_pow_left₀ (by positivity) a1 2
  have a3 : 1 ≤ (l:ℝ) ^ 8 := one_le_pow₀ l1
  have a4 : 777600 * Cf ^ 2 * m ^ 2 ≤ 7776 * b * (l:ℝ) ^ 8 * rb Cf kf l t ^ 2 := by
    calc 777600 * Cf ^ 2 * m ^ 2 = 7776 * b * 1 * (10 * Cf * t) ^ 2 := by rw [← H.bt2]; ring
      _ ≤ 7776 * b * (l:ℝ) ^ 8 * rb Cf kf l t ^ 2 := by gcongr
  refine le_trans ?_ a4
  have a5 : 777600 * Cf ^ 2 * m ≤ 777600 * Cf ^ 2 * m ^ 2 := mul_le_mul_of_nonneg_left H.m2 (by positivity)
  refine le_trans ?_ (h.trans a5)
  push_cast
  have a6 := abs_nonneg (Real.log η)
  have l4 : 1 ≤ (l:ℝ) ^ 4 := one_le_pow₀ l1
  have a7 : (108 + |Real.log η|) * (l:ℝ) ^ 4 ≤ (108 + |Real.log η|) * (l:ℝ) ^ 4 * (1 + B) :=
    le_mul_of_one_le_right (by positivity) (by linarith)
  have a8 := mul_le_mul_of_nonneg_left l4 a6
  linarith

theorem tailD {η lam B : ℝ} (hη : 0 < η) (hlam : 0 < lam) (hB : 0 ≤ B)
    (h : (432 + |Real.log η|) * (l:ℝ) ^ 6 * (1 + B) ≤ lam / 345600 * m) :
    Real.exp (-(3/4) * (b / 72) * (lam * (4 / ((6 * l : ℕ) : ℝ) ^ 2)) * (t / 20) ^ 2) * 2 ^ (12 * (36 * l ^ 4)) ≤ η := by
  have l1 := H.l1
  have l0 : (l:ℝ) ≠ 0 := by linarith
  have l0' : 0 < (l:ℝ) := by linarith
  have e : -(3/4) * (b / 72) * (lam * (4 / ((6 * l : ℕ) : ℝ) ^ 2)) * (t / 20) ^ 2 = -(lam / 345600 * (b * t ^ 2) / (l:ℝ) ^ 2) := by
    push_cast; field_simp; ring
  rw [e, H.bt2]
  refine tail_small hη ?_
  rw [le_div_iff₀ (by positivity)]
  have a5 : lam / 345600 * m ≤ lam / 345600 * m ^ 2 := mul_le_mul_of_nonneg_left H.m2 (by positivity)
  refine le_trans ?_ (h.trans a5)
  push_cast
  have a6 := abs_nonneg (Real.log η)
  have a7 : (432 + |Real.log η|) * (l:ℝ) ^ 6 ≤ (432 + |Real.log η|) * (l:ℝ) ^ 6 * (1 + B) :=
    le_mul_of_one_le_right (by positivity) (by linarith)
  have a8 : (l:ℝ) ^ 2 ≤ (l:ℝ) ^ 6 := pow_le_pow_right₀ l1 (by norm_num)
  have a9 := mul_le_mul_of_nonneg_left a8 a6
  calc _ = 432 * (l:ℝ) ^ 6 + |Real.log η| * (l:ℝ) ^ 2 := by ring
    _ ≤ (432 + |Real.log η|) * (l:ℝ) ^ 6 := by linarith
    _ ≤ _ := a7

theorem m_le_b (h : 1 * (l:ℝ) ^ 0 * m ^ 1 * s ≤ 1) : m ≤ b := by
  have a1 : m * s ≤ 1 := by simpa using h
  have s0 := H.s0
  have b0 := H.b0
  have e : m = m * s * (b * s) := by linear_combination (-m) * H.bs
  have h : m * s * (b * s) ≤ 1 * (b * 1) := mul_le_mul a1 (mul_le_mul_of_nonneg_left H.s1 b0.le) (by positivity) zero_le_one
  linarith

theorem far {K g B X : ℝ} (hg : 0 ≤ g) (hB : 0 ≤ B) (hX : X ≤ K * (l:ℝ) ^ 6 * (1 + B)) (h : (K + 22) * (l:ℝ) ^ 6 * (1 + B) ≤ g * m) :
    X + 22 ≤ g * m ^ 2 := by
  have l6 : 1 ≤ (l:ℝ) ^ 6 := one_le_pow₀ H.l1
  have L1 : 1 ≤ (l:ℝ) ^ 6 * (1 + B) := by nlinarith
  have a5 : g * m ≤ g * m ^ 2 := mul_le_mul_of_nonneg_left H.m2 hg
  linarith

theorem mass {K B X : ℝ} (hB : 0 ≤ B) (hX : X ≤ K * (l:ℝ) ^ 6 * (1 + B)) (h : (K + 52) * (l:ℝ) ^ 6 * (1 + B) ≤ 1/2 * m)
    (hm : m ≤ b) : 23 + 29 * (l:ℝ) ^ 4 + X ≤ b / 2 := by
  have l6 : 1 ≤ (l:ℝ) ^ 6 := one_le_pow₀ H.l1
  have L1 : 1 ≤ (l:ℝ) ^ 6 * (1 + B) := by nlinarith
  have l46 := pow_le_pow_right₀ H.l1 (by norm_num : 4 ≤ 6)
  have a3 : (l:ℝ) ^ 4 ≤ (l:ℝ) ^ 6 * (1 + B) := by nlinarith
  linarith
end Bas

theorem bas_of {b : ℝ} {l : ℕ} (hb : 1 ≤ b) (hl : 100 * ((Real.log b) ^ 2 + 1) ≤ (l:ℝ)) : Bas b (mm b) (√b)⁻¹ (mm b * (√b)⁻¹) l where
  b1 := hb
  l1 := by nlinarith [sq_nonneg (Real.log b)]
  m1 := Real.one_le_exp (sq_nonneg _)
  s0 := inv_pos.2 (Real.sqrt_pos.2 (by linarith))
  s1 := inv_le_one_of_one_le₀ (Real.one_le_sqrt.2 hb)
  bs := by rw [inv_pow, Real.sq_sqrt (by linarith), mul_inv_cancel₀ (by linarith)]
  ht := rfl

variable {η c0 Cf Cb Cn lam lin σ c θ C : ℝ} {kf kb kn l0 q : ℕ}

/-- The conditions that concern class B. -/
theorem evB (hη : 0 < η) (hCf : 0 < Cf) (hσ : 0 < σ) (hc : 0 ≤ c) : ∀ᶠ b in atTop, ∀ l : ℕ, 100 * ((Real.log b) ^ 2 + 1) ≤ (l:ℝ) →
    (l:ℝ) ≤ C * Real.log b ^ q → ∀ t, t = mm b * (√b)⁻¹ → 4 * (ra Cf kf l t + rb Cf kf l t) ≤ 1/40 ∧
      b / 72 * (KE σ c * (36 * (l:ℝ) ^ 4) * (4 * (ra Cf kf l t + rb Cf kf l t)) ^ 3) ≤ η ∧
      b / 72 * (36 * (l:ℝ) ^ 4 * (25200 * (ra Cf kf l t + rb Cf kf l t) ^ 3)) ≤ η ∧ 36 * (l:ℝ) ^ 4 * ra Cf kf l t ^ 2 ≤ η ∧
      Real.exp (-(3/4) * (b / 72) * (4 / ((6 * l : ℕ) : ℝ) ^ 2) ^ 2 * (ra Cf kf l t / 2) ^ 2) * 2 ^ (3 * (36 * l ^ 4)) ≤ η := by
  have hKE := KE_nonneg hσ hc
  filter_upwards [ev_small C (155530 * Cf * 6 ^ kf) (1/160) q (kf+6) 1 (by norm_num),
    ev_small C (32 * KE σ c * (155530 * Cf * 6 ^ kf)^3) η q (3*(kf+6)+4) 3 hη, ev_small C (12600 * (155530 * Cf * 6 ^ kf)^3) η q (3*(kf+6)+4) 3 hη,
    ev_small C (36 * (155530 * Cf * 6 ^ kf)^2) η q (2*(kf+6)+4) 2 hη, ev_large C (108 + |Real.log η|) (777600 * Cf^2) q 4 (by positivity),
    eventually_ge_atTop (1:ℝ)] with b h1 h4 h5 h6 h7 h19 l hl0 hl t ht
  have H := bas_of h19 hl0
  rw [← ht] at H
  have hR := H.hR hCf kf
  have A0 := H.A0 hCf kf
  have B0 := H.B0 hCf kf
  have hlog : 0 ≤ Real.log b := Real.log_nonneg h19
  refine ⟨?_, H.cub (by positivity) (by positivity) hR (by ring) (h4 l hl), H.cub (by norm_num) (by positivity) hR (by ring) (h5 l hl),
    H.denB A0.le (by linarith) (h6 l hl), H.tailB kf hη hCf hlog (h7 l hl)⟩
  have e1 : 155530 * Cf * 6 ^ kf * (l:ℝ) ^ (kf + 6) * mm b ^ 1 * (√b)⁻¹ = 155530 * Cf * 6 ^ kf * (l:ℝ) ^ (kf + 6) * t := by rw [ht]; ring
  have h1' := h1 l hl
  rw [e1] at h1'
  linarith

/-- The conditions that concern class D. -/
theorem evD (hη : 0 < η) (hCn : 0 ≤ Cn) (hlam : 0 < lam) (hσ : 0 < σ) (hc : 0 ≤ c) : ∀ᶠ b in atTop, ∀ l : ℕ,
    100 * ((Real.log b) ^ 2 + 1) ≤ (l:ℝ) → (l:ℝ) ≤ C * Real.log b ^ q → ∀ t, t = mm b * (√b)⁻¹ → rc Cn kn l t ≤ 1/40 ∧
      b / 72 * (KE σ c * (36 * (l:ℝ) ^ 4) * (t / 20) ^ 3) ≤ η ∧ b / 72 * (36 * (l:ℝ) ^ 4 * (25200 * rc Cn kn l t ^ 3)) ≤ η ∧
      4 * (36 * (l:ℝ) ^ 4) * (t / 20) ^ 2 ≤ 4 * η ∧
      Real.exp (-(3/4) * (b / 72) * (lam * (4 / ((6 * l : ℕ) : ℝ) ^ 2)) * (t / 20) ^ 2) * 2 ^ (12 * (36 * l ^ 4)) ≤ η := by
  have hKE := KE_nonneg hσ hc
  filter_upwards [ev_small C (Cn * 6 ^ kn / 4 + 1/20) (1/40) q kn 1 (by norm_num), ev_small C (KE σ c / 16000) η q 4 3 hη,
    ev_small C (12600 * (Cn * 6 ^ kn / 4 + 1/20)^3) η q (3*kn+4) 3 hη, ev_small C (36/100) (4*η) q 4 2 (by positivity),
    ev_large C (432 + |Real.log η|) (lam/345600) q 6 (by positivity), eventually_ge_atTop (1:ℝ)] with b h8 h9 h10 h11 h12 h19 l hl0 hl t ht
  have H := bas_of h19 hl0
  rw [← ht] at H
  have hC := H.hC hCn kn
  have C0 := H.C0 hCn kn
  have hlog : 0 ≤ Real.log b := Real.log_nonneg h19
  refine ⟨?_, ?_, H.cub (by norm_num) C0.le hC (by ring) (h10 l hl), ?_, H.tailD hη hlam hlog (h12 l hl)⟩
  · have e8 : (Cn * 6 ^ kn / 4 + 1/20) * (l:ℝ) ^ kn * mm b ^ 1 * (√b)⁻¹ = (Cn * 6 ^ kn / 4 + 1/20) * (l:ℝ) ^ kn * t := by rw [ht]; ring
    have h8' := h8 l hl
    rw [e8] at h8'
    exact hC.trans h8'
  · refine le_trans (le_of_eq ?_) (h9 l hl)
    calc _ = KE σ c / 16000 * (l:ℝ) ^ 4 * (b * t ^ 3) := by ring
      _ = _ := by rw [H.bt3]; ring
  · refine le_trans ?_ (h11 l hl)
    calc _ = 36/100 * (l:ℝ) ^ 4 * t ^ 2 := by ring
      _ ≤ 36/100 * (l:ℝ) ^ 4 * (mm b ^ 2 * (√b)⁻¹) := mul_le_mul_of_nonneg_left H.t2 (by positivity)
      _ = _ := by ring

/-- The conditions about the density, the large plaquettes and the total mass. -/
theorem evF (hη : 0 < η) (hlin : 0 < lin) (hc : 0 ≤ c) (hθ1 : θ ≤ 1) : ∀ᶠ b in atTop, ∀ l : ℕ,
    100 * ((Real.log b) ^ 2 + 1) ≤ (l:ℝ) → (l:ℝ) ≤ C * Real.log b ^ q → ∀ t, t = mm b * (√b)⁻¹ → l0 ≤ l ∧
      (l:ℝ) ^ 4 * b ^ (-(11/10) : ℝ) ≤ η ∧ (l:ℝ) ^ 4 * (b * (c * t ^ 3 + c * t ^ 4) + 2 * mm b ^ θ * t ^ 2) ≤ η ∧
      Cb * ((6 * l : ℕ) : ℝ) ^ kb * (5 * t) < 1 ∧ Real.exp ((l:ℝ) ^ 4 * Real.exp (-(mm b ^ (1/5 : ℝ)))) - 1 ≤ 2 ∧
      big c0 c b l + 22 ≤ b * (NS⁻¹ * (lin * t ^ 2)) ∧ 23 + 29 * (l:ℝ) ^ 4 + big c0 c b l ≤ b / 2 := by
  have hN := NS_pos
  filter_upwards [ev_small C 1 η q 4 0 hη, ev_small C (2*c+2) η q 4 4 hη,
    ev_small C (Cb * 6^kb * 5) (1/2) q kb 1 (by norm_num), ev_gas C 1 1 (1/5) q 4 one_pos (by norm_num),
    ev_large C (36 * (445 + 4 * c ^ 2 + 3 * |Real.log c0|) + 22) (NS⁻¹ * lin) q 6 (by positivity),
    ev_large C (36 * (445 + 4 * c ^ 2 + 3 * |Real.log c0|) + 52) (1/2) q 6 (by norm_num),
    ev_small C 1 1 q 0 1 one_pos, Real.tendsto_log_atTop.eventually_ge_atTop (l0:ℝ), eventually_ge_atTop (1:ℝ)]
    with b h2 h3 h13 h14 h15 h16 h17 h18 h19 l hl0 hl t ht
  have H := bas_of h19 hl0
  rw [← ht] at H
  have hlog : 0 ≤ Real.log b := Real.log_nonneg h19
  have hbig := big_le (c0 := c0) (c := c) H.l1 hlog
  refine ⟨?_, H.rest rfl (h2 l hl), H.loops hc hθ1 (h3 l hl), ?_, ?_, ?_, H.mass hlog hbig (h16 l hl) (H.m_le_b (h17 l hl))⟩
  · have h : (l0:ℝ) ≤ l := by nlinarith [sq_nonneg (Real.log b - 1)]
    exact_mod_cast h
  · have e : Cb * ((6 * l : ℕ) : ℝ) ^ kb * (5 * t) = Cb * 6 ^ kb * 5 * (l:ℝ) ^ kb * mm b ^ 1 * (√b)⁻¹ := by rw [Bas.c6, ht]; ring
    rw [e]; linarith [h13 l hl]
  · have h14' := h14 l hl
    rw [one_mul] at h14'
    have := Real.exp_le_exp.2 h14'
    linarith [Real.exp_one_lt_d9]
  · have e : b * (NS⁻¹ * (lin * t ^ 2)) = NS⁻¹ * lin * (b * t ^ 2) := by ring
    rw [e, H.bt2]
    exact H.far (by positivity) hlog hbig (h15 l hl)

/-- **All conditions hold for large `b`.** -/
theorem nums_ev (hη : 0 < η) (hCf : 0 < Cf) (hCn : 0 ≤ Cn) (hlam : 0 < lam) (hlin : 0 < lin) (hσ : 0 < σ) (hc : 0 ≤ c) (hθ1 : θ ≤ 1) :
    ∀ᶠ b in atTop, ∀ l : ℕ, 100 * ((Real.log b) ^ 2 + 1) ≤ (l:ℝ) → (l:ℝ) ≤ C * Real.log b ^ q →
      Nums η c0 Cf Cb Cn lam lin σ c θ kf kb kn l0 b l (mm b * (√b)⁻¹) := by
  filter_upwards [evB (C := C) (q := q) (kf := kf) hη hCf hσ hc, evD (C := C) (q := q) (kn := kn) hη hCn hlam hσ hc,
    evF (c0 := c0) (Cb := Cb) (C := C) (kb := kb) (l0 := l0) (q := q) hη hlin hc hθ1, eventually_ge_atTop (1:ℝ)] with b h1 h2 h3 h19 l hl0 hl
  have H := bas_of h19 hl0
  obtain ⟨p1, p2, p3, p4, p5⟩ := h1 l hl0 hl _ rfl
  obtain ⟨q1, q2, q3, q4, q5⟩ := h2 l hl0 hl _ rfl
  obtain ⟨r1, r2, r3, r4, r5, r6, r7⟩ := h3 l hl0 hl _ rfl
  have A0 := H.A0 hCf kf
  have t0 := H.t0
  refine ⟨h19, by exact_mod_cast H.l1, r1, ?_, p1, r2, r3, p2, p3, p4, p5, ?_, q1, q2, q3, q4, q5, r4, r5, r6, r7⟩
  · have h : 2 * (Cf * ((6 * l : ℕ) : ℝ) ^ kf * (5 * (mm b * (√b)⁻¹))) = rb Cf kf l (mm b * (√b)⁻¹) := rfl
    linarith
  · have h : 2 * (Cn * ((6 * l : ℕ) : ℝ) ^ kn * (5/2 * (mm b * (√b)⁻¹ / 20))) + mm b * (√b)⁻¹ / 20 = rc Cn kn l (mm b * (√b)⁻¹) := rfl
    linarith
end YMR110x
#print axioms YMR110x.nums_ev
