import DetMean
import Circles
/-!
# YM-R110yb: the size of the relative errors, and a string tension from small ones

`relErr h0 K y I = (I λ₀(2y - l)^(κ l) / λ₀(y)^(2 κ l))^(1/4)`, `κ = K + 1` (YM-R110xw).  Here `κ = 36 r`, and the integral `I` is compared
with the partition function of `r` boxes `(6l, 6l)`, which have the same volume as `κ` boxes `(l, l)`.

* **`box_bound`** (C1): `A(6l, 6l)^r λ₀(2y - l)^(κ l) / λ₀(y)^(2 κ l) ≤ exp (r / 100)` for `y ≥ 6 l`, if the criterion of the small-torus
  theorem holds.  The free energies per site of the circles `6 l`, `y`, `2 y - l` agree (`Levels.upper`, `Levels.lower`, YM-R110ya);
* `relErr_bound`: so `I ≤ δ A(6l, 6l)^r` gives `relErr ≤ (δ exp (r / 100))^(1/4)`;
* **`tension_of_small`**: relative errors of at most `c / 4` in total give `fluxE (2^j y) ≥ 2^j c / (κ l)` for `y = 2^i * 3 l`, as soon as
  `flDelta i ≤ c / κ`.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x.Det
open Real

/-! ### Numbers -/

theorem num_3 : (1:ℝ)/21 ≤ exp (-3) := by
  have h1 : exp 1 ≤ 2.72 := by have := exp_one_lt_d9; linarith
  have h2 : exp 3 = exp 1 ^ 3 := by rw [← exp_nat_mul]; norm_num
  have h3 : exp 3 ≤ 21 := by
    rw [h2]
    calc exp 1 ^ 3 ≤ 2.72 ^ 3 := pow_le_pow_left₀ (exp_pos _).le h1 3
      _ ≤ 21 := by norm_num
  rw [exp_neg, one_div]
  exact inv_anti₀ (exp_pos _) h3

theorem num_6 : exp (-6) ≤ 1/380 := by
  have h1 : (2.7 : ℝ) ≤ exp 1 := by have := exp_one_gt_d9; linarith
  have h2 : exp 6 = exp 1 ^ 6 := by rw [← exp_nat_mul]; norm_num
  have h3 : (380:ℝ) ≤ exp 6 := by
    rw [h2]
    calc (380:ℝ) ≤ 2.7 ^ 6 := by norm_num
      _ ≤ exp 1 ^ 6 := pow_le_pow_left₀ (by norm_num) h1 6
  rw [exp_neg, one_div]
  exact inv_anti₀ (by norm_num) h3

theorem num_11 : exp (-11) ≤ 1/50000 := by
  have h1 : (2.7 : ℝ) ≤ exp 1 := by have := exp_one_gt_d9; linarith
  have h2 : exp 11 = exp 1 ^ 11 := by rw [← exp_nat_mul]; norm_num
  have h3 : (50000:ℝ) ≤ exp 11 := by
    rw [h2]
    calc (50000:ℝ) ≤ 2.7 ^ 11 := by norm_num
      _ ≤ exp 1 ^ 11 := pow_le_pow_left₀ (by norm_num) h1 11
  rw [exp_neg, one_div]
  exact inv_anti₀ (by norm_num) h3

section Err
variable {β : ℝ} {l : ℕ}

/-- The largest eigenvalue in terms of `Levels`. -/
theorem topv_exp (h0 : Strip (Abox l 1 β)) {a : ℕ → ℝ} {s : ℕ → ℕ → ℝ} (H : Levels (Abox l 1 β) a s) {y : ℕ} (hy : 2 ≤ y) :
    h0.topv y = exp (a y) := by
  obtain ⟨ι, lam, top, hr⟩ := h0.spec y hy
  rw [h0.topv_eq hy hr, ← (H.read y ι lam top hy hr).1, exp_log hr.1.top_pos]

theorem box_pos (h0 : Strip (Abox l 1 β)) {x y : ℕ} (hx : 2 ≤ x) (hy : 2 ≤ y) : 0 < Abox l 1 β x y := by
  obtain ⟨ι, lam, top, hr⟩ := h0.spec y hy
  rw [Reads.val h0 hy hr hx]
  exact mul_pos (pow_pos (h0.topv_pos y) _) (by linarith [exc_nonneg hr.1 x])

/-- The exponent in `box_bound`: `F` are the free energies per length on the circles `6 l`, `y`, `v = 2 y - l`. -/
theorem exponent_bound {l v r L F6 Fy Fv : ℝ} (hl : 0 < l) (hv : l ≤ v) (hr : 0 ≤ r) (h1 : L ≤ 11/24 * (1/380))
    (h2 : (6*l)^2 * (F6 - Fy) ≤ 11/24 * (1/380)) (h3 : v^2 * (Fv - Fy) ≤ 11/12 * (1/50000)) :
    r * ((6*l) * ((6*l) * F6) + L) + 36 * r * l * (v * Fv) - 36 * r * l * ((v + l) * Fy) ≤ r / 100 := by
  have e : r * ((6*l) * ((6*l) * F6) + L) + 36 * r * l * (v * Fv) - 36 * r * l * ((v + l) * Fy) =
      r * (L + (6*l)^2 * (F6 - Fy) + 36 * (l * v * (Fv - Fy))) := by ring
  have h4 : l * v * (Fv - Fy) ≤ 11/12 * (1/50000) := by
    rcases le_or_gt (Fv - Fy) 0 with hd | hd
    · exact (mul_nonpos_of_nonneg_of_nonpos (mul_nonneg hl.le (hl.le.trans hv)) hd).trans (by norm_num)
    · have h5 : l * v ≤ v^2 := by rw [sq]; exact mul_le_mul_of_nonneg_right hv (hl.le.trans hv)
      exact (mul_le_mul_of_nonneg_right h5 hd.le).trans h3
  rw [e, div_eq_mul_one_div]
  refine mul_le_mul_of_nonneg_left ?_ hr
  linarith

/-- **(C1)** The box `(6l, 6l)` to the power `r` against the eigenvalues on a long circle, for `36 r` copies. -/
theorem box_bound (h0 : Strip (Abox l 1 β)) (hl : 1 ≤ l) (hk : cost (Abox l 1 β) (3*l) (6*l) ≤ 84/10000) {r K : ℕ}
    (hK : K + 1 = 36 * r) {y : ℕ} (hy : 6*l ≤ y) :
    Abox l 1 β (6*l) (6*l) ^ r * h0.topv (2*y - l) ^ ((K+1)*l) / h0.topv y ^ (2*((K+1)*l)) ≤ exp ((r:ℝ) / 100) := by
  obtain ⟨a, s, H⟩ := h0.levels
  have hl0 : (0:ℝ) < l := by exact_mod_cast hl
  obtain ⟨v, hv⟩ : ∃ v : ℕ, v = 2*y - l := ⟨_, rfl⟩
  rw [← hv]
  have hvn : v + l = 2 * y := by omega
  have hvr : (v:ℝ) + l = 2 * y := by exact_mod_cast hvn
  have hv11 : 11 * l ≤ v := by omega
  have hv11r : 11 * (l:ℝ) ≤ v := by exact_mod_cast hv11
  have h62 : 2 ≤ 6*l := by omega
  have hy2 : 2 ≤ y := by omega
  have hv2 : 2 ≤ v := by omega
  -- the hypotheses of `Circles.lean` with `n = 3 l`, `m₀ = 1 / l`
  have hn : 2 ≤ 3*l := by omega
  have e3 : (1/(l:ℝ)) * ((3*l : ℕ) : ℝ) = 3 := by push_cast; field_simp
  have e6 : (1/(l:ℝ)) * ((6*l : ℕ) : ℝ) = 6 := by push_cast; field_simp
  have h3 : 3 ≤ (1/(l:ℝ)) * ((3*l : ℕ) : ℝ) := e3.ge
  have hkap : kap (Abox l 1 β) (3*l) ≤ 84/10000 := by
    unfold kap; rw [show 2*(3*l) = 6*l by ring]; exact hk
  have hm : 12/5 * kap (Abox l 1 β) (3*l) ≤ exp (-((1/(l:ℝ)) * ((3*l : ℕ) : ℝ))) := by
    rw [e3]
    have := num_3
    linarith
  have p1 := H.small h0 hn h3 hm (y := 6*l) (t := 6*l) (by omega) (by omega)
  have p2 := H.upper h0 hn h3 hm y (6*l) y (by omega) (by omega) hy
  have p3 := H.lower h0 hn h3 hm v y v (by omega) (by omega) (by omega)
  rw [e6] at p1 p2
  have hv0 : exp (-((1/(l:ℝ)) * (v:ℝ))) ≤ exp (-11) := by
    refine exp_le_exp.2 (neg_le_neg ?_)
    rw [one_div, inv_mul_eq_div, le_div_iff₀ hl0]; exact hv11r
  have n6 := num_6
  have n11 := num_11
  -- all powers as exponentials
  have hA : 0 < Abox l 1 β (6*l) (6*l) := box_pos h0 h62 h62
  have eA : Abox l 1 β (6*l) (6*l) ^ r = exp ((r:ℝ) * (((6*l : ℕ) : ℝ) * a (6*l) + log (1 + s (6*l) (6*l)))) := by
    rw [← H.log_eq h0 h62 h62, exp_nat_mul, exp_log hA]
  rw [eA, topv_exp h0 H hv2, topv_exp h0 H hy2, ← exp_nat_mul, ← exp_nat_mul, ← exp_add, ← exp_sub]
  refine exp_le_exp.2 ?_
  have fa : ∀ {x : ℕ}, 2 ≤ x → a x = x * YMR110x.fr a x := fun {x} hx => by
    unfold YMR110x.fr; exact (mul_div_cancel₀ _ (Nat.cast_ne_zero.2 (by omega))).symm
  have hKr : ((K:ℝ) + 1) = 36 * r := by exact_mod_cast hK
  have hB := exponent_bound (l := l) (v := v) (r := r) (L := log (1 + s (6*l) (6*l))) (F6 := YMR110x.fr a (6*l))
    (Fy := YMR110x.fr a y) (Fv := YMR110x.fr a v) hl0 (by linarith) (Nat.cast_nonneg r) (by linarith) (by push_cast at p2; linarith) (by linarith)
  refine le_trans (le_of_eq ?_) hB
  rw [fa h62, fa hv2, fa hy2]
  push_cast
  rw [hKr, hvr]
  ring

/-- The relative error of a detector whose integral is at most `δ` times the partition function of `r` boxes `(6l, 6l)`. -/
theorem relErr_bound (h0 : Strip (Abox l 1 β)) (hl : 1 ≤ l) (hk : cost (Abox l 1 β) (3*l) (6*l) ≤ 84/10000) {r K : ℕ}
    (hK : K + 1 = 36 * r) {y : ℕ} (hy : 6*l ≤ y) {I δ : ℝ} (hI : 0 ≤ I) (hδ : 0 ≤ δ) (hb : I ≤ δ * Abox l 1 β (6*l) (6*l) ^ r) :
    relErr h0 K y I ≤ (δ * exp ((r:ℝ) / 100)) ^ ((1:ℝ)/4) := by
  unfold relErr
  have p1 : 0 ≤ h0.topv (2*y - l) ^ ((K+1)*l) := pow_nonneg (h0.topv_pos _).le _
  have p2 : 0 ≤ h0.topv y ^ (2*((K+1)*l)) := pow_nonneg (h0.topv_pos _).le _
  refine rpow_le_rpow (div_nonneg (mul_nonneg hI p1) p2) ?_ (by norm_num)
  calc I * h0.topv (2*y - l) ^ ((K+1)*l) / h0.topv y ^ (2*((K+1)*l))
      ≤ δ * Abox l 1 β (6*l) (6*l) ^ r * h0.topv (2*y - l) ^ ((K+1)*l) / h0.topv y ^ (2*((K+1)*l)) :=
        div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_right hb p1) p2
    _ = δ * (Abox l 1 β (6*l) (6*l) ^ r * h0.topv (2*y - l) ^ ((K+1)*l) / h0.topv y ^ (2*((K+1)*l))) := by ring
    _ ≤ δ * exp ((r:ℝ) / 100) := mul_le_mul_of_nonneg_left (box_bound h0 hl hk hK hy) hδ
end Err

/-! ### A string tension from small relative errors -/

/-- `2 c / 3 ≤ log ((1 + 2 c) / (1 + 2 q))` for `q ≤ c / 4`, `c ≤ 1`. -/
theorem log_gain {c q : ℝ} (hc : 0 ≤ c) (hc1 : c ≤ 1) (hq0 : 0 ≤ q) (hq : q ≤ c/4) : 2*c/3 ≤ log ((1 + 2*c) / (1 + 2*q)) := by
  have h1 : 1 + c ≤ (1 + 2*c) / (1 + 2*q) := by
    rw [le_div_iff₀ (by linarith)]
    nlinarith
  have h2 : 2*c/(c + 2) ≤ log (1 + c) := le_log_one_add_of_nonneg hc
  have h3 : 2*c/3 ≤ 2*c/(c + 2) := div_le_div_of_nonneg_left (by linarith) (by linarith) (by linarith)
  exact h3.trans (h2.trans (log_le_log (by linarith) h1))

section Flux
variable {β : ℝ} {K h l : ℕ}

/-- **A string tension from small relative errors.** -/
theorem tension_of_small (hβ : 0 ≤ β) [NeZero l] (hl : l = 2 * h) (h0 : Strip (Abox l 1 β)) (h1 : Strip (Abox l (-1) β))
    (hk : cost (Abox l 1 β) (3*l) (6*l) ≤ 84/10000) (i j : ℕ) {a b : ℕ} (ha : 1 ≤ a) (ha' : a + 2 ≤ h) (hb' : b + 2 ≤ h)
    {O e₁ e₂ : FK (K+1) (sd l ![l, l, l]) → ℝ} (hOm : Measurable O) (o0 : ∀ U, 0 ≤ O U) (o1 : ∀ U, O U ≤ 1) {c : ℝ} (hc : 0 ≤ c)
    (hc1 : c ≤ 1) (he : ∀ U, O U - c * stackMean β a b U = e₁ U + e₂ U) (m1 : Measurable e₁) (b1 : ∃ c, ∀ U, |e₁ U| ≤ c)
    (i1 : InCell h e₁) (m2 : Measurable e₂) (b2 : ∃ c, ∀ U, |e₂ U| ≤ c) (i2 : InCell h e₂)
    (hq : relErr h0 K (2^i * (3*l)) (I4 β e₁) + relErr h0 K (2^i * (3*l)) (I4 β e₂) ≤ c/4)
    (hi : flDelta i ≤ c / ((K:ℝ) + 1)) :
    2^j * (c / (((K:ℝ) + 1) * l)) ≤ fluxE h0 h1 (2^j * (2^i * (3*l))) := by
  refine le_trans (mul_le_mul_of_nonneg_left ?_ (by positivity))
    (detector_mean_tension hβ hl h0 h1 hk i j ha ha' hb' hOm o0 o1 hc he m1 b1 i1 m2 b2 i2)
  have hh : 0 < h := by omega
  have hl0 : (0:ℝ) < l := by exact_mod_cast (show 0 < l by omega)
  have hK0 : (0:ℝ) < (K:ℝ) + 1 := by positivity
  have q0 : 0 ≤ relErr h0 K (2^i * (3*l)) (I4 β e₁) + relErr h0 K (2^i * (3*l)) (I4 β e₂) :=
    add_nonneg (relErr_eq (K := K) (y := 2^i * (3*l)) h0 hl (I4_nn hβ hl hh m1 b1 i1)).1
      (relErr_eq (K := K) (y := 2^i * (3*l)) h0 hl (I4_nn hβ hl hh m2 b2 i2)).1
  have g := log_gain hc hc1 q0 hq
  -- the main term
  have hlh : (l:ℝ) = 2 * h := by exact_mod_cast hl
  have g1 : 4/3 * (c / (((K:ℝ) + 1) * l)) ≤ log ((1 + 2*c) / (1 + 2 * (relErr h0 K (2^i * (3*l)) (I4 β e₁) +
      relErr h0 K (2^i * (3*l)) (I4 β e₂)))) / ((K+1)*h : ℕ) := by
    refine le_trans (le_of_eq ?_) (div_le_div_of_nonneg_right g (Nat.cast_nonneg _))
    have hh0 : (h:ℝ) ≠ 0 := Nat.cast_ne_zero.2 hh.ne'
    push_cast
    rw [hlh]
    field_simp
    ring
  -- the loss
  have g2 : 2/3 * flDelta i / ((2^i * (3*l) : ℕ) : ℝ) ≤ 1/3 * (c / (((K:ℝ) + 1) * l)) := by
    have t1 : (1:ℝ) ≤ 2^i := one_le_pow₀ (by norm_num)
    have t2 : 3 * (l:ℝ) ≤ ((2^i * (3*l) : ℕ) : ℝ) := by
      push_cast
      have := mul_le_mul_of_nonneg_right t1 (by positivity : (0:ℝ) ≤ 3 * l)
      linarith
    have t3 : 0 ≤ c / ((K:ℝ) + 1) := div_nonneg hc hK0.le
    calc 2/3 * flDelta i / ((2^i * (3*l) : ℕ) : ℝ) ≤ 2/3 * (c / ((K:ℝ) + 1)) / ((2^i * (3*l) : ℕ) : ℝ) :=
          div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hi (by norm_num)) (Nat.cast_nonneg _)
      _ ≤ 2/3 * (c / ((K:ℝ) + 1)) / (3 * l) := div_le_div_of_nonneg_left (by positivity) (by positivity) t2
      _ = 2/9 * (c / (((K:ℝ) + 1) * l)) := by
          rw [show c / (((K:ℝ) + 1) * l) = c / ((K:ℝ) + 1) / l from (div_div _ _ _).symm]; ring
      _ ≤ 1/3 * (c / (((K:ℝ) + 1) * l)) := mul_le_mul_of_nonneg_right (by norm_num) (div_nonneg hc (by positivity))
  linarith
end Flux
end YMR110x.Det
#print axioms YMR110x.Det.box_bound
#print axioms YMR110x.Det.relErr_bound
#print axioms YMR110x.Det.tension_of_small
