import BridgeErr
/-!
# YM-R110yb: from one circle to all longer circles

`Levels.upper` and `Levels.lower` (YM-R110ya) say that the free energy per length of a circle `t` and of every longer circle `y` agree up to
`exp (-t/l) / t^2`, for every strip of boxes for which the criterion of the small-torus theorem holds.  The criterion holds in both sectors.
So the energy of the flux per length, `fluxE y / y`, hardly changes from one circle to a longer one:

* **`flux_all`**: `fluxE t / t - (11/8) exp (-t/l) / t^2 ≤ fluxE y / y` for all integers `y ≥ t ≥ 6 l`;
* `flux_all_abs`: the same bound in both directions, so `fluxE y / y` is a Cauchy sequence;
* **`tension_ex`**: so there is a number `σ`, the string tension of the box, with `|fluxE y - σ y| ≤ (11/8) exp (-y/l) / y` for all integers
  `y ≥ 6 l`.  (It may be zero.)
* `flux_upper`, `tension_upper`: `σ ≤ 1 / (2000 l^2)`, if the partition functions of the two sectors on the box `(3 l, 6 l)` differ by a
  factor of at most `1001 / 999`;
* **`area_of_one`**: an energy of at least `e / l` on the circle `t = 3 2^i l` gives `fluxE y ≥ (e / (6 2^i)) y / l^2` on every circle `y ≥ t`,
  if `(11/8) exp (-3 2^i) ≤ e`.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x.Det
open Real Filter Topology

section
variable {Z : ℕ → ℕ → ℝ} {l : ℕ}

/-- The hypotheses of `Circles.lean` with `n = 3 l`, `m₀ = 1 / l`. -/
theorem levels_hyp (hl : 1 ≤ l) (hk : cost Z (3*l) (6*l) ≤ 84/10000) : 2 ≤ 3*l ∧ 3 ≤ (1/(l:ℝ)) * ((3*l : ℕ) : ℝ) ∧
    12/5 * kap Z (3*l) ≤ exp (-((1/(l:ℝ)) * ((3*l : ℕ) : ℝ))) := by
  have hl0 : (0:ℝ) < l := by exact_mod_cast hl
  have e3 : (1/(l:ℝ)) * ((3*l : ℕ) : ℝ) = 3 := by push_cast; field_simp
  refine ⟨by omega, e3.ge, ?_⟩
  have hkap : kap Z (3*l) ≤ 84/10000 := by
    unfold kap; rw [show 2*(3*l) = 6*l by ring]; exact hk
  rw [e3]
  have := num_3
  linarith

theorem fr_upper (h : Strip Z) {a : ℕ → ℝ} {s : ℕ → ℕ → ℝ} (H : Levels Z a s) (hl : 1 ≤ l) (hk : cost Z (3*l) (6*l) ≤ 84/10000)
    {t y : ℕ} (ht : 6*l ≤ t) (hy : t ≤ y) : (t:ℝ)^2 * (YMR110x.fr a t - YMR110x.fr a y) ≤ 11/24 * exp (-((t:ℝ)/l)) := by
  obtain ⟨h1, h2, h3⟩ := levels_hyp hl hk
  have h4 := H.upper h h1 h2 h3 y t y (by omega) (by omega) hy
  rwa [one_div, inv_mul_eq_div] at h4

theorem fr_lower (h : Strip Z) {a : ℕ → ℝ} {s : ℕ → ℕ → ℝ} (H : Levels Z a s) (hl : 1 ≤ l) (hk : cost Z (3*l) (6*l) ≤ 84/10000)
    {t y : ℕ} (ht : 6*l ≤ t) (hy : t ≤ y) : -(11/12 * exp (-((y:ℝ)/l))) ≤ (y:ℝ)^2 * (YMR110x.fr a t - YMR110x.fr a y) := by
  obtain ⟨h1, h2, h3⟩ := levels_hyp hl hk
  have h4 := H.lower h h1 h2 h3 y t y (by omega) (by omega) hy
  rwa [one_div, inv_mul_eq_div] at h4

/-- The free energies per length of a circle `t` and of a longer circle `y`. -/
theorem fr_near (h : Strip Z) {a : ℕ → ℝ} {s : ℕ → ℕ → ℝ} (H : Levels Z a s) (hl : 1 ≤ l) (hk : cost Z (3*l) (6*l) ≤ 84/10000)
    {t y : ℕ} (ht : 6*l ≤ t) (hy : t ≤ y) : YMR110x.fr a t - YMR110x.fr a y ≤ 11/24 * exp (-((t:ℝ)/l)) / (t:ℝ)^2 ∧
      -(11/12 * exp (-((t:ℝ)/l)) / (t:ℝ)^2) ≤ YMR110x.fr a t - YMR110x.fr a y := by
  have hl0 : (0:ℝ) < l := by exact_mod_cast hl
  have ht0 : (0:ℝ) < t := by exact_mod_cast (show 0 < t by omega)
  have hty : (t:ℝ) ≤ y := by exact_mod_cast hy
  have hy0 : (0:ℝ) < y := ht0.trans_le hty
  constructor
  · rw [le_div_iff₀ (by positivity), mul_comm]
    exact fr_upper h H hl hk ht hy
  · have h1 := fr_lower h H hl hk ht hy
    have h2 : -(11/12 * exp (-((y:ℝ)/l)) / (y:ℝ)^2) ≤ YMR110x.fr a t - YMR110x.fr a y := by
      rw [← neg_div, div_le_iff₀ (by positivity), mul_comm (YMR110x.fr a t - YMR110x.fr a y)]
      exact h1
    refine le_trans (neg_le_neg ?_) h2
    have h3 : exp (-((y:ℝ)/l)) ≤ exp (-((t:ℝ)/l)) := exp_le_exp.2 (neg_le_neg (div_le_div_of_nonneg_right hty hl0.le))
    have h4 : (t:ℝ)^2 ≤ (y:ℝ)^2 := pow_le_pow_left₀ ht0.le hty 2
    exact div_le_div₀ (by positivity) (by linarith) (by positivity) h4

/-- The largest eigenvalue in terms of `Levels`, for every strip. -/
theorem topv_exp' (h0 : Strip Z) {a : ℕ → ℝ} {s : ℕ → ℕ → ℝ} (H : Levels Z a s) {y : ℕ} (hy : 2 ≤ y) : h0.topv y = exp (a y) := by
  obtain ⟨ι, lam, top, hr⟩ := h0.spec y hy
  rw [h0.topv_eq hy hr, ← (H.read y ι lam top hy hr).1, exp_log hr.1.top_pos]
end

section Flux
variable {β : ℝ} {l : ℕ} (h0 : Strip (Abox l 1 β)) (h1 : Strip (Abox l (-1) β))

theorem fluxE_fr {a₀ a₁ : ℕ → ℝ} {s₀ s₁ : ℕ → ℕ → ℝ} (H0 : Levels (Abox l 1 β) a₀ s₀) (H1 : Levels (Abox l (-1) β) a₁ s₁) {y : ℕ}
    (hy : 2 ≤ y) : fluxE h0 h1 y / y = YMR110x.fr a₀ y - YMR110x.fr a₁ y := by
  rw [fluxE_eq, topv_exp' h0 H0 hy, topv_exp' h1 H1 hy, log_exp, log_exp, sub_div]
  rfl

/-- **The energy of the flux per length is almost the same on all long circles.** -/
theorem flux_all_abs (hl : 1 ≤ l) (k0 : cost (Abox l 1 β) (3*l) (6*l) ≤ 84/10000) (k1 : cost (Abox l (-1) β) (3*l) (6*l) ≤ 84/10000)
    {t y : ℕ} (ht : 6*l ≤ t) (hy : t ≤ y) :
    |fluxE h0 h1 t / t - fluxE h0 h1 y / y| ≤ 11/8 * exp (-((t:ℝ)/l)) / (t:ℝ)^2 := by
  obtain ⟨a₀, s₀, H0⟩ := h0.levels
  obtain ⟨a₁, s₁, H1⟩ := h1.levels
  rw [fluxE_fr h0 h1 H0 H1 (by omega), fluxE_fr h0 h1 H0 H1 (by omega)]
  obtain ⟨p1, p2⟩ := fr_near h0 H0 hl k0 ht hy
  obtain ⟨q1, q2⟩ := fr_near h1 H1 hl k1 ht hy
  have e : 11/8 * exp (-((t:ℝ)/l)) / (t:ℝ)^2 = 11/24 * exp (-((t:ℝ)/l)) / (t:ℝ)^2 + 11/12 * exp (-((t:ℝ)/l)) / (t:ℝ)^2 := by ring
  rw [abs_le, e]
  constructor <;> linarith

theorem flux_all (hl : 1 ≤ l) (k0 : cost (Abox l 1 β) (3*l) (6*l) ≤ 84/10000) (k1 : cost (Abox l (-1) β) (3*l) (6*l) ≤ 84/10000)
    {t y : ℕ} (ht : 6*l ≤ t) (hy : t ≤ y) : fluxE h0 h1 t / t - 11/8 * exp (-((t:ℝ)/l)) / (t:ℝ)^2 ≤ fluxE h0 h1 y / y := by
  have h := (abs_le.1 (flux_all_abs h0 h1 hl k0 k1 ht hy)).2
  linarith

/-- **The string tension exists as a number**, and the energy of the flux is linear up to an exponentially small error. -/
theorem tension_ex (hl : 1 ≤ l) (k0 : cost (Abox l 1 β) (3*l) (6*l) ≤ 84/10000) (k1 : cost (Abox l (-1) β) (3*l) (6*l) ≤ 84/10000) :
    ∃ σ : ℝ, Tendsto (fun y : ℕ => fluxE h0 h1 y / y) atTop (𝓝 σ) ∧
      ∀ y : ℕ, 6*l ≤ y → |fluxE h0 h1 y - σ * y| ≤ 11/8 * exp (-((y:ℝ)/l)) / y := by
  have hc : CauchySeq fun y : ℕ => fluxE h0 h1 y / (y:ℝ) := by
    rw [Metric.cauchySeq_iff']
    intro ε hε
    obtain ⟨n, hn⟩ := exists_nat_gt (2/ε)
    refine ⟨max n (6*l), fun y hy => ?_⟩
    obtain ⟨M, hM⟩ : ∃ M : ℕ, M = max n (6*l) := ⟨_, rfl⟩
    rw [← hM] at hy ⊢
    have hM6 : 6*l ≤ M := by rw [hM]; exact le_max_right _ _
    have hM1 : (1:ℝ) ≤ M := by exact_mod_cast (show 1 ≤ M by omega)
    have hMn : 2/ε < M := lt_of_lt_of_le hn (by exact_mod_cast (by rw [hM]; exact le_max_left _ _))
    have h := flux_all_abs h0 h1 hl k0 k1 hM6 hy
    rw [Real.dist_eq, abs_sub_comm]
    have e1 : exp (-((M:ℝ)/l)) ≤ 1 := exp_le_one_iff.2 (neg_nonpos.2 (by positivity))
    have e2 : (M:ℝ) ≤ (M:ℝ)^2 := by rw [sq]; exact le_mul_of_one_le_left (by linarith) hM1
    calc _ ≤ 11/8 * exp (-((M:ℝ)/l)) / (M:ℝ)^2 := h
      _ ≤ 2 / M := div_le_div₀ (by norm_num) (by linarith) (by linarith) e2
      _ < ε := by rw [div_lt_iff₀ (by linarith)]; rwa [div_lt_iff₀' hε] at hMn
  obtain ⟨σ, hσ⟩ := cauchySeq_tendsto_of_complete hc
  refine ⟨σ, hσ, fun y hy => ?_⟩
  have hy0 : (0:ℝ) < y := by exact_mod_cast (show 0 < y by omega)
  have h1' : |fluxE h0 h1 y / y - σ| ≤ 11/8 * exp (-((y:ℝ)/l)) / (y:ℝ)^2 :=
    le_of_tendsto (tendsto_const_nhds.sub hσ).abs ((eventually_ge_atTop y).mono fun v hv => flux_all_abs h0 h1 hl k0 k1 hy hv)
  have e : fluxE h0 h1 y - σ * y = (fluxE h0 h1 y / y - σ) * y := by rw [sub_mul, div_mul_cancel₀ _ hy0.ne']
  rw [e, abs_mul, abs_of_pos hy0]
  refine (mul_le_mul_of_nonneg_right h1' hy0.le).trans (le_of_eq ?_)
  field_simp

/-- **From one circle to a string tension on all longer circles.** -/
theorem area_of_one (hl : 1 ≤ l) (k0 : cost (Abox l 1 β) (3*l) (6*l) ≤ 84/10000) (k1 : cost (Abox l (-1) β) (3*l) (6*l) ≤ 84/10000)
    {i : ℕ} (hi : 1 ≤ i) {e : ℝ} (he : 11/8 * exp (-(3 * 2^i)) ≤ e) (h : e / l ≤ fluxE h0 h1 (2^i * (3*l))) {y : ℕ}
    (hy : 2^i * (3*l) ≤ y) : e / (6 * 2^i) * y / (l:ℝ)^2 ≤ fluxE h0 h1 y := by
  have hl0 : (0:ℝ) < l := by exact_mod_cast hl
  obtain ⟨X, hX⟩ : ∃ X : ℝ, X = 2^i := ⟨_, rfl⟩
  have hX2 : 2 ≤ X := by
    rw [hX]
    calc (2:ℝ) = 2^1 := (pow_one 2).symm
      _ ≤ 2^i := pow_le_pow_right₀ (by norm_num) hi
  have ht : 6*l ≤ 2^i * (3*l) := by
    have h2 : 2 ≤ 2^i := by
      calc 2 = 2^1 := (pow_one 2).symm
        _ ≤ 2^i := Nat.pow_le_pow_right (by norm_num) hi
    calc 6*l = 2 * (3*l) := by ring
      _ ≤ 2^i * (3*l) := Nat.mul_le_mul_right _ h2
  have hy0 : (0:ℝ) < y := by exact_mod_cast (show 0 < y by omega)
  have g := flux_all h0 h1 hl k0 k1 ht hy
  have et : ((2^i * (3*l) : ℕ) : ℝ) = 3 * X * l := by push_cast; rw [hX]; ring
  have eq : 3 * X * (l:ℝ) / l = 3 * X := mul_div_cancel_right₀ _ hl0.ne'
  rw [et, eq] at g
  rw [← hX] at he ⊢
  have he0 : 0 < e := lt_of_lt_of_le (by positivity) he
  have t1 : e / l / (3 * X * l) ≤ fluxE h0 h1 (2^i * (3*l)) / (3 * X * l) := div_le_div_of_nonneg_right h (by positivity)
  have t2 : 11/8 * exp (-(3 * X)) / (3 * X * (l:ℝ))^2 ≤ e / (3 * X * (l:ℝ))^2 := div_le_div_of_nonneg_right he (by positivity)
  have t3 : e / (6 * X) / (l:ℝ)^2 ≤ e / l / (3 * X * l) - e / (3 * X * (l:ℝ))^2 := by
    have a1 : e / l / (3 * X * l) = e / (6 * X) / (l:ℝ)^2 * 2 := by field_simp; norm_num
    have a2 : e / (3 * X * (l:ℝ))^2 = e / (6 * X) / (l:ℝ)^2 * (2 / (3 * X)) := by field_simp; norm_num
    have a3 : 2 / (3 * X) ≤ 1 := by rw [div_le_one (by positivity)]; linarith
    have a4 : 0 ≤ e / (6 * X) / (l:ℝ)^2 := by positivity
    rw [a1, a2]
    have a5 := mul_le_mul_of_nonneg_left a3 a4
    linarith
  have t4 : e / (6 * X) / (l:ℝ)^2 ≤ fluxE h0 h1 y / y := by linarith
  rw [le_div_iff₀ hy0] at t4
  refine le_trans (le_of_eq ?_) t4
  ring

/-- **An upper bound for the energy of the flux on the circle `6 l`.** -/
theorem flux_upper (hl : 1 ≤ l) (k1 : cost (Abox l (-1) β) (3*l) (6*l) ≤ 84/10000)
    (hb : Abox l 1 β (3*l) (6*l) ≤ 1001/999 * Abox l (-1) β (3*l) (6*l)) : fluxE h0 h1 (6*l) ≤ 11/5000 * (1/(l:ℝ)) := by
  have hl0 : (0:ℝ) < l := by exact_mod_cast hl
  have h3 : 2 ≤ 3*l := by omega
  have h6 : 2 ≤ 6*l := by omega
  obtain ⟨ι, lam, top, r0⟩ := h0.spec (6*l) h6
  obtain ⟨κ, mu, top', r1⟩ := h1.spec (6*l) h6
  have pos : ∀ {ι : Type} {lam : ι → ℝ} {top : ι} {W : ℕ → ℕ → ℝ}, Reads W (6*l) lam top → 0 < W (3*l) (6*l) := fun r => by
    rw [r.2 _ h3, tr_eq r.1 h3]
    exact mul_pos (pow_pos r.1.top_pos _) (by linarith [exc_nonneg r.1 (3*l)])
  have e0 := r0.log_eq h3
  have e1 := r1.log_eq h3
  have p0 : 0 ≤ log (1 + exc lam top (3*l)) := log_nonneg (by linarith [exc_nonneg r0.1 (3*l)])
  have p1 : log (1 + exc mu top' (3*l)) ≤ 27/50 * (84/10000) := by
    have a1 := r1.exc_le h3 (k1.trans (by norm_num))
    have a2 := log_le_sub_one_of_pos (show 0 < 1 + exc mu top' (3*l) by linarith [exc_nonneg r1.1 (3*l)])
    linarith
  have p2 : log (Abox l 1 β (3*l) (6*l)) ≤ 2/999 + log (Abox l (-1) β (3*l) (6*l)) := by
    have a1 := log_le_log (pos r0) hb
    rw [log_mul (by norm_num) (pos r1).ne'] at a1
    have a2 := log_le_sub_one_of_pos (show (0:ℝ) < 1001/999 by norm_num)
    linarith
  rw [fluxE_eq, h0.topv_eq h6 r0, h1.topv_eq h6 r1]
  have h7 : ((3*l : ℕ) : ℝ) * (log (lam top) - log (mu top')) ≤ 33/5000 := by rw [mul_sub]; linarith
  have h8 : log (lam top) - log (mu top') ≤ 33/5000 / ((3*l : ℕ) : ℝ) := by
    rw [le_div_iff₀ (by push_cast; positivity), mul_comm]; exact h7
  refine h8.trans (le_of_eq ?_)
  push_cast
  field_simp
  norm_num

theorem exp_neg_six : exp (-6) ≤ 1/400 := by
  have h : (400:ℝ) ≤ exp 6 := by
    have e : exp 6 = exp 1 ^ 6 := by rw [← exp_nat_mul]; norm_num
    rw [e]
    calc (400:ℝ) ≤ (2.718:ℝ)^6 := by norm_num
      _ ≤ exp 1 ^ 6 := pow_le_pow_left₀ (by norm_num) (by linarith [exp_one_gt_d9]) 6
  rw [exp_neg, one_div]
  exact inv_anti₀ (by norm_num) h

/-- **The string tension is at most `1 / (2000 l²)`.** -/
theorem tension_upper (hl : 1 ≤ l) {σ : ℝ} (hσ : |fluxE h0 h1 (6*l) - σ * ((6*l : ℕ) : ℝ)| ≤ 11/8 * exp (-(((6*l : ℕ) : ℝ)/l)) / ((6*l : ℕ) : ℝ))
    (hE : fluxE h0 h1 (6*l) ≤ 11/5000 * (1/(l:ℝ))) : σ ≤ 1 / (2000 * (l:ℝ)^2) := by
  have hl0 : (0:ℝ) < l := by exact_mod_cast hl
  have e0 : ((6*l : ℕ) : ℝ) = 6 * l := by push_cast; ring
  have e1 : 6 * (l:ℝ) / l = 6 := mul_div_cancel_right₀ _ hl0.ne'
  rw [e0, e1] at hσ
  have h1 := (abs_le.1 hσ).1
  have h2 : 11/8 * exp (-6) / (6 * (l:ℝ)) ≤ 11/8 * (1/400) / (6 * (l:ℝ)) :=
    div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left exp_neg_six (by norm_num)) (by positivity)
  have h3 : 11/8 * (1/400) / (6 * (l:ℝ)) = 11/19200 * (1/(l:ℝ)) := by field_simp; norm_num
  have h4 : σ * (6 * l) ≤ 3/1000 * (1/(l:ℝ)) := by
    have : 0 < 1/(l:ℝ) := by positivity
    linarith
  have h5 : σ ≤ 3/1000 * (1/(l:ℝ)) / (6 * l) := by rwa [le_div_iff₀ (by positivity)]
  refine h5.trans (le_of_eq ?_)
  field_simp
  norm_num

/-- For every positive number `x` there is an `i` for which the exponential in `area_of_one` and the number `flDelta i` are at most `x`. -/
theorem index_ex {x : ℝ} (hx : 0 < x) : ∃ i, 1 ≤ i ∧ flDelta i ≤ x ∧ 11/8 * exp (-(3 * 2^i)) ≤ x := by
  obtain ⟨n, hn⟩ := exists_nat_gt (1/x)
  have hn0 : (0:ℝ) < n := lt_trans (by positivity) hn
  have hN : (n:ℝ) ≤ 2^(n+1) := by exact_mod_cast ((Nat.lt_two_pow_self (n := n)).le.trans (Nat.pow_le_pow_right (by norm_num) (Nat.le_succ n)))
  have hX : (0:ℝ) < 2^(n+1) := by positivity
  have hx1 : 1 / (2:ℝ)^(n+1) ≤ x := by
    rw [div_le_iff₀ hX]
    have h1 : 1 < n * x := by rwa [div_lt_iff₀ hx] at hn
    nlinarith
  refine ⟨n+1, by omega, ?_, ?_⟩
  · unfold flDelta
    have h1 : (2016/100000 : ℝ)^(2^(n+1)) ≤ (1/2)^(2^(n+1)) := pow_le_pow_left₀ (by norm_num) (by norm_num) _
    have h2 : ((1:ℝ)/2)^(2^(n+1)) ≤ 1 / 2^(n+1) := by
      rw [one_div, inv_pow, one_div]
      refine inv_anti₀ hX ?_
      have h3 : 2^(n+1) ≤ 2^(2^(n+1)) := Nat.pow_le_pow_right (by norm_num) Nat.lt_two_pow_self.le
      exact_mod_cast h3
    have h4 : (0:ℝ) ≤ (2016/100000 : ℝ)^(2^(n+1)) := by positivity
    linarith
  · have h1 : exp (-(3 * 2^(n+1))) ≤ 1 / (3 * 2^(n+1)) := by
      rw [exp_neg, one_div]
      exact inv_anti₀ (by positivity) (by linarith [add_one_le_exp (3 * (2:ℝ)^(n+1))])
    have h2 : 1 / (3 * (2:ℝ)^(n+1)) = 1/3 * (1 / 2^(n+1)) := by ring
    rw [h2] at h1
    have h3 : (0:ℝ) < 1 / 2^(n+1) := by positivity
    linarith
end Flux
end YMR110x.Det
#print axioms YMR110x.Det.flux_all_abs
#print axioms YMR110x.Det.tension_ex
#print axioms YMR110x.Det.area_of_one
#print axioms YMR110x.Det.tension_upper
#print axioms YMR110x.Det.index_ex
