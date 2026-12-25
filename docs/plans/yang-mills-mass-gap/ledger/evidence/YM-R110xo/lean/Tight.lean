import Criterion
/-!
# YM-R110x, the limit of the spectrum: tightness on every circle

`exc_circle`: if the cost `kap Z n` of the box `(n, 2n)` is at most 1/19, then on every circle of length `y ≥ 2n` the sum `exc`
over the excited eigenvalues at the time `n` satisfies `log (1 + exc) ≤ kap Z n * (y / n)`.  The bound does not depend on the lattice
spacing if `y / n` is fixed.  `exc_tight` in `Spectra.lean` has a bound without the factor `y / n`, but at a time that grows with `y`.

Real analysis about families of numbers.  No lattice theory is formalized here.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open Real

variable {Z : ℕ → ℕ → ℝ} {n y : ℕ}

/-- The cost of doubling the time `M` on a circle of length `y ≥ 2M`, from the box `(M, 2M)`: it grows at most like `y`. -/
theorem cost_long (h : Strip Z) {M : ℕ} (hM : 2 ≤ M) (hk : kap Z M ≤ 1/19) (h1 : 2*M ≤ y) :
    cost Z M y ≤ (y : ℝ) / (2*M) * (kap Z M + (27/50 * kap Z M) ^ 2) := by
  have hM2 : 2 ≤ 2*M := by omega
  have hy : 2 ≤ y := by omega
  obtain ⟨ι₁, l₁, t₁, r₁⟩ := h.spec M hM
  obtain ⟨ι₂, l₂, t₂, r₂⟩ := h.spec (2*M) hM2
  have s₁ := r₁.1
  have s₂ := r₂.1
  set γ := 2 * log (l₁ t₁) - log (l₂ t₂) with hγ
  have G : ∀ z, 2 ≤ z → cost Z M z = z * γ + 2 * log (1 + exc l₁ t₁ z) - log (1 + exc l₂ t₂ z) := by
    intro z hz
    unfold cost
    rw [h.symm M z hM hz, h.symm (2*M) z hM2 hz, r₁.log_eq hz, r₂.log_eq hz, hγ]
    ring
  have pos1 : ∀ z, 0 ≤ log (1 + exc l₁ t₁ z) := fun z => log_nonneg (by linarith [exc_nonneg s₁ z])
  have pos2 : ∀ z, 0 ≤ log (1 + exc l₂ t₂ z) := fun z => log_nonneg (by linarith [exc_nonneg s₂ z])
  have mono : ∀ z z', 2 ≤ z → z ≤ z' → log (1 + exc l₁ t₁ z') ≤ log (1 + exc l₁ t₁ z) := fun z z' hz hzz =>
    log_le_log (by linarith [exc_nonneg s₁ z']) (by linarith [exc_anti s₁ hz hzz])
  have at2 : kap Z M = ((2*M : ℕ) : ℝ) * γ + 2 * log (1 + exc l₁ t₁ (2*M)) - log (1 + exc l₂ t₂ (2*M)) := G (2*M) hM2
  have e1 : exc l₂ t₂ M ≤ 27/50 * kap Z M := r₂.exc_le hM (by change kap Z M ≤ _; linarith)
  have e2 : exc l₂ t₂ (2*M) ≤ (27/50 * kap Z M) ^ 2 :=
    (exc_double s₂ hM).trans (pow_le_pow_left₀ (exc_nonneg s₂ M) e1 2)
  have e3 : log (1 + exc l₂ t₂ (2*M)) ≤ exc l₂ t₂ (2*M) := by
    have := log_le_sub_one_of_pos (show 0 < 1 + exc l₂ t₂ (2*M) by linarith [exc_nonneg s₂ (2*M)])
    linarith
  have hb : ((2*M : ℕ) : ℝ) * γ + 2 * log (1 + exc l₁ t₁ (2*M)) ≤ kap Z M + (27/50 * kap Z M) ^ 2 := by linarith
  have hM0 : (0:ℝ) < 2 * (M:ℝ) := by
    have : (0:ℝ) < (M:ℝ) := Nat.cast_pos.2 (by omega)
    linarith
  have hq : (1:ℝ) ≤ (y:ℝ) / (2*M) := by
    rw [le_div_iff₀ hM0]
    have : ((2*M : ℕ) : ℝ) ≤ (y : ℝ) := Nat.cast_le.2 h1
    push_cast at this
    linarith
  have hyγ : (y:ℝ) * γ = (y:ℝ) / (2*M) * (((2*M : ℕ) : ℝ) * γ) := by
    push_cast
    field_simp
  have hL : 2 * log (1 + exc l₁ t₁ y) ≤ (y:ℝ) / (2*M) * (2 * log (1 + exc l₁ t₁ (2*M))) := by
    have m := mono (2*M) y hM2 h1
    have p := mul_nonneg (sub_nonneg.2 hq) (pos1 (2*M))
    linarith
  have hfin := mul_le_mul_of_nonneg_left hb (by linarith : (0:ℝ) ≤ (y:ℝ) / (2*M))
  rw [mul_add] at hfin
  rw [G y hy]
  linarith [pos2 y]

theorem exc_scale (h : Strip Z) (i : ℕ) : ∀ {n y : ℕ}, 2 ≤ n → kap Z n ≤ 1/19 → 2^i * (2*n) ≤ y → y ≤ 2^i * (4*n) →
    ∀ {ι : Type} {lam : ι → ℝ} {top : ι}, Reads Z y lam top → log (1 + exc lam top n) ≤ kap Z n * ((y:ℝ) / n) := by
  induction i with
  | zero =>
    intro n y hn hk h1 h2 ι lam top hr
    rw [pow_zero, one_mul] at h1 h2
    have hb := between h hn hk h1 h2 hr
    have hk0 := kap_nonneg h hn
    have hl := log_le_sub_one_of_pos (show 0 < 1 + exc lam top n by linarith [exc_nonneg hr.1 n])
    have hn0 : (0:ℝ) < (n:ℝ) := Nat.cast_pos.2 (by omega)
    have hq : (2:ℝ) ≤ (y:ℝ) / n := by
      rw [le_div_iff₀ hn0]
      have : ((2*n : ℕ) : ℝ) ≤ (y : ℝ) := Nat.cast_le.2 h1
      push_cast at this
      linarith
    have := mul_le_mul_of_nonneg_left hq hk0
    linarith
  | succ i ih =>
    intro n y hn hk h1 h2 ι lam top hr
    have hk0 := kap_nonneg h hn
    have hp : 1 ≤ 2^(i+1) := Nat.one_le_two_pow
    have hy : 2*n ≤ y := by
      calc 2*n = 1 * (2*n) := by ring
        _ ≤ 2^(i+1) * (2*n) := Nat.mul_le_mul_right _ hp
        _ ≤ y := h1
    have h2n : 2 ≤ 2*n := by omega
    have hks := kap_step h hn hk
    have hk2 : kap Z (2*n) ≤ kap Z n := by nlinarith
    have hk20 := kap_nonneg h h2n
    have ih' := ih h2n (hk2.trans hk) (le_trans (le_of_eq (by ring)) h1) (h2.trans (le_of_eq (by ring))) hr
    have hc := cost_long h hn hk hy
    have hcost := hr.cost_eq hn
    have hn0 : (0:ℝ) < (n:ℝ) := Nat.cast_pos.2 (by omega)
    obtain ⟨Q, hQ⟩ : ∃ Q : ℝ, Q = (y:ℝ) / n := ⟨_, rfl⟩
    have hQ0 : 0 ≤ Q := by rw [hQ]; positivity
    have e1 : (y:ℝ) / (2*n) = Q / 2 := by rw [hQ]; field_simp
    have e2 : (y:ℝ) / ((2*n : ℕ) : ℝ) = Q / 2 := by push_cast; exact e1
    rw [e2] at ih'
    rw [e1, hcost] at hc
    rw [← hQ]
    have h3 : (27/50 * kap Z n) ^ 2 ≤ kap Z n := by nlinarith
    have h4 : kap Z (2*n) * (Q/2) ≤ kap Z n * (Q/2) := mul_le_mul_of_nonneg_right hk2 (by linarith)
    have h5 : Q/2 * (kap Z n + (27/50 * kap Z n) ^ 2) ≤ Q/2 * (2 * kap Z n) :=
      mul_le_mul_of_nonneg_left (by linarith) (by linarith)
    have h6 := mul_nonneg hk0 hQ0
    nlinarith

/-- **Tightness on every circle.** -/
theorem exc_circle (h : Strip Z) (hn : 2 ≤ n) (hk : kap Z n ≤ 1/19) (hy : 2*n ≤ y) {ι : Type} {lam : ι → ℝ} {top : ι}
    (hr : Reads Z y lam top) : log (1 + exc lam top n) ≤ kap Z n * ((y:ℝ) / n) := by
  set i := Nat.log 2 (y / (2*n)) with hi
  have hn2 : 0 < 2*n := by omega
  have hd : y / (2*n) ≠ 0 := (Nat.div_pos hy hn2).ne'
  have lo : 2^i * (2*n) ≤ y := (Nat.le_div_iff_mul_le hn2).1 (Nat.pow_log_le_self 2 hd)
  have hi' : y ≤ 2^i * (4*n) := by
    have h1 : y / (2*n) < 2^(i+1) := Nat.lt_pow_succ_log_self (by norm_num) _
    have h2 := (Nat.div_lt_iff_lt_mul hn2).1 h1
    calc y ≤ 2^(i+1) * (2*n) := h2.le
      _ = 2^i * (4*n) := by ring
  exact exc_scale h i hn hk lo hi' hr

/-- The numbers of Theorem 1: on the circle of `j ≥ 6` units `l` the sum at the time `3l` is at most `exp j`, for every `l`. -/
theorem exc_three (h : Strip Z) {l : ℕ} (hl : 1 ≤ l) (hk : cost Z (3*l) (6*l) ≤ 84/10000) {j : ℕ} (hj : 6 ≤ j)
    {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads Z (j*l) lam top) : exc lam top (3*l) ≤ Real.exp j := by
  have e : kap Z (3*l) = cost Z (3*l) (6*l) := by unfold kap; congr 1; ring
  have hk' : kap Z (3*l) ≤ 84/10000 := by rw [e]; exact hk
  have hn : 2 ≤ 3*l := by omega
  have hy : 2*(3*l) ≤ j*l := by
    calc 2*(3*l) = 6*l := by ring
      _ ≤ j*l := Nat.mul_le_mul_right _ hj
  have h1 := exc_circle h hn (by linarith) hy hr
  have hl0 : (0:ℝ) < (l:ℝ) := Nat.cast_pos.2 (by omega)
  have e2 : ((j*l : ℕ) : ℝ) / ((3*l : ℕ) : ℝ) = (j:ℝ) / 3 := by
    push_cast
    field_simp
  rw [e2] at h1
  have hj0 : (0:ℝ) ≤ (j:ℝ) := Nat.cast_nonneg j
  have h2 : log (1 + exc lam top (3*l)) ≤ (j:ℝ) := by
    have := mul_le_mul_of_nonneg_right hk' (by linarith : (0:ℝ) ≤ (j:ℝ)/3)
    linarith
  have h3 : 0 < 1 + exc lam top (3*l) := by linarith [exc_nonneg hr.1 (3*l)]
  have h4 := (log_le_iff_le_exp h3).1 h2
  linarith

end YMR110x
#print axioms YMR110x.exc_circle
#print axioms YMR110x.exc_three
