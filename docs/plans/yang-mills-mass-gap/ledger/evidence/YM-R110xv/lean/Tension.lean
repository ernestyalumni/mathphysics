import Spectra
/-!
# YM-R110xv: from one circle to a linear growth of the energy of electric flux

`Z0`, `Z1` are two strips (`Criterion.Strip`), for example the partition functions `Abox l 1 β` and `Abox l (-1) β` of the
sectors without and with one unit of electric flux.  `Strip.topv h y` is the largest member of the families that read the
strip on the circle `y`; it does not depend on the family (`topv_eq`).

* `double_identity`: `2 y log λ(y) + log (1 + exc(2y; y)) = y log λ(2y) + log (1 + exc(y; 2y))`, from the box `(y, 2y)` read in
  both directions.
* `topv_double_le`: `λ(2y) ≤ λ(y)²` in every strip.
* `flux_double`: `2 ΔE(y) - exc₀(y; 2y) / y ≤ ΔE(2y)` with `ΔE = log (λ₀ / λ₁)`.  Only the strip `Z0` has to have a gap.
* `flux_linear`: if the cost of the box `(3l, 6l)` of `Z0` is at most `.0084` and `y = 2^i * 3l`, then for every `j`
  `2^j (ΔE(y) - (11/36) (.02016)^(2^i) / y) ≤ ΔE(2^j y)`.

So one circle on which the energy of the flux is larger than an explicit small number gives a linear growth, that is a string
tension.  Nothing here says that there is such a circle.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open Real

section One
variable {Z : ℕ → ℕ → ℝ}

/-- The largest member of the families that read the strip on the circle `y` (1 if `y < 2`). -/
def Strip.topv (h : Strip Z) (y : ℕ) : ℝ :=
  if hy : 2 ≤ y then (h.spec y hy).choose_spec.choose ((h.spec y hy).choose_spec.choose_spec.choose) else 1

theorem Strip.topv_eq (h : Strip Z) {y : ℕ} (hy : 2 ≤ y) {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads Z y lam top) :
    h.topv y = lam top := by
  unfold Strip.topv
  rw [dif_pos hy]
  exact Reads.top_unique ((h.spec y hy).choose_spec.choose_spec.choose_spec) hr

theorem Strip.topv_pos (h : Strip Z) (y : ℕ) : 0 < h.topv y := by
  by_cases hy : 2 ≤ y
  · obtain ⟨ι, lam, top, hr⟩ := h.spec y hy
    rw [h.topv_eq hy hr]; exact hr.1.top_pos
  · unfold Strip.topv; rw [dif_neg hy]; exact one_pos

theorem Reads.val (h : Strip Z) {y : ℕ} (hy : 2 ≤ y) {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads Z y lam top) {x : ℕ}
    (hx : 2 ≤ x) : Z x y = h.topv y ^ x * (1 + exc lam top x) := by
  rw [h.topv_eq hy hr, hr.2 x hx, tr_eq hr.1 hx]

/-- The box `(y, 2y)` read in both directions. -/
theorem double_identity (h : Strip Z) {y : ℕ} (hy : 2 ≤ y) {ι ι' : Type} {lam : ι → ℝ} {top : ι} {lam' : ι' → ℝ} {top' : ι'}
    (hr : Reads Z y lam top) (hr' : Reads Z (2*y) lam' top') :
    (2*y : ℝ) * log (h.topv y) + log (1 + exc lam top (2*y)) = y * log (h.topv (2*y)) + log (1 + exc lam' top' y) := by
  have h2 : 2 ≤ 2*y := by omega
  have e : Z (2*y) y = Z y (2*y) := h.symm _ _ h2 hy
  rw [Reads.val h hy hr h2, Reads.val h h2 hr' hy] at e
  have e1 : 0 < 1 + exc lam top (2*y) := by linarith [exc_nonneg hr.1 (2*y)]
  have e2 : 0 < 1 + exc lam' top' y := by linarith [exc_nonneg hr'.1 y]
  have e3 := congrArg log e
  rw [log_mul (pow_pos (h.topv_pos y) _).ne' e1.ne', log_mul (pow_pos (h.topv_pos (2*y)) _).ne' e2.ne', log_pow, log_pow] at e3
  push_cast at e3
  exact e3

/-- Doubling the circle: a square of a trace is at least the trace of the square. -/
theorem Strip.sq_le (h : Strip Z) {x y : ℕ} (hx : 2 ≤ x) (hy : 2 ≤ y) : Z x (2*y) ≤ Z x y ^ 2 := by
  obtain ⟨ι, lam, top, hr⟩ := h.spec x hx
  have h2 : 2 ≤ 2*y := by omega
  rw [h.symm x (2*y) hx h2, h.symm x y hx hy, hr.2 _ h2, hr.2 _ hy]
  unfold tr
  have hs : ∀ t, 2 ≤ t → Summable fun j => lam j ^ t := fun t ht => by
    have h3 := (summable_ratio hr.1 ht).mul_left (lam top ^ t)
    refine h3.congr fun j => ?_
    rw [← mul_pow, mul_div_cancel₀ _ hr.1.top_pos.ne']
  have h4 : ∀ j, lam j ^ (2*y) ≤ lam j ^ y * ∑' i, lam i ^ y := fun j => by
    rw [two_mul, pow_add]
    exact mul_le_mul_of_nonneg_left ((hs y hy).le_tsum j fun i _ => pow_nonneg (hr.1.nonneg i) _)
      (pow_nonneg (hr.1.nonneg j) _)
  have h5 := (hs _ h2).tsum_le_tsum h4 ((hs y hy).mul_right _)
  rw [tsum_mul_right] at h5
  rw [sq]; exact h5

/-- `λ(2y) ≤ λ(y)²`. -/
theorem Strip.topv_double_le (h : Strip Z) {y : ℕ} (hy : 2 ≤ y) : h.topv (2*y) ≤ h.topv y ^ 2 := by
  have h2 : 2 ≤ 2*y := by omega
  obtain ⟨ι, lam, top, hr⟩ := h.spec y hy
  obtain ⟨ι', lam', top', hr'⟩ := h.spec (2*y) h2
  have ha := h.topv_pos y
  have hb := h.topv_pos (2*y)
  by_contra hc
  rw [not_le] at hc
  have hE : 0 ≤ exc lam top 2 := exc_nonneg hr.1 2
  have hd : 0 < h.topv (2*y) / h.topv y ^ 2 - 1 := by
    rw [sub_pos, lt_div_iff₀ (pow_pos ha 2), one_mul]; exact hc
  obtain ⟨n, hn⟩ := exists_nat_gt (((1 + exc lam top 2)^2 - 1) / (h.topv (2*y) / h.topv y ^ 2 - 1))
  rw [div_lt_iff₀ hd] at hn
  have hx : 2 ≤ n + 2 := by omega
  have h3 := h.sq_le hx hy
  rw [Reads.val h h2 hr' hx, Reads.val h hy hr hx] at h3
  have h4 : exc lam top (n+2) ≤ exc lam top 2 := exc_anti hr.1 le_rfl hx
  have h5 : h.topv (2*y) ^ (n+2) ≤ (h.topv y ^ 2) ^ (n+2) * (1 + exc lam top 2)^2 := by
    calc h.topv (2*y) ^ (n+2) ≤ h.topv (2*y) ^ (n+2) * (1 + exc lam' top' (n+2)) :=
          le_mul_of_one_le_right (pow_pos hb _).le (by linarith [exc_nonneg hr'.1 (n+2)])
      _ ≤ (h.topv y ^ (n+2) * (1 + exc lam top (n+2)))^2 := h3
      _ = (h.topv y ^ 2) ^ (n+2) * (1 + exc lam top (n+2))^2 := by ring
      _ ≤ (h.topv y ^ 2) ^ (n+2) * (1 + exc lam top 2)^2 :=
          mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by linarith [exc_nonneg hr.1 (n+2)]) (by linarith) 2)
            (pow_pos (pow_pos ha 2) _).le
  have h6 : (h.topv (2*y) / h.topv y ^ 2) ^ (n+2) ≤ (1 + exc lam top 2)^2 := by
    rw [div_pow, div_le_iff₀ (pow_pos (pow_pos ha 2) _)]
    exact h5.trans (le_of_eq (mul_comm _ _))
  have h7 := one_add_mul_le_pow (show (-2 : ℝ) ≤ h.topv (2*y) / h.topv y ^ 2 - 1 by linarith) (n+2)
  rw [add_sub_cancel] at h7
  push_cast at h7
  nlinarith
end One

section Two
variable {Z0 Z1 : ℕ → ℕ → ℝ} (h0 : Strip Z0) (h1 : Strip Z1)

/-- The energy of the flux on the circle `y`: `log (λ₀ / λ₁)`. -/
def fluxE (y : ℕ) : ℝ := log (h0.topv y / h1.topv y)

theorem fluxE_eq (y : ℕ) : fluxE h0 h1 y = log (h0.topv y) - log (h1.topv y) :=
  log_div (h0.topv_pos y).ne' (h1.topv_pos y).ne'

/-- **Doubling.**  Only the sector without flux needs a bound for its excited states. -/
theorem flux_double {y : ℕ} (hy : 2 ≤ y) {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads Z0 (2*y) lam top) :
    2 * fluxE h0 h1 y - exc lam top y / y ≤ fluxE h0 h1 (2*y) := by
  have hy0 : (0:ℝ) < y := by exact_mod_cast (show 0 < y by omega)
  obtain ⟨ι', lam', top', hr'⟩ := h0.spec y hy
  have e := double_identity h0 hy hr' hr
  have a1 : 0 ≤ log (1 + exc lam' top' (2*y)) := log_nonneg (by linarith [exc_nonneg hr'.1 (2*y)])
  have a2 : log (1 + exc lam top y) ≤ exc lam top y := by
    have := log_le_sub_one_of_pos (show 0 < 1 + exc lam top y by linarith [exc_nonneg hr.1 y])
    linarith
  have a3 : 2 * log (h0.topv y) - exc lam top y / y ≤ log (h0.topv (2*y)) := by
    rw [sub_le_iff_le_add, ← sub_le_iff_le_add', le_div_iff₀ hy0]
    nlinarith
  have a4 : log (h1.topv (2*y)) ≤ 2 * log (h1.topv y) := by
    have := log_le_log (h1.topv_pos (2*y)) (h1.topv_double_le hy)
    rwa [log_pow, Nat.cast_ofNat] at this
  rw [fluxE_eq, fluxE_eq]
  linarith

/-- The small number that the energy of the flux has to beat on the circle `2^i * 3l`. -/
def flDelta (i : ℕ) : ℝ := 11/24 * (2016/100000 : ℝ) ^ (2^i)

theorem flDelta_nonneg (i : ℕ) : 0 ≤ flDelta i := by unfold flDelta; positivity

theorem flDelta_anti (i k : ℕ) : flDelta (i+k) ≤ flDelta i := by
  unfold flDelta
  refine mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one (by norm_num) (by norm_num) ?_) (by norm_num)
  exact Nat.pow_le_pow_right (by norm_num) (by omega)

/-- The sum over the excited states without flux at the time `M` on the circle `2M`, `M = 2^i * 3l`. -/
theorem exc_flDelta {l : ℕ} (hl : 1 ≤ l) (hk : cost Z0 (3*l) (6*l) ≤ 84/10000) (h : Strip Z0) (i : ℕ) {ι : Type} {lam : ι → ℝ}
    {top : ι} (hr : Reads Z0 (2 * (2^i * (3*l))) lam top) : exc lam top (2^i * (3*l)) ≤ flDelta i := by
  have e : kap Z0 (3*l) = cost Z0 (3*l) (6*l) := by unfold kap; congr 1; ring
  have hk' : kap Z0 (3*l) ≤ 84/10000 := by rw [e]; exact hk
  have hn : 2 ≤ 3*l := by omega
  have k0 := kap_nonneg h hn
  have hit := kap_iterate h hn (by linarith) i
  have hq0 : 0 ≤ 12/5 * kap Z0 (3*l) := by linarith
  have hp : (12/5 * kap Z0 (3*l)) ^ (2^i) ≤ (2016/100000 : ℝ) ^ (2^i) := pow_le_pow_left₀ hq0 (by linarith) _
  have hp1 : (2016/100000 : ℝ) ^ (2^i) ≤ 2016/100000 := pow_le_of_le_one (by norm_num) (by norm_num) (Nat.two_pow_pos i).ne'
  have hM : 2 ≤ 2^i * (3*l) := hn.trans (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos i))
  have hb := between h hM (by linarith) le_rfl (by omega) hr
  unfold flDelta
  linarith

/-- **Linear growth from one circle.** -/
theorem flux_linear {l : ℕ} (hl : 1 ≤ l) (hk : cost Z0 (3*l) (6*l) ≤ 84/10000) (i j : ℕ) :
    2^j * (fluxE h0 h1 (2^i * (3*l)) - 2/3 * flDelta i / ((2^i * (3*l) : ℕ) : ℝ)) ≤ fluxE h0 h1 (2^j * (2^i * (3*l))) := by
  have hn : 2 ≤ 3*l := by omega
  set M := 2^i * (3*l) with hMd
  have hM : 2 ≤ M := hn.trans (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos i))
  have hM0 : (0:ℝ) < (M:ℝ) := by exact_mod_cast (show 0 < M by omega)
  have hd := flDelta_nonneg i
  -- the exact form of the induction
  have key : ∀ j : ℕ, 2^j * (fluxE h0 h1 M - 2/3 * (1 - (1/4:ℝ)^j) * flDelta i / M) ≤ fluxE h0 h1 (2^j * M) := by
    intro j
    induction j with
    | zero => simp
    | succ j ih =>
      have hy : 2 ≤ 2^j * M := hM.trans (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos j))
      have e1 : 2^j * M = 2^(i+j) * (3*l) := by rw [hMd, pow_add]; ring
      obtain ⟨ι, lam, top, hr⟩ := h0.spec (2 * (2^j * M)) (by omega)
      have h2 := flux_double h0 h1 hy hr
      have h3 : exc lam top (2^j * M) ≤ flDelta i := by
        have hr2 : Reads Z0 (2 * (2^(i+j) * (3*l))) lam top := by rw [← e1]; exact hr
        have h4 := exc_flDelta hl hk h0 (i+j) hr2
        rw [← e1] at h4
        exact h4.trans (flDelta_anti i j)
      have h5 : exc lam top (2^j * M) / ((2^j * M : ℕ) : ℝ) ≤ flDelta i / (2^j * M) := by
        push_cast
        exact div_le_div_of_nonneg_right h3 (by positivity)
      have e2 : 2 * (2^j * M) = 2^(j+1) * M := by rw [pow_succ]; ring
      rw [e2] at h2
      refine le_trans (le_of_eq ?_) ((sub_le_sub (mul_le_mul_of_nonneg_left ih (by norm_num : (0:ℝ) ≤ 2)) h5).trans h2)
      have e3 : (2:ℝ)^j * (1/4)^j * 2^j = 1 := by rw [← mul_pow, ← mul_pow]; norm_num
      have h2j : (0:ℝ) < 2^j := by positivity
      have e4 : (1/4 : ℝ)^j = 1 / (2^j * 2^j) := by rw [eq_div_iff (by positivity)]; linarith
      rw [pow_succ (1/4 : ℝ), e4, pow_succ (2:ℝ)]
      field_simp
      ring
  refine le_trans ?_ (key j)
  refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  have h6 : 2/3 * (1 - (1/4:ℝ)^j) * flDelta i / M ≤ 2/3 * flDelta i / M := by
    refine div_le_div_of_nonneg_right ?_ hM0.le
    have h7 : 0 ≤ (1/4:ℝ)^j := by positivity
    nlinarith
  linarith
end Two

end YMR110x
#print axioms YMR110x.double_identity
#print axioms YMR110x.Strip.topv_double_le
#print axioms YMR110x.flux_double
#print axioms YMR110x.flux_linear
