import Criterion
/-!
# YM-R110ya, part 1: the lowest mass from above on every long circle

Real analysis on a `Strip` (`Criterion.lean`); no lattice theory.  For the circle `y` let `a y` be the logarithm of the largest eigenvalue
and `s y x` the trace of the `x`-th power without it, in units of it (`Levels`).  A box can be read in two directions:

  `x * a y + log (1 + s y x) = y * a x + log (1 + s x y)`   (`Levels.swap`).

* `Levels.upper`, `Levels.lower`: `a u / u` hardly depends on the circle `u ≥ 2 n`;
* `Levels.log_upper`, `Levels.log_lower`: `log (1 + s y x)` grows in proportion to the length `y` of the circle, up to small errors;
* `circle_step`: from one circle `Y` with a light excited state to a circle `y ≥ Y`.  The length `y` drops out;
* **`circles_core`**: if one circle has an excited state of mass at most `m₀ + U`, every longer circle has one of mass at most
  `m₀ + 3 (U + D)`.  Here `m₀` is the bound from below that holds on all circles (`all_circles`), and `D` is a small loss.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open Real

/-- If `x * c` is bounded for all large `x`, then `c ≤ 0`. -/
theorem nonpos_of_bound {c B : ℝ} (h : ∀ x : ℕ, 2 ≤ x → (x:ℝ) * c ≤ B) : c ≤ 0 := by
  by_contra hc
  have hc0 : 0 < c := not_le.1 hc
  obtain ⟨x, hx⟩ := exists_nat_gt (|B| / c + 2)
  have hq : 0 ≤ |B| / c := div_nonneg (abs_nonneg B) hc0.le
  have hx2 : 2 ≤ x := by
    have : (2:ℝ) ≤ x := by linarith
    exact_mod_cast this
  have h1 : |B| / c < x := by linarith
  rw [div_lt_iff₀ hc0] at h1
  linarith [h x hx2, le_abs_self B]

/-! ### The largest eigenvalue and the rest of the trace, for every circle -/

/-- `a y` is the logarithm of the largest eigenvalue on the circle `y`, `s y x` the trace of the `x`-th power without it, in units
of it.  Both do not depend on the family that reads the circle. -/
structure Levels (Z : ℕ → ℕ → ℝ) (a : ℕ → ℝ) (s : ℕ → ℕ → ℝ) : Prop where
  read : ∀ (y : ℕ) (ι : Type) (lam : ι → ℝ) (top : ι), 2 ≤ y → Reads Z y lam top →
    log (lam top) = a y ∧ ∀ x, 2 ≤ x → exc lam top x = s y x

section
variable {Z : ℕ → ℕ → ℝ} {a : ℕ → ℝ} {s : ℕ → ℕ → ℝ} {n : ℕ} {m₀ : ℝ}

theorem Reads.log_top_le {y : ℕ} {ι κ : Type} {lam : ι → ℝ} {top : ι} {mu : κ → ℝ} {top' : κ} (h : Reads Z y lam top)
    (h' : Reads Z y mu top') : log (lam top) ≤ log (mu top') := by
  have h1 : log (lam top) - log (mu top') ≤ 0 := nonpos_of_bound (B := log (1 + exc mu top' 2)) fun x hx => by
    have e1 := h.log_eq hx
    have e2 := h'.log_eq hx
    have p1 : 0 ≤ log (1 + exc lam top x) := log_nonneg (by linarith [exc_nonneg h.1 x])
    have p2 : log (1 + exc mu top' x) ≤ log (1 + exc mu top' 2) :=
      log_le_log (by linarith [exc_nonneg h'.1 x]) (by linarith [exc_anti h'.1 le_rfl hx])
    rw [mul_sub]
    linarith
  linarith

theorem Reads.unique {y : ℕ} {ι κ : Type} {lam : ι → ℝ} {top : ι} {mu : κ → ℝ} {top' : κ} (h : Reads Z y lam top)
    (h' : Reads Z y mu top') : log (lam top) = log (mu top') ∧ ∀ x, 2 ≤ x → exc lam top x = exc mu top' x := by
  have e : log (lam top) = log (mu top') := le_antisymm (h.log_top_le h') (h'.log_top_le h)
  refine ⟨e, fun x hx => ?_⟩
  have e1 := h.log_eq hx
  have e2 := h'.log_eq hx
  rw [e] at e1
  have e3 : log (1 + exc lam top x) = log (1 + exc mu top' x) := by linarith
  have p1 : 0 < 1 + exc lam top x := by linarith [exc_nonneg h.1 x]
  have p2 : 0 < 1 + exc mu top' x := by linarith [exc_nonneg h'.1 x]
  have e4 := congrArg exp e3
  rw [exp_log p1, exp_log p2] at e4
  linarith

theorem Strip.levels (h : Strip Z) : ∃ (a : ℕ → ℝ) (s : ℕ → ℕ → ℝ), Levels Z a s := by
  classical
  choose ι lam top hr using h.spec
  refine ⟨fun y => if hy : 2 ≤ y then log (lam y hy (top y hy)) else 0,
    fun y x => if hy : 2 ≤ y then exc (lam y hy) (top y hy) x else 0, ⟨fun y κ mu top' hy h' => ?_⟩⟩
  obtain ⟨e1, e2⟩ := h'.unique (hr y hy)
  constructor
  · simpa only [dif_pos hy] using e1
  · intro x hx
    simpa only [dif_pos hy] using e2 x hx

namespace Levels

theorem nonneg (h : Strip Z) (H : Levels Z a s) {x y : ℕ} (hy : 2 ≤ y) (hx : 2 ≤ x) : 0 ≤ s y x := by
  obtain ⟨ι, lam, top, hr⟩ := h.spec y hy
  rw [← (H.read y ι lam top hy hr).2 x hx]
  exact exc_nonneg hr.1 x

theorem anti (h : Strip Z) (H : Levels Z a s) {x x' y : ℕ} (hy : 2 ≤ y) (hx : 2 ≤ x) (hxx : x ≤ x') : s y x' ≤ s y x := by
  obtain ⟨ι, lam, top, hr⟩ := h.spec y hy
  rw [← (H.read y ι lam top hy hr).2 x hx, ← (H.read y ι lam top hy hr).2 x' (hx.trans hxx)]
  exact exc_anti hr.1 hx hxx

theorem log_eq (h : Strip Z) (H : Levels Z a s) {x y : ℕ} (hx : 2 ≤ x) (hy : 2 ≤ y) :
    log (Z x y) = x * a y + log (1 + s y x) := by
  obtain ⟨ι, lam, top, hr⟩ := h.spec y hy
  obtain ⟨e1, e2⟩ := H.read y ι lam top hy hr
  rw [hr.log_eq hx, e1, e2 x hx]

/-- A box read in both directions. -/
theorem swap (h : Strip Z) (H : Levels Z a s) {x y : ℕ} (hx : 2 ≤ x) (hy : 2 ≤ y) :
    x * a y + log (1 + s y x) = y * a x + log (1 + s x y) := by
  rw [← H.log_eq h hx hy, ← H.log_eq h hy hx, h.symm x y hx hy]

theorem log_pos (h : Strip Z) (H : Levels Z a s) {x y : ℕ} (hy : 2 ≤ y) (hx : 2 ≤ x) : 0 ≤ log (1 + s y x) :=
  log_nonneg (by linarith [H.nonneg h hy hx])

theorem log_le (h : Strip Z) (H : Levels Z a s) {x y : ℕ} (hy : 2 ≤ y) (hx : 2 ≤ x) : log (1 + s y x) ≤ s y x := by
  have := log_le_sub_one_of_pos (show 0 < 1 + s y x by linarith [H.nonneg h hy hx])
  linarith

/-- Doubling the circle at most squares the largest eigenvalue. -/
theorem double (h : Strip Z) (H : Levels Z a s) {u : ℕ} (hu : 2 ≤ u) : a (2*u) ≤ 2 * a u := by
  have hu2 : 2 ≤ 2*u := by omega
  have h1 : a (2*u) - 2 * a u ≤ 0 := nonpos_of_bound (B := 2 * log (1 + s u 2)) fun z hz => by
    have hc := cost_nonneg h hu hz
    unfold cost at hc
    rw [h.symm u z hu hz, h.symm (2*u) z hu2 hz, H.log_eq h hz hu, H.log_eq h hz hu2] at hc
    have p1 : log (1 + s u z) ≤ log (1 + s u 2) :=
      log_le_log (by linarith [H.nonneg h hu hz]) (by linarith [H.anti h hu le_rfl hz])
    have p2 := H.log_pos h hu2 hz
    rw [mul_sub]
    linarith
  linarith
end Levels

/-- The free energy per length of the circle. -/
def fr (a : ℕ → ℝ) (y : ℕ) : ℝ := a y / y

theorem Levels.diff (h : Strip Z) (H : Levels Z a s) {x y : ℕ} (hx : 2 ≤ x) (hy : 2 ≤ y) :
    (x:ℝ) * y * (fr a x - fr a y) = log (1 + s y x) - log (1 + s x y) := by
  have e := H.swap h hx hy
  have hx0 : (x:ℝ) ≠ 0 := Nat.cast_ne_zero.2 (by omega)
  have hy0 : (y:ℝ) ≠ 0 := Nat.cast_ne_zero.2 (by omega)
  have e1 : (x:ℝ) * y * (fr a x - fr a y) = y * a x * (x / x) - x * a y * (y / y) := by unfold fr; ring
  rw [e1, div_self hx0, div_self hy0]
  linarith

theorem Levels.fr_double (h : Strip Z) (H : Levels Z a s) {u : ℕ} (hu : 2 ≤ u) : fr a (2*u) ≤ fr a u := by
  unfold fr
  calc a (2*u) / ((2*u : ℕ) : ℝ) ≤ 2 * a u / ((2*u : ℕ) : ℝ) := div_le_div_of_nonneg_right (H.double h hu) (Nat.cast_nonneg _)
    _ = a u / u := by push_cast; exact mul_div_mul_left _ _ two_ne_zero

/-! ### What `all_circles` gives -/

/-- If all excited ratios are at most `ρ`, the trace falls at least like `ρ ^ x`. -/
theorem exc_shift {ι : Type*} {lam : ι → ℝ} {top : ι} {x x' : ℕ} {ρ : ℝ} (h : Spectrum lam top) (hx : 2 ≤ x') (hxx : x' ≤ x)
    (hρ : ∀ i, i ≠ top → lam i / lam top ≤ ρ) : exc lam top x ≤ ρ ^ (x - x') * exc lam top x' := by
  classical
  have h1 : ∀ j, (if j = top then 0 else (lam j / lam top) ^ x) ≤ ρ ^ (x - x') * (if j = top then 0 else (lam j / lam top) ^ x') := by
    intro j
    split_ifs with hj
    · rw [mul_zero]
    · calc (lam j / lam top) ^ x = (lam j / lam top) ^ (x - x') * (lam j / lam top) ^ x' := by
            rw [← pow_add, Nat.sub_add_cancel hxx]
        _ ≤ ρ ^ (x - x') * (lam j / lam top) ^ x' :=
            mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (ratio_nonneg h j) (hρ j hj) _) (pow_nonneg (ratio_nonneg h j) _)
  have h2 := (summable_exc h (hx.trans hxx)).tsum_le_tsum h1 ((summable_exc h hx).mul_left _)
  rw [tsum_mul_left] at h2
  exact h2

theorem dyadic {y : ℕ} (hn : 0 < n) (hy : 2*n ≤ y) : ∃ i : ℕ, 2 * (2^i * n) ≤ y ∧ y ≤ 4 * (2^i * n) := by
  have hn2 : 0 < 2*n := by omega
  have hd : y / (2*n) ≠ 0 := (Nat.div_pos hy hn2).ne'
  refine ⟨Nat.log 2 (y / (2*n)), ?_, ?_⟩
  · have h1 : 2^(Nat.log 2 (y / (2*n))) ≤ y / (2*n) := Nat.pow_log_le_self 2 hd
    have h2 := (Nat.le_div_iff_mul_le hn2).1 h1
    calc 2 * (2^(Nat.log 2 (y / (2*n))) * n) = 2^(Nat.log 2 (y / (2*n))) * (2*n) := by ring
      _ ≤ y := h2
  · have h1 : y / (2*n) < 2^(Nat.log 2 (y / (2*n)) + 1) := Nat.lt_pow_succ_log_self (by norm_num) _
    have h2 := (Nat.div_lt_iff_lt_mul hn2).1 h1
    calc y ≤ 2^(Nat.log 2 (y / (2*n)) + 1) * (2*n) := h2.le
      _ = 4 * (2^(Nat.log 2 (y / (2*n))) * n) := by ring

theorem tetradic {Y y : ℕ} (hY : 0 < Y) (hy : Y ≤ y) : ∃ i : ℕ, 4^i * Y ≤ y ∧ y ≤ 4 * (4^i * Y) := by
  have hd : y / Y ≠ 0 := (Nat.div_pos hy hY).ne'
  refine ⟨Nat.log 4 (y / Y), (Nat.le_div_iff_mul_le hY).1 (Nat.pow_log_le_self 4 hd), ?_⟩
  have h1 : y / Y < 4^(Nat.log 4 (y / Y) + 1) := Nat.lt_pow_succ_log_self (by norm_num) _
  have h2 := (Nat.div_lt_iff_lt_mul hY).1 h1
  calc y ≤ 4^(Nat.log 4 (y / Y) + 1) * Y := h2.le
    _ = 4 * (4^(Nat.log 4 (y / Y)) * Y) := by ring

theorem kap_small (h3 : 3 ≤ m₀ * n) (hm : 12/5 * kap Z n ≤ exp (-(m₀ * n))) : kap Z n ≤ 1/19 := by
  have h1 : exp (-(m₀ * n)) ≤ exp (-3) := exp_le_exp.2 (by linarith)
  have h2 : exp (-3) ≤ 1/8 := by
    have a1 : (2:ℝ) ≤ exp 1 := by linarith [add_one_le_exp (1:ℝ)]
    have a2 : exp 3 = exp 1 ^ 3 := by rw [← exp_nat_mul]; norm_num
    have a3 : (8:ℝ) ≤ exp 3 := by
      rw [a2]
      calc (8:ℝ) = 2 ^ 3 := by norm_num
        _ ≤ exp 1 ^ 3 := pow_le_pow_left₀ (by norm_num) a1 3
    rw [exp_neg, one_div]
    exact inv_anti₀ (by norm_num) a3
  linarith

/-- On every circle of length at least `2 n`, every excited ratio is at most `exp (-m₀)`. -/
theorem ratio_circ (h : Strip Z) (hn : 2 ≤ n) (h3 : 3 ≤ m₀ * n) (hm : 12/5 * kap Z n ≤ exp (-(m₀ * n))) {y : ℕ} (hy : 2*n ≤ y)
    {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads Z y lam top) {j : ι} (hj : j ≠ top) : lam j / lam top ≤ exp (-m₀) := by
  have h1 := all_circles h hn (kap_small h3 hm) hy hr hj
  have e : exp (-(m₀ * n)) = exp (-m₀) ^ n := by rw [← exp_nat_mul]; congr 1; ring
  have h2 : (lam j / lam top) ^ n ≤ exp (-m₀) ^ n := by rw [← e]; exact h1.trans hm
  exact (pow_le_pow_iff_left₀ (ratio_nonneg hr.1 j) (exp_pos _).le (by omega : n ≠ 0)).1 h2

/-- On the circle `y ≥ 2 n`, at every time `t ≥ y / 2`, the excited part of the trace is at most `(11/24) exp (-m₀ t)`. -/
theorem small_exc (h : Strip Z) (hn : 2 ≤ n) (h3 : 3 ≤ m₀ * n) (hm : 12/5 * kap Z n ≤ exp (-(m₀ * n))) {y t : ℕ} (hy : 2*n ≤ y)
    (ht : y ≤ 2*t) {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads Z y lam top) : exc lam top t ≤ 11/24 * exp (-(m₀ * t)) := by
  have hk := kap_small h3 hm
  have hk0 := kap_nonneg h hn
  have hq0 : 0 ≤ 12/5 * kap Z n := by linarith
  have hq1 : 12/5 * kap Z n ≤ 1 := by linarith
  obtain ⟨i, lo, hi⟩ := dyadic (by omega) hy
  have hM : 2 ≤ 2^i * n := hn.trans (Nat.le_mul_of_pos_left n (Nat.two_pow_pos i))
  have hit := kap_iterate h hn hk i
  have h1 : (12/5 * kap Z n) ^ (2^i) ≤ 12/5 * kap Z n := pow_le_of_le_one hq0 hq1 (Nat.two_pow_pos i).ne'
  have hb := between h hM (by linarith) lo hi hr
  have p1 : (12/5 * kap Z n) ^ (2^i) ≤ exp (-(m₀ * n)) ^ (2^i) := pow_le_pow_left₀ hq0 hm _
  have p2 : exp (-(m₀ * n)) ^ (2^i) = exp (-(m₀ * ((2^i * n : ℕ) : ℝ))) := by
    rw [← exp_nat_mul]; congr 1; push_cast; ring
  rw [p2] at p1
  obtain ⟨M, hMd⟩ : ∃ M : ℕ, M = 2^i * n := ⟨_, rfl⟩
  rw [← hMd] at lo hM hit hb p1
  have hMt : M ≤ t := by omega
  have b1 : exc lam top M ≤ 11/24 * exp (-(m₀ * M)) := by linarith
  have b2 := exc_shift hr.1 hM hMt fun j hj => ratio_circ h hn h3 hm hy hr hj
  have b3 : exp (-m₀) ^ (t - M) * exp (-(m₀ * M)) = exp (-(m₀ * t)) := by
    rw [← exp_nat_mul, ← exp_add]; congr 1; rw [Nat.cast_sub hMt]; ring
  calc exc lam top t ≤ exp (-m₀) ^ (t - M) * exc lam top M := b2
    _ ≤ exp (-m₀) ^ (t - M) * (11/24 * exp (-(m₀ * M))) := mul_le_mul_of_nonneg_left b1 (pow_nonneg (exp_pos _).le _)
    _ = 11/24 * (exp (-m₀) ^ (t - M) * exp (-(m₀ * M))) := by ring
    _ = 11/24 * exp (-(m₀ * t)) := by rw [b3]

theorem m_pos (h3 : 3 ≤ m₀ * n) : 0 < m₀ := by
  by_contra hc
  have h1 : m₀ * n ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (not_lt.1 hc) (Nat.cast_nonneg n)
  linarith

theorem E_anti (hm0 : 0 < m₀) {t t' : ℕ} (h : t ≤ t') : exp (-(m₀ * t')) ≤ exp (-(m₀ * t)) := by
  have h1 : (t:ℝ) ≤ t' := Nat.cast_le.2 h
  have h2 := mul_le_mul_of_nonneg_left h1 hm0.le
  exact exp_le_exp.2 (by linarith)

theorem Levels.small (h : Strip Z) (H : Levels Z a s) (hn : 2 ≤ n) (h3 : 3 ≤ m₀ * n) (hm : 12/5 * kap Z n ≤ exp (-(m₀ * n)))
    {y t : ℕ} (hy : 2*n ≤ y) (ht : y ≤ 2*t) : log (1 + s y t) ≤ 11/24 * exp (-(m₀ * t)) := by
  have hy2 : 2 ≤ y := by omega
  have ht2 : 2 ≤ t := by omega
  refine (H.log_le h hy2 ht2).trans ?_
  obtain ⟨ι, lam, top, hr⟩ := h.spec y hy2
  rw [← (H.read y ι lam top hy2 hr).2 t ht2]
  exact small_exc h hn h3 hm hy ht hr

/-! ### The free energy per length -/

theorem Levels.upper_near (h : Strip Z) (H : Levels Z a s) (hn : 2 ≤ n) (h3 : 3 ≤ m₀ * n) (hm : 12/5 * kap Z n ≤ exp (-(m₀ * n)))
    {u v : ℕ} (hu : 2*n ≤ u) (huv : u ≤ v) (hv : v ≤ 2*u) : (u:ℝ) * v * (fr a u - fr a v) ≤ 11/24 * exp (-(m₀ * u)) := by
  have hu2 : 2 ≤ u := by omega
  have hv2 : 2 ≤ v := by omega
  rw [H.diff h hu2 hv2]
  have p1 := H.small h hn h3 hm (y := v) (t := u) (by omega) hv
  have p2 := H.log_pos h hu2 hv2
  linarith

theorem Levels.lower_near (h : Strip Z) (H : Levels Z a s) (hn : 2 ≤ n) (h3 : 3 ≤ m₀ * n) (hm : 12/5 * kap Z n ≤ exp (-(m₀ * n)))
    {u v : ℕ} (hu : 2*n ≤ u) (huv : u ≤ v) : -(11/24 * exp (-(m₀ * v))) ≤ (u:ℝ) * v * (fr a u - fr a v) := by
  have hu2 : 2 ≤ u := by omega
  have hv2 : 2 ≤ v := by omega
  rw [H.diff h hu2 hv2]
  have p1 := H.small h hn h3 hm (y := u) (t := v) hu (by omega)
  have p2 := H.log_pos h hv2 hu2
  linarith

/-- The free energy per length on the circle `u` is hardly above the one on any longer circle. -/
theorem Levels.upper (h : Strip Z) (H : Levels Z a s) (hn : 2 ≤ n) (h3 : 3 ≤ m₀ * n) (hm : 12/5 * kap Z n ≤ exp (-(m₀ * n)))
    (k : ℕ) : ∀ u v : ℕ, v ≤ u + k → 2*n ≤ u → u ≤ v → (u:ℝ)^2 * (fr a u - fr a v) ≤ 11/24 * exp (-(m₀ * u)) := by
  have near : ∀ u v : ℕ, 2*n ≤ u → u ≤ v → v ≤ 2*u → (u:ℝ)^2 * (fr a u - fr a v) ≤ 11/24 * exp (-(m₀ * u)) := by
    intro u v hu huv hv
    have h1 := H.upper_near h hn h3 hm hu huv hv
    have hE := exp_pos (-(m₀ * (u:ℝ)))
    rcases le_or_gt 0 (fr a u - fr a v) with hd | hd
    · have h2 : (u:ℝ)^2 ≤ u * v := by
        rw [sq]; exact mul_le_mul_of_nonneg_left (Nat.cast_le.2 huv) (Nat.cast_nonneg u)
      exact (mul_le_mul_of_nonneg_right h2 hd).trans h1
    · have h2 : (u:ℝ)^2 * (fr a u - fr a v) ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) hd.le
      linarith
  induction k with
  | zero => intro u v hk hu huv; exact near u v hu huv (by omega)
  | succ k ih =>
    intro u v hk hu huv
    by_cases hc : v ≤ 2*u
    · exact near u v hu huv hc
    · have h1 := ih (2*u) v (by omega) (by omega) (by omega)
      have h2 := H.upper_near h hn h3 hm hu (by omega : u ≤ 2*u) le_rfl
      have h4 := E_anti (m_pos h3) (by omega : u ≤ 2*u)
      have hE := exp_pos (-(m₀ * (u:ℝ)))
      have e : (u:ℝ)^2 * (fr a u - fr a v) = 1/2 * ((u:ℝ) * ((2*u : ℕ) : ℝ) * (fr a u - fr a (2*u))) +
          1/4 * (((2*u : ℕ) : ℝ)^2 * (fr a (2*u) - fr a v)) := by push_cast; ring
      rw [e]
      linarith

/-- ... and hardly below it. -/
theorem Levels.lower (h : Strip Z) (H : Levels Z a s) (hn : 2 ≤ n) (h3 : 3 ≤ m₀ * n) (hm : 12/5 * kap Z n ≤ exp (-(m₀ * n)))
    (k : ℕ) : ∀ u v : ℕ, v ≤ u + k → 2*n ≤ u → u ≤ v → -(11/12 * exp (-(m₀ * v))) ≤ (v:ℝ)^2 * (fr a u - fr a v) := by
  have near : ∀ u v : ℕ, 2*n ≤ u → u ≤ v → v ≤ 2*u → -(11/12 * exp (-(m₀ * v))) ≤ (v:ℝ)^2 * (fr a u - fr a v) := by
    intro u v hu huv hv
    have h1 := H.lower_near h hn h3 hm hu huv
    have hE := exp_pos (-(m₀ * (v:ℝ)))
    rcases le_or_gt 0 (fr a u - fr a v) with hd | hd
    · have h2 : 0 ≤ (v:ℝ)^2 * (fr a u - fr a v) := mul_nonneg (sq_nonneg _) hd
      linarith
    · have h2 : (v:ℝ)^2 ≤ 2 * (u * v) := by
        have a1 : (v:ℝ) ≤ 2 * u := by exact_mod_cast hv
        have a2 := mul_le_mul_of_nonneg_right a1 (Nat.cast_nonneg (α := ℝ) v)
        rw [sq]; linarith
      have h4 := mul_le_mul_of_nonpos_right h2 hd.le
      have e : 2 * ((u:ℝ) * v) * (fr a u - fr a v) = 2 * ((u:ℝ) * v * (fr a u - fr a v)) := by ring
      rw [e] at h4
      linarith
  induction k with
  | zero => intro u v hk hu huv; exact near u v hu huv (by omega)
  | succ k ih =>
    intro u v hk hu huv
    by_cases hc : v ≤ 2*u
    · exact near u v hu huv hc
    · have h1 := ih (2*u) v (by omega) (by omega) (by omega)
      have h2 := H.fr_double h (by omega : 2 ≤ u)
      refine h1.trans (mul_le_mul_of_nonneg_left ?_ (sq_nonneg _))
      linarith

/-! ### The excited part of the trace is proportional to the length of the circle -/

/-- `log (1 + s y x) ≤ (11/12) (y / x) exp (-m₀ x)` for `2 n ≤ x ≤ y`. -/
theorem Levels.log_upper (h : Strip Z) (H : Levels Z a s) (hn : 2 ≤ n) (h3 : 3 ≤ m₀ * n) (hm : 12/5 * kap Z n ≤ exp (-(m₀ * n)))
    {x y : ℕ} (hx : 2*n ≤ x) (hxy : x ≤ y) : (x:ℝ) * log (1 + s y x) ≤ 11/12 * (y * exp (-(m₀ * x))) := by
  have hx2 : 2 ≤ x := by omega
  have hy2 : 2 ≤ y := by omega
  have e := H.diff h hx2 hy2
  have u1 := H.upper h hn h3 hm y x y (by omega) hx hxy
  have u2 := H.small h hn h3 hm (y := x) (t := y) hx (by omega)
  have y0 : (0:ℝ) ≤ y := Nat.cast_nonneg y
  have x0 : (0:ℝ) ≤ x := Nat.cast_nonneg x
  have hxy' : (x:ℝ) ≤ y := Nat.cast_le.2 hxy
  have e1 : (x:ℝ) * log (1 + s y x) = y * ((x:ℝ)^2 * (fr a x - fr a y)) + x * log (1 + s x y) := by
    have e2 : log (1 + s y x) = x * y * (fr a x - fr a y) + log (1 + s x y) := by linarith
    rw [e2]; ring
  have v1 := mul_le_mul_of_nonneg_left u1 y0
  have v2 : (x:ℝ) * log (1 + s x y) ≤ y * (11/24 * exp (-(m₀ * x))) := by
    have w1 : 11/24 * exp (-(m₀ * (y:ℝ))) ≤ 11/24 * exp (-(m₀ * (x:ℝ))) :=
      mul_le_mul_of_nonneg_left (E_anti (m_pos h3) hxy) (by norm_num)
    exact mul_le_mul hxy' (u2.trans w1) (H.log_pos h hx2 hy2) y0
  rw [e1]
  linarith

/-- `log (1 + s y x) ≥ (y / Y) (log (1 + s Y x) - (11/8) exp (-m₀ Y))` for `2 n ≤ x ≤ Y ≤ y`. -/
theorem Levels.log_lower (h : Strip Z) (H : Levels Z a s) (hn : 2 ≤ n) (h3 : 3 ≤ m₀ * n) (hm : 12/5 * kap Z n ≤ exp (-(m₀ * n)))
    {x Y y : ℕ} (hx : 2*n ≤ x) (hxY : x ≤ Y) (hYy : Y ≤ y) :
    (y:ℝ) * (log (1 + s Y x) - 11/8 * exp (-(m₀ * Y))) ≤ Y * log (1 + s y x) := by
  have hx2 : 2 ≤ x := by omega
  have hY2 : 2 ≤ Y := by omega
  have hy2 : 2 ≤ y := by omega
  have e1 := H.diff h hx2 hY2
  have e2 := H.diff h hx2 hy2
  have u1 := H.small h hn h3 hm (y := x) (t := Y) hx (by omega)
  have u2 := H.log_pos h hx2 hy2
  have u3 := H.lower h hn h3 hm y Y y (by omega) (by omega) hYy
  have u4 := E_anti (m_pos h3) hYy
  have y0 : (0:ℝ) ≤ y := Nat.cast_nonneg y
  have x0 : (0:ℝ) ≤ x := Nat.cast_nonneg x
  have Y0 : (0:ℝ) ≤ Y := Nat.cast_nonneg Y
  have hE := exp_pos (-(m₀ * (Y:ℝ)))
  obtain ⟨d, hd⟩ : ∃ d : ℝ, d = fr a Y - fr a y := ⟨_, rfl⟩
  rw [← hd] at u3
  have e3 : (Y:ℝ) * log (1 + s y x) = y * (log (1 + s Y x) - log (1 + s x Y)) + Y * x * y * d + Y * log (1 + s x y) := by
    have e4 : log (1 + s y x) = x * y * (fr a x - fr a y) + log (1 + s x y) := by linarith
    rw [← e1, e4, hd]; ring
  have u5 : -(y * (11/12 * exp (-(m₀ * (Y:ℝ))))) ≤ Y * x * y * d := by
    rcases le_or_gt 0 d with h0 | h0
    · have a1 : 0 ≤ (Y:ℝ) * x * y * d := mul_nonneg (mul_nonneg (mul_nonneg Y0 x0) y0) h0
      have a2 : 0 ≤ (y:ℝ) * (11/12 * exp (-(m₀ * (Y:ℝ)))) := mul_nonneg y0 (by linarith)
      linarith
    · have c1 : (Y:ℝ) * x ≤ y * y := mul_le_mul (Nat.cast_le.2 hYy) (Nat.cast_le.2 (hxY.trans hYy)) x0 y0
      have c2 := mul_le_mul_of_nonpos_right (mul_le_mul_of_nonneg_right c1 y0) h0.le
      have c3 : (y:ℝ) * y * y * d = y * ((y:ℝ)^2 * d) := by ring
      rw [c3] at c2
      have c4 := mul_le_mul_of_nonneg_left u3 y0
      have c5 := mul_le_mul_of_nonneg_left u4 y0
      linarith
  have u6 := mul_le_mul_of_nonneg_left u1 y0
  have u7 : 0 ≤ (Y:ℝ) * log (1 + s x y) := mul_nonneg Y0 u2
  rw [e3]
  linarith

/-! ### From one circle to longer ones -/

/-- **The step.**  The circle `Y` has an excited ratio of at least `exp (-μ)`.  Then the circle `y ≥ Y` has one of at least `exp (-μ')`,
if `x' ≤ x ≤ Y` are two times for which (c1), (c2) and (c3) hold. -/
theorem circle_step (h : Strip Z) (hn : 2 ≤ n) (h3 : 3 ≤ m₀ * n) (hm : 12/5 * kap Z n ≤ exp (-(m₀ * n))) {x x' Y y : ℕ} {μ μ' : ℝ}
    (hμ : 0 ≤ μ) (hx' : 2*n ≤ x') (hxx : x' ≤ x) (hxY : x ≤ Y) (hYy : Y ≤ y)
    (c1 : 11/2 * exp (-(m₀ * Y)) ≤ exp (-(μ * x)))
    (c2 : (y:ℝ) * exp (-(m₀ * x')) ≤ x')
    (c3 : 8 * (Y:ℝ) * (exp (-(μ' * ((x - x' : ℕ) : ℝ))) * exp (-(m₀ * x'))) < x' * exp (-(μ * x)))
    {κ : Type} {mu : κ → ℝ} {t₀ : κ} (r₀ : Reads Z Y mu t₀) (b₀ : ∃ j, j ≠ t₀ ∧ exp (-μ) * mu t₀ ≤ mu j)
    {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads Z y lam top) : ∃ j, j ≠ top ∧ exp (-μ') * lam top ≤ lam j := by
  obtain ⟨a, s, H⟩ := h.levels
  have hx'2 : 2 ≤ x' := by omega
  have hx2 : 2 ≤ x := by omega
  have hY2 : 2 ≤ Y := by omega
  have hy2 : 2 ≤ y := by omega
  have y0 : (0:ℝ) < y := Nat.cast_pos.2 (by omega)
  have x'0 : (0:ℝ) < x' := Nat.cast_pos.2 (by omega)
  have Y0 : (0:ℝ) ≤ Y := Nat.cast_nonneg Y
  by_contra hc
  have hc' : ∀ i, i ≠ top → lam i / lam top ≤ exp (-μ') := fun i hi => by
    refine (div_le_iff₀ hr.1.top_pos).2 (le_of_lt ?_)
    by_contra hn'
    exact hc ⟨i, hi, not_lt.1 hn'⟩
  -- the circle `y`: the trace falls at least like `exp (-μ' x)`
  have d1 := exc_shift hr.1 hx'2 hxx hc'
  rw [(H.read y ι lam top hy2 hr).2 x hx2, (H.read y ι lam top hy2 hr).2 x' hx'2] at d1
  have d2 : exp (-μ') ^ (x - x') = exp (-(μ' * ((x - x' : ℕ) : ℝ))) := by rw [← exp_nat_mul]; congr 1; ring
  rw [d2] at d1
  obtain ⟨A, hA⟩ : ∃ A : ℝ, A = exp (-(μ' * ((x - x' : ℕ) : ℝ))) := ⟨_, rfl⟩
  have A0 : 0 < A := by rw [hA]; exact exp_pos _
  rw [← hA] at d1 c3
  -- the circle `Y`: the trace is not small
  obtain ⟨j, hj, hb⟩ := b₀
  obtain ⟨w, hw⟩ : ∃ w : ℝ, w = exp (-(μ * x)) := ⟨_, rfl⟩
  have w0 : 0 < w := by rw [hw]; exact exp_pos _
  have w1 : w ≤ 1 := by
    rw [hw, exp_le_one_iff]
    have : 0 ≤ μ * x := mul_nonneg hμ (Nat.cast_nonneg x)
    linarith
  have g1 : w ≤ s Y x := by
    rw [← (H.read Y κ mu t₀ hY2 r₀).2 x hx2]
    refine le_trans ?_ (ratio_le_exc r₀.1 hx2 hj)
    have a1 : exp (-μ) ≤ mu j / mu t₀ := (le_div_iff₀ r₀.1.top_pos).2 hb
    calc w = exp (-μ) ^ x := by rw [hw, ← exp_nat_mul]; congr 1; ring
      _ ≤ (mu j / mu t₀) ^ x := pow_le_pow_left₀ (exp_pos _).le a1 x
  have g2 : w / 2 ≤ log (1 + s Y x) := by
    have p1 : log (1 + w) ≤ log (1 + s Y x) := log_le_log (by linarith) (by linarith)
    have p2 := one_sub_inv_le_log_of_pos (show 0 < 1 + w by linarith)
    have p3 : (1 + w)⁻¹ ≤ 1 - w / 2 := by
      rw [inv_le_iff_one_le_mul₀ (by linarith)]
      nlinarith
    linarith
  rw [← hw] at c1 c3
  have g3 := H.log_lower h hn h3 hm (hx'.trans hxx) hxY hYy
  have g4 := H.log_le h hy2 hx2
  -- the time `x'` on the circle `y`
  obtain ⟨E, hE⟩ : ∃ E : ℝ, E = exp (-(m₀ * (x':ℝ))) := ⟨_, rfl⟩
  have E0 : 0 < E := by rw [hE]; exact exp_pos _
  have k1 := H.log_upper h hn h3 hm hx' (hxx.trans (hxY.trans hYy))
  rw [← hE] at k1 c2 c3
  have hyE : 0 < y * E := mul_pos y0 E0
  obtain ⟨t, ht⟩ : ∃ t : ℝ, t = log (1 + s y x') := ⟨_, rfl⟩
  have s'0 := H.nonneg h hy2 hx'2
  have t0 : 0 ≤ t := by rw [ht]; exact H.log_pos h hy2 hx'2
  rw [← ht] at k1
  have k2 : t ≤ 1 := by
    have a1 : (x':ℝ) * t ≤ x' * 1 := by linarith
    exact le_of_mul_le_mul_left a1 x'0
  have k3 : s y x' ≤ 2 * t := by
    have a1 : exp t = 1 + s y x' := by rw [ht]; exact exp_log (by linarith)
    have a2 := (abs_le.1 (abs_exp_sub_one_sub_id_le (x := t) (abs_le.2 ⟨by linarith, k2⟩))).2
    rw [a1] at a2
    nlinarith
  have k4 : (x':ℝ) * s y x' ≤ 2 * (y * E) := by
    have a1 := mul_le_mul_of_nonneg_left k3 x'0.le
    linarith
  -- together
  have f1 : (y:ℝ) * (w / 4) ≤ Y * (A * s y x') := by
    have a1 : (y:ℝ) * (w / 4) ≤ y * (log (1 + s Y x) - 11/8 * exp (-(m₀ * Y))) := mul_le_mul_of_nonneg_left (by linarith) y0.le
    have a2 : (Y:ℝ) * log (1 + s y x) ≤ Y * (A * s y x') := mul_le_mul_of_nonneg_left (g4.trans d1) Y0
    linarith
  have f2 : (x':ℝ) * (y * (w / 4)) ≤ Y * A * (2 * (y * E)) := by
    calc (x':ℝ) * (y * (w / 4)) ≤ x' * (Y * (A * s y x')) := mul_le_mul_of_nonneg_left f1 x'0.le
      _ = Y * A * (x' * s y x') := by ring
      _ ≤ Y * A * (2 * (y * E)) := mul_le_mul_of_nonneg_left k4 (mul_nonneg Y0 A0.le)
  have f3 : (y:ℝ) * (x' * w) ≤ y * (8 * Y * (A * E)) := by linarith
  have f4 := le_of_mul_le_mul_left f3 y0
  linarith

/-! ### The losses -/

/-- The loss in the mass after `i` steps. -/
def lossV (U D : ℝ) (i : ℕ) : ℝ := exp (1 - (1/2)^i) * (U + D * (1 - (1/2)^i))

theorem half_pow (i : ℕ) : 0 < ((1:ℝ)/2)^i ∧ ((1:ℝ)/2)^i ≤ 1 := ⟨by positivity, pow_le_one₀ (by norm_num) (by norm_num)⟩

theorem lossV_zero (U D : ℝ) : lossV U D 0 = U := by
  unfold lossV
  rw [pow_zero, sub_self, exp_zero, mul_zero, add_zero, one_mul]

theorem lossV_nonneg {U D : ℝ} (hU : 0 ≤ U) (hD : 0 ≤ D) (i : ℕ) : 0 ≤ lossV U D i := by
  obtain ⟨t0, t1⟩ := half_pow i
  exact mul_nonneg (exp_pos _).le (add_nonneg hU (mul_nonneg hD (by linarith)))

theorem lossV_le {U D : ℝ} (hU : 0 ≤ U) (hD : 0 ≤ D) (i : ℕ) : lossV U D i ≤ 3 * (U + D) := by
  obtain ⟨t0, t1⟩ := half_pow i
  have h1 : exp (1 - (1/2)^i) ≤ 3 := by
    have a1 : exp (1 - (1/2)^i) ≤ exp 1 := exp_le_exp.2 (by linarith)
    linarith [exp_one_lt_d9]
  have h2 : U + D * (1 - (1/2)^i) ≤ U + D := by
    have := mul_le_mul_of_nonneg_left (show 1 - ((1:ℝ)/2)^i ≤ 1 by linarith) hD
    linarith
  exact mul_le_mul h1 h2 (add_nonneg hU (mul_nonneg hD (by linarith))) (by norm_num)

theorem lossV_step {U D : ℝ} (hU : 0 ≤ U) (hD : 0 ≤ D) (i : ℕ) :
    lossV U D i + D * (1/2)^i / 2 ≤ (1 - (1/2)^i / 4) * lossV U D (i+1) := by
  obtain ⟨t0, t1⟩ := half_pow i
  unfold lossV
  rw [pow_succ]
  obtain ⟨θ, hθ⟩ : ∃ θ : ℝ, θ = (1/2)^i := ⟨_, rfl⟩
  rw [← hθ] at t0 t1 ⊢
  obtain ⟨X, hX⟩ : ∃ X : ℝ, X = exp (1 - θ) := ⟨_, rfl⟩
  have x1 : 1 ≤ X := by rw [hX]; exact one_le_exp (by linarith)
  have e1 : exp (1 - θ * (1/2)) = exp (θ/2) * X := by rw [hX, ← exp_add]; congr 1; ring
  rw [e1, ← hX]
  have y1 : 1 + θ/2 ≤ exp (θ/2) := by linarith [add_one_le_exp (θ/2)]
  have z1 : 1 ≤ (1 - θ/4) * exp (θ/2) := by
    have a1 := mul_le_mul_of_nonneg_left y1 (show 0 ≤ 1 - θ/4 by linarith)
    nlinarith
  have hDθ : 0 ≤ D * θ / 2 := by positivity
  have hB : 0 ≤ U + D * (1 - θ * (1/2)) := add_nonneg hU (mul_nonneg hD (by linarith))
  have hW : 0 ≤ X * (U + D * (1 - θ * (1/2))) := mul_nonneg (by linarith) hB
  have h1 := mul_le_mul_of_nonneg_right x1 hDθ
  have h2 := mul_le_mul_of_nonneg_right z1 hW
  calc X * (U + D * (1 - θ)) + D * θ / 2 ≤ 1 * (X * (U + D * (1 - θ * (1/2)))) := by linarith
    _ ≤ (1 - θ/4) * exp (θ/2) * (X * (U + D * (1 - θ * (1/2)))) := h2
    _ = (1 - θ/4) * (exp (θ/2) * X * (U + D * (1 - θ * (1/2)))) := by ring

/-! ### All long circles -/

/-- The three conditions of `circle_step` for the circles between `Y = 4^i * (2 n L)` and `4 Y`, with the times `x = Y / 2` and
`x' = 2^i * (2 n)`.  Here `T = 2^i`, `θ = 1 / T`. -/
theorem conditions {N L T θ m₀ V V' D : ℝ} (hN : 0 < N) (hL : 8 ≤ L) (hT : 1 ≤ T) (hθ : θ * T = 1) (h3 : 3 ≤ m₀ * N)
    (hL4 : 4 * L ≤ exp (m₀ * N)) (hD : D * (N * L) = 2 * log (10 * L)) (hV2 : V ≤ m₀ / 2) (hV' : 0 ≤ V')
    (hs : V + D * θ / 2 ≤ (1 - θ / 4) * V') :
    11/2 * exp (-(m₀ * (T^2 * (2*N*L)))) ≤ exp (-((m₀ + V) * (T^2 * (N*L)))) ∧
    4 * (T^2 * (2*N*L)) * exp (-(m₀ * (T * (2*N)))) ≤ T * (2*N) ∧
    8 * (T^2 * (2*N*L)) * (exp (-((m₀ + V') * (T^2 * (N*L) - T * (2*N)))) * exp (-(m₀ * (T * (2*N))))) <
      T * (2*N) * exp (-((m₀ + V) * (T^2 * (N*L)))) := by
  have T0 : 0 < T := by linarith
  have L0 : 0 < L := by linarith
  have NL0 : 0 < N * L := mul_pos hN L0
  have hθ0 : 0 < θ := by
    by_contra hc
    have : θ * T ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (not_lt.1 hc) T0.le
    linarith
  have T2 : 1 ≤ T^2 := one_le_pow₀ hT
  have m0 : 0 < m₀ := by
    by_contra hc
    have : m₀ * N ≤ 0 := mul_nonpos_of_nonpos_of_nonneg (not_lt.1 hc) hN.le
    linarith
  -- `m₀ x ≥ 24` for `x = T² N L`
  have big : 24 ≤ m₀ * (T^2 * (N*L)) := by
    have a1 : 24 ≤ m₀ * N * L := by nlinarith
    have a2 : m₀ * N * L ≤ T^2 * (m₀ * N * L) := le_mul_of_one_le_left (by linarith) T2
    calc 24 ≤ T^2 * (m₀ * N * L) := a1.trans a2
      _ = m₀ * (T^2 * (N*L)) := by ring
  have x0 : 0 < T^2 * (N*L) := mul_pos (by linarith) NL0
  refine ⟨?_, ?_, ?_⟩
  · -- (c1)
    have a1 : V * (T^2 * (N*L)) ≤ m₀ / 2 * (T^2 * (N*L)) := mul_le_mul_of_nonneg_right hV2 x0.le
    obtain ⟨z, hz⟩ : ∃ z : ℝ, z = m₀ * (T^2 * (2*N*L)) - (m₀ + V) * (T^2 * (N*L)) := ⟨_, rfl⟩
    have z1 : 12 ≤ z := by rw [hz]; linarith
    have z2 : 11/2 ≤ exp z := by linarith [add_one_le_exp z]
    calc 11/2 * exp (-(m₀ * (T^2 * (2*N*L)))) ≤ exp z * exp (-(m₀ * (T^2 * (2*N*L)))) :=
          mul_le_mul_of_nonneg_right z2 (exp_pos _).le
      _ = exp (-((m₀ + V) * (T^2 * (N*L)))) := by rw [← exp_add, hz]; congr 1; ring
  · -- (c2)
    have a1 : exp (m₀ * N) ≤ exp (T * (m₀ * N)) := exp_le_exp.2 (le_mul_of_one_le_left (by linarith) hT)
    have a2 : T ≤ exp (T * (m₀ * N)) := by
      have b1 := add_one_le_exp (T * (m₀ * N))
      have b2 : T * 1 ≤ T * (m₀ * N) := mul_le_mul_of_nonneg_left (by linarith) T0.le
      linarith
    have a3 : 4 * L * T ≤ exp (T * (m₀ * N)) * exp (T * (m₀ * N)) :=
      mul_le_mul (hL4.trans a1) a2 T0.le (exp_pos _).le
    have e1 : exp (T * (m₀ * N)) * exp (T * (m₀ * N)) * exp (-(m₀ * (T * (2*N)))) = 1 := by
      rw [← exp_add, ← exp_add, ← exp_zero]; congr 1; ring
    have a4 := mul_le_mul_of_nonneg_right a3 (exp_pos (-(m₀ * (T * (2*N))))).le
    rw [e1] at a4
    have a5 : 0 ≤ T * (2*N) := by positivity
    calc 4 * (T^2 * (2*N*L)) * exp (-(m₀ * (T * (2*N)))) = T * (2*N) * (4 * L * T * exp (-(m₀ * (T * (2*N))))) := by ring
      _ ≤ T * (2*N) * 1 := mul_le_mul_of_nonneg_left a4 a5
      _ = T * (2*N) := mul_one _
  · -- (c3)
    obtain ⟨g, hg⟩ : ∃ g : ℝ, g = log (10 * L) := ⟨_, rfl⟩
    have g1 : 1 ≤ g := by
      rw [hg, le_log_iff_exp_le (by linarith)]
      linarith [exp_one_lt_d9]
    have eg : exp g = 10 * L := by rw [hg]; exact exp_log (by linarith)
    -- the exponent
    have b1 : T * g ≤ V' * (T^2 * (N*L) - T * (2*N)) - V * (T^2 * (N*L)) := by
      have c1 : T * (2*N) ≤ T^2 * (N*L) * (θ/4) := by
        have e1 : T^2 * (N*L) * (θ/4) = θ * T * (T * N * L) / 4 := by ring
        rw [e1, hθ]
        have : 0 ≤ T * N := by positivity
        nlinarith
      have c2 : V' * (T^2 * (N*L) * (1 - θ/4)) ≤ V' * (T^2 * (N*L) - T * (2*N)) := mul_le_mul_of_nonneg_left (by linarith) hV'
      have c3 := mul_le_mul_of_nonneg_right hs x0.le
      have e2 : D * θ / 2 * (T^2 * (N*L)) = T * g := by
        calc D * θ / 2 * (T^2 * (N*L)) = θ * T * T * (D * (N*L)) / 2 := by ring
          _ = T * g := by rw [hθ, hD, hg]; ring
      have e3 : (V + D * θ / 2) * (T^2 * (N*L)) = V * (T^2 * (N*L)) + T * g := by rw [add_mul, e2]
      have e4 : (1 - θ/4) * V' * (T^2 * (N*L)) = V' * (T^2 * (N*L) * (1 - θ/4)) := by ring
      rw [e3, e4] at c3
      linarith
    have b2 : 10 * L * T ≤ exp (T * g) := by
      have e1 : exp (T * g) = exp g * exp ((T-1) * g) := by rw [← exp_add]; congr 1; ring
      have c1 := add_one_le_exp ((T-1) * g)
      have c2 : (T-1) * 1 ≤ (T-1) * g := mul_le_mul_of_nonneg_left g1 (by linarith)
      rw [e1, eg]
      exact mul_le_mul_of_nonneg_left (by linarith) (by linarith)
    obtain ⟨z, hz⟩ : ∃ z : ℝ, z = V' * (T^2 * (N*L) - T * (2*N)) - V * (T^2 * (N*L)) := ⟨_, rfl⟩
    have b3 : 10 * L * T ≤ exp z := b2.trans (exp_le_exp.2 (by rw [hz]; exact b1))
    obtain ⟨F, hF⟩ : ∃ F : ℝ, F = exp (-((m₀ + V') * (T^2 * (N*L) - T * (2*N)))) * exp (-(m₀ * (T * (2*N)))) := ⟨_, rfl⟩
    have F0 : 0 < F := by rw [hF]; exact mul_pos (exp_pos _) (exp_pos _)
    have e5 : exp (-((m₀ + V) * (T^2 * (N*L)))) = exp z * F := by
      rw [hF, ← exp_add, ← exp_add, hz]; congr 1; ring
    rw [← hF, e5]
    have LT0 : 0 < L * T := mul_pos L0 T0
    have b4 : 8 * L * T * F < exp z * F := mul_lt_mul_of_pos_right (by linarith) F0
    have TN0 : 0 < T * (2*N) := by positivity
    calc 8 * (T^2 * (2*N*L)) * F = T * (2*N) * (8 * L * T * F) := by ring
      _ < T * (2*N) * (exp z * F) := mul_lt_mul_of_pos_left b4 TN0

/-- **The lowest mass from above on every long circle.**  If every family that reads the circle `2 n L` has an excited ratio of at least
`exp (-(m₀ + U))`, then every family that reads a longer circle has one of at least `exp (-(m₀ + 3 (U + D)))`. -/
theorem circles_core (h : Strip Z) {L : ℕ} {U D : ℝ} (hn : 2 ≤ n) (hL : 8 ≤ L) (h3 : 3 ≤ m₀ * n)
    (hm : 12/5 * kap Z n ≤ exp (-(m₀ * n))) (hL4 : 4 * (L:ℝ) ≤ exp (m₀ * n)) (hU : 0 ≤ U)
    (hD : D * ((n:ℝ) * L) = 2 * log (10 * L)) (hs : 3 * (U + D) ≤ m₀ / 2)
    (base : ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads Z (2*n*L) lam top → ∃ j, j ≠ top ∧ exp (-(m₀ + U)) * lam top ≤ lam j) :
    ∀ y, 2*n*L ≤ y → ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads Z y lam top →
      ∃ j, j ≠ top ∧ exp (-(m₀ + 3 * (U + D))) * lam top ≤ lam j := by
  have hN : (0:ℝ) < n := Nat.cast_pos.2 (by omega)
  have hL' : (8:ℝ) ≤ L := by exact_mod_cast hL
  have hNL : (0:ℝ) < (n:ℝ) * L := mul_pos hN (by linarith)
  have hD0 : 0 ≤ D := by
    by_contra hc
    have a1 : D * ((n:ℝ) * L) < 0 := mul_neg_of_neg_of_pos (not_le.1 hc) hNL
    have a2 : 0 ≤ log (10 * (L:ℝ)) := log_nonneg (by linarith)
    linarith
  have m0 := m_pos h3
  -- one step of the recursion
  have step : ∀ i : ℕ, (∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads Z (4^i * (2*n*L)) lam top →
      ∃ j, j ≠ top ∧ exp (-(m₀ + lossV U D i)) * lam top ≤ lam j) →
      ∀ y, 4^i * (2*n*L) ≤ y → y ≤ 4 * (4^i * (2*n*L)) → ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads Z y lam top →
        ∃ j, j ≠ top ∧ exp (-(m₀ + lossV U D (i+1))) * lam top ≤ lam j := by
    intro i hi y hy1 hy2 ι lam top hr
    have h4 : (4:ℕ)^i = (2^i)^2 := by rw [← pow_mul, mul_comm, pow_mul]; norm_num
    have hT1 : 1 ≤ 2^i := Nat.one_le_two_pow
    have hT : (1:ℝ) ≤ (2:ℝ)^i := one_le_pow₀ (by norm_num)
    have hθ : ((1:ℝ)/2)^i * (2:ℝ)^i = 1 := by rw [← mul_pow]; norm_num
    have hY2 : 2 ≤ 4^i * (2*n*L) := by
      have a1 : 0 < 4^i := by positivity
      have a2 : 2 ≤ 2*n*L := by
        calc 2 ≤ 2*n := by omega
          _ = 2*n*1 := (mul_one _).symm
          _ ≤ 2*n*L := Nat.mul_le_mul_left _ (by omega)
      exact a2.trans (Nat.le_mul_of_pos_left _ a1)
    obtain ⟨κ, mu, t₀, r₀⟩ := h.spec _ hY2
    have hxx : 2^i * (2*n) ≤ 4^i * (n*L) := by
      rw [h4]
      calc 2^i * (2*n) ≤ (2^i)^2 * (2*n) := Nat.mul_le_mul_right _ (by rw [sq]; exact Nat.le_mul_of_pos_left _ (by omega))
        _ ≤ (2^i)^2 * (n*L) := Nat.mul_le_mul_left _ (by rw [Nat.mul_comm 2 n]; exact Nat.mul_le_mul_left _ (by omega))
    have hxY : 4^i * (n*L) ≤ 4^i * (2*n*L) :=
      Nat.mul_le_mul_left _ (by rw [Nat.mul_assoc]; exact Nat.le_mul_of_pos_left _ (by norm_num))
    obtain ⟨q1, q2, q3⟩ := conditions (V := lossV U D i) (V' := lossV U D (i+1)) hN hL' hT hθ h3 hL4 hD
      ((lossV_le hU hD0 i).trans hs) (lossV_nonneg hU hD0 _) (lossV_step hU hD0 i)
    have r4 : ((4:ℕ)^i : ℕ) = (2^i)^2 := h4
    have cY : ((4^i * (2*n*L) : ℕ) : ℝ) = ((2:ℝ)^i)^2 * (2 * (n:ℝ) * L) := by rw [r4]; push_cast; ring
    have cx : ((4^i * (n*L) : ℕ) : ℝ) = ((2:ℝ)^i)^2 * ((n:ℝ) * L) := by rw [r4]; push_cast; ring
    have cx' : ((2^i * (2*n) : ℕ) : ℝ) = (2:ℝ)^i * (2 * (n:ℝ)) := by push_cast; ring
    refine circle_step h hn h3 hm (μ := m₀ + lossV U D i) (μ' := m₀ + lossV U D (i+1)) (x := 4^i * (n*L)) (x' := 2^i * (2*n))
      (add_nonneg m0.le (lossV_nonneg hU hD0 i)) (Nat.le_mul_of_pos_left _ (by omega)) hxx hxY hy1 ?_ ?_ ?_ r₀ (hi κ mu t₀ r₀) hr
    · rw [cY, cx]; exact q1
    · have a1 : (y:ℝ) ≤ 4 * (((2:ℝ)^i)^2 * (2 * (n:ℝ) * L)) := by rw [← cY]; exact_mod_cast hy2
      rw [cx']
      exact (mul_le_mul_of_nonneg_right a1 (exp_pos _).le).trans q2
    · rw [Nat.cast_sub hxx, cY, cx, cx']; exact q3
  -- the circles `4^i * (2 n L)`
  have all : ∀ i : ℕ, ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads Z (4^i * (2*n*L)) lam top →
      ∃ j, j ≠ top ∧ exp (-(m₀ + lossV U D i)) * lam top ≤ lam j := by
    intro i
    induction i with
    | zero =>
      intro ι lam top hr
      rw [pow_zero, one_mul] at hr
      rw [lossV_zero]
      exact base ι lam top hr
    | succ i ih =>
      intro ι lam top hr
      have e : 4^(i+1) * (2*n*L) = 4 * (4^i * (2*n*L)) := by ring
      rw [e] at hr
      exact step i ih _ (Nat.le_mul_of_pos_left _ (by norm_num)) le_rfl ι lam top hr
  intro y hy ι lam top hr
  have hY0 : 0 < 2*n*L := Nat.mul_pos (by omega) (by omega)
  obtain ⟨i, h1, h2⟩ := tetradic hY0 hy
  obtain ⟨j, hj, hb⟩ := step i (all i) y h1 h2 ι lam top hr
  refine ⟨j, hj, le_trans (mul_le_mul_of_nonneg_right (exp_le_exp.2 ?_) hr.1.top_pos.le) hb⟩
  linarith [lossV_le hU hD0 (i+1)]
end
end YMR110x
#print axioms YMR110x.ratio_circ
#print axioms YMR110x.circle_step
#print axioms YMR110x.circles_core
