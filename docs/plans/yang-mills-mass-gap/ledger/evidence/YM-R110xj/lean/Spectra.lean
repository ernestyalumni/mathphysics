import Criterion
/-!
# YM-R110x: three facts about the families that read a strip

For the plan YM-R110xj (limits of the spectra).  Mathlib and `Criterion.lean` only.

* `Reads.top_unique`, `Reads.exc_unique` (U): two families that read the same numbers on a circle have the same largest
  member, and the same sums `exc` over the other members at every time `x ≥ 2`.  So "the largest eigenvalue" and "the
  normalized trace" do not depend on the family.
* `exc_tight` (T): if the cost of the box `(3l, 6l)` is at most `.0084`, then on every circle `y` between `2M` and `4M`,
  `M = 2^i * 3l`, the sum over the excited members at the time `M` is at most `1/100`.  The bound does not depend on `l`.
* `exc_decay` (G): if all other members are at most `ρ` times the largest, then `exc` at the time `t` is at most
  `ρ^(t-s)` times `exc` at the time `s ≤ t`.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open Real

section Unique
variable {Z : ℕ → ℕ → ℝ} {y : ℕ} {ι ι' : Type} {lam : ι → ℝ} {top : ι} {lam' : ι' → ℝ} {top' : ι'}

/-- The largest member of one family is at most that of the other. -/
theorem Reads.top_le (h : Reads Z y lam top) (h' : Reads Z y lam' top') : lam top ≤ lam' top' := by
  by_contra hc
  rw [not_le] at hc
  have hb : 0 < lam' top' := h'.1.top_pos
  have ha : 0 < lam top := h.1.top_pos
  have hE : 0 ≤ exc lam' top' 2 := exc_nonneg h'.1 2
  have hr : 0 < lam top / lam' top' - 1 := by
    rw [sub_pos, lt_div_iff₀ hb, one_mul]; exact hc
  obtain ⟨n, hn⟩ := exists_nat_gt (exc lam' top' 2 / (lam top / lam' top' - 1))
  rw [div_lt_iff₀ hr] at hn
  have hx : 2 ≤ n + 2 := by omega
  -- the two readings at the time `n + 2`
  have e1 : Z (n + 2) y = lam top ^ (n + 2) * (1 + exc lam top (n + 2)) := by rw [h.2 _ hx, tr_eq h.1 hx]
  have e2 : Z (n + 2) y = lam' top' ^ (n + 2) * (1 + exc lam' top' (n + 2)) := by rw [h'.2 _ hx, tr_eq h'.1 hx]
  have h1 : lam top ^ (n + 2) ≤ lam' top' ^ (n + 2) * (1 + exc lam' top' 2) := by
    calc lam top ^ (n + 2) ≤ lam top ^ (n + 2) * (1 + exc lam top (n + 2)) :=
          le_mul_of_one_le_right (pow_pos ha _).le (by linarith [exc_nonneg h.1 (n + 2)])
      _ = lam' top' ^ (n + 2) * (1 + exc lam' top' (n + 2)) := by rw [← e1, e2]
      _ ≤ lam' top' ^ (n + 2) * (1 + exc lam' top' 2) :=
          mul_le_mul_of_nonneg_left (by linarith [exc_anti h'.1 (le_refl 2) hx]) (pow_pos hb _).le
  -- Bernoulli
  have h2 : 1 + ((n + 2 : ℕ) : ℝ) * (lam top / lam' top' - 1) ≤ (lam top / lam' top') ^ (n + 2) := by
    have h3 := one_add_mul_le_pow (show (-2 : ℝ) ≤ lam top / lam' top' - 1 by linarith) (n + 2)
    rwa [add_sub_cancel] at h3
  have h4 : (lam top / lam' top') ^ (n + 2) ≤ 1 + exc lam' top' 2 := by
    rw [div_pow, div_le_iff₀ (pow_pos hb _)]
    calc lam top ^ (n + 2) ≤ lam' top' ^ (n + 2) * (1 + exc lam' top' 2) := h1
      _ = (1 + exc lam' top' 2) * lam' top' ^ (n + 2) := mul_comm _ _
  have h5 : (n : ℝ) * (lam top / lam' top' - 1) ≤ ((n + 2 : ℕ) : ℝ) * (lam top / lam' top' - 1) := by
    apply mul_le_mul_of_nonneg_right _ hr.le
    push_cast; linarith
  linarith

/-- **(U)** The largest member is determined by the numbers that are read. -/
theorem Reads.top_unique (h : Reads Z y lam top) (h' : Reads Z y lam' top') : lam top = lam' top' :=
  le_antisymm (h.top_le h') (h'.top_le h)

/-- **(U)** The sum over the other members is determined by the numbers that are read. -/
theorem Reads.exc_unique (h : Reads Z y lam top) (h' : Reads Z y lam' top') {x : ℕ} (hx : 2 ≤ x) :
    exc lam top x = exc lam' top' x := by
  have e1 : Z x y = lam top ^ x * (1 + exc lam top x) := by rw [h.2 _ hx, tr_eq h.1 hx]
  have e2 : Z x y = lam' top' ^ x * (1 + exc lam' top' x) := by rw [h'.2 _ hx, tr_eq h'.1 hx]
  rw [← h.top_unique h'] at e2
  have h3 := mul_left_cancel₀ (pow_pos h.1.top_pos x).ne' (e1.symm.trans e2)
  linarith
end Unique

/-- **(T)** Tightness: a bound for the sum over the excited members that does not depend on the size of the box. -/
theorem exc_tight {Z : ℕ → ℕ → ℝ} (h : Strip Z) {l : ℕ} (hl : 1 ≤ l) (hk : cost Z (3*l) (6*l) ≤ 84/10000) (i : ℕ)
    {y : ℕ} (h1 : 2 * (2^i * (3*l)) ≤ y) (h2 : y ≤ 4 * (2^i * (3*l))) {ι : Type} {lam : ι → ℝ} {top : ι}
    (hr : Reads Z y lam top) : exc lam top (2^i * (3*l)) ≤ 1/100 := by
  have e : kap Z (3*l) = cost Z (3*l) (6*l) := by unfold kap; congr 1; ring
  have hk' : kap Z (3*l) ≤ 84/10000 := by rw [e]; exact hk
  have hn : 2 ≤ 3*l := by omega
  have h0 := kap_nonneg h hn
  have hit := kap_iterate h hn (by linarith) i
  have hq0 : 0 ≤ 12/5 * kap Z (3*l) := by linarith
  have hq1 : 12/5 * kap Z (3*l) ≤ 1 := by linarith
  have hp : (12/5 * kap Z (3*l)) ^ (2^i) ≤ 12/5 * kap Z (3*l) := pow_le_of_le_one hq0 hq1 (Nat.two_pow_pos i).ne'
  have hM : 2 ≤ 2^i * (3*l) := hn.trans (Nat.le_mul_of_pos_left _ (Nat.two_pow_pos i))
  have hb := between h hM (by linarith) h1 h2 hr
  linarith

/-- **(G)** Beyond a time `s` the sum over the excited members decays with the gap. -/
theorem exc_decay {ι : Type*} {lam : ι → ℝ} {top : ι} (h : Spectrum lam top) {ρ : ℝ}
    (hρ : ∀ j, j ≠ top → lam j ≤ ρ * lam top) {s t : ℕ} (hs : 2 ≤ s) (hst : s ≤ t) :
    exc lam top t ≤ ρ ^ (t - s) * exc lam top s := by
  classical
  have key : ∀ j, (if j = top then 0 else (lam j / lam top) ^ t) ≤
      ρ ^ (t - s) * (if j = top then 0 else (lam j / lam top) ^ s) := by
    intro j
    split_ifs with hj
    · simp
    · have h0 := ratio_nonneg h j
      have h1 : lam j / lam top ≤ ρ := by rw [div_le_iff₀ h.top_pos]; exact hρ j hj
      calc (lam j / lam top) ^ t = (lam j / lam top) ^ (t - s) * (lam j / lam top) ^ s := by
            rw [← pow_add, Nat.sub_add_cancel hst]
        _ ≤ ρ ^ (t - s) * (lam j / lam top) ^ s :=
            mul_le_mul_of_nonneg_right (pow_le_pow_left₀ h0 h1 _) (pow_nonneg h0 s)
  have h2 := (summable_exc h (hs.trans hst)).tsum_le_tsum key ((summable_exc h hs).mul_left _)
  rw [tsum_mul_left] at h2
  exact h2

end YMR110x
#print axioms YMR110x.Reads.top_unique
#print axioms YMR110x.Reads.exc_unique
#print axioms YMR110x.exc_tight
#print axioms YMR110x.exc_decay
