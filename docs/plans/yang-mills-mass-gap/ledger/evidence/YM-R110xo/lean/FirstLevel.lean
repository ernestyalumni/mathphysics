import LimitPage
import InfiniteMain
import Criterion
/-!
# YM-R110xo: the first level of the limit

`first_level`: if on every lattice of the sequence the lowest mass on the circle of `j` units is between `a` and `b` (in units of the small
side), then the same holds in the limit: `exp (-b) ≤ r 0 ≤ exp (-a)`.  So the limit is not empty: it has a level above the lowest one, at
an energy between `a` and `b`.

The proof uses the limit of the partition functions only, at the integer times `T = 4, 5, …`.  They grow like `r 0 ^ T`.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology
open YMR110x (exc Spectrum)

/-- The base of the larger power is larger. -/
theorem root_le {u v C : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) (h : ∀ n : ℕ, u ^ (n + 4) ≤ C * v ^ n) : u ≤ v := by
  by_contra hlt
  have hlt : v < u := not_le.1 hlt
  have u0 : 0 < u := lt_of_le_of_lt hv hlt
  have h1 : Tendsto (fun n : ℕ => C * (v / u) ^ n) atTop (𝓝 (C * 0)) :=
    (tendsto_pow_atTop_nhds_zero_of_lt_one (div_nonneg hv hu) ((div_lt_one u0).2 hlt)).const_mul C
  have h2 : ∀ n : ℕ, u ^ 4 ≤ C * (v / u) ^ n := fun n => by
    have h3 := h n
    rw [div_pow, ← mul_div_assoc, le_div_iff₀ (pow_pos u0 n), ← pow_add, add_comm 4 n]
    exact h3
  have h4 := ge_of_tendsto' h1 h2
  rw [mul_zero] at h4
  exact absurd h4 (not_le.2 (pow_pos u0 4))

/-- Later times cost a factor for every excited eigenvalue. -/
theorem exc_shift {ι : Type} {lam : ι → ℝ} {top : ι} (h : Spectrum lam top) {ρ : ℝ} (hρ : ∀ i, i ≠ top → lam i ≤ ρ * lam top)
    {t : ℕ} (ht : 2 ≤ t) (s : ℕ) : exc lam top (s + t) ≤ ρ ^ s * exc lam top t := by
  classical
  unfold exc
  rw [← tsum_mul_left]
  refine (YMR110x.summable_exc h (show 2 ≤ s + t by omega)).tsum_le_tsum (fun i => ?_) ((YMR110x.summable_exc h ht).mul_left _)
  split_ifs with hi
  · rw [mul_zero]
  · rw [pow_add]
    exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (YMR110x.ratio_nonneg h i) ((div_le_iff₀ h.top_pos).2 (hρ i hi)) s)
      (pow_nonneg (YMR110x.ratio_nonneg h i) t)

theorem exp_div_pow {l : ℕ} (hl : l ≠ 0) (a : ℝ) (n : ℕ) : Real.exp (-a / l) ^ (n * l) = Real.exp (-a) ^ n := by
  have h : (l:ℝ) ≠ 0 := Nat.cast_ne_zero.2 hl
  rw [← Real.exp_nat_mul, ← Real.exp_nat_mul]
  congr 1
  push_cast
  field_simp

/-- **The first level of the limit.** -/
theorem first_level {l : ℕ → ℕ} {β : ℕ → ℝ} {ε : ℝ} {j : ℕ} {r : ℕ → ℝ} {a b : ℝ} (hl : ∀ n, l n ≠ 0)
    (hr : LimitAt l β ε j r) {ι : ℕ → Type} {lam : ∀ n, ι n → ℝ} {top : ∀ n, ι n}
    (hread : ∀ n, Reads (Abox (l n) ε (β n)) (j * l n) (lam n) (top n))
    (hup : ∀ n i, i ≠ top n → lam n i ≤ Real.exp (-a / l n) * lam n (top n))
    (hlow : ∀ n, ∃ i, i ≠ top n ∧ Real.exp (-b / l n) * lam n (top n) ≤ lam n i) :
    Real.exp (-b) ≤ r 0 ∧ r 0 ≤ Real.exp (-a) := by
  obtain ⟨ha, h0, -, hT⟩ := hr
  -- the excited sum at the integer times
  have hs : ∀ T : ℕ, 4 ≤ T → (Summable fun k => r k ^ T) ∧
      Tendsto (fun n => exc (lam n) (top n) (T * l n)) atTop (𝓝 (∑' k, r k ^ T)) := by
    intro T h4
    have h3 : (3:ℝ) < (T:ℝ) := by exact_mod_cast (show 3 < T by omega)
    obtain ⟨s1, s2⟩ := hT T h3
    simp only [Real.rpow_natCast] at s1 s2
    have hx : Tendsto (fun n => ((T * l n : ℕ) : ℝ) / (l n : ℝ)) atTop (𝓝 (T:ℝ)) := by
      refine tendsto_const_nhds.congr fun n => ?_
      have : (l n : ℝ) ≠ 0 := Nat.cast_ne_zero.2 (hl n)
      push_cast; field_simp
    have s3 := (s2 (fun n => T * l n) hx ι lam top hread).sub_const 1
    refine ⟨s1, ?_⟩
    rw [add_sub_cancel_left] at s3
    refine s3.congr fun n => ?_
    have hr' := (reads_iff _ _ _ _).1 (hread n)
    have ln : 1 ≤ l n := Nat.one_le_iff_ne_zero.2 (hl n)
    have hx2 : 2 ≤ T * l n := le_trans (by omega) (Nat.mul_le_mul h4 ln)
    have hp : lam n (top n) ^ (T * l n) ≠ 0 := (pow_pos hr'.1.top_pos _).ne'
    rw [hr'.2 (T * l n) hx2, YMR110x.tr_eq hr'.1 hx2, mul_div_cancel_left₀ _ hp, add_sub_cancel_left]
  have spec : ∀ n, Spectrum (lam n) (top n) := fun n => ((reads_iff _ _ _ _).1 (hread n)).1
  have l2 : ∀ n, 2 ≤ 4 * l n := fun n => by have := Nat.one_le_iff_ne_zero.2 (hl n); omega
  constructor
  · -- from below
    refine root_le (C := ∑' k, r k ^ 4) (Real.exp_pos _).le (h0 0) fun n => ?_
    obtain ⟨s1, s2⟩ := hs (n + 4) (by omega)
    have h1 : Real.exp (-b) ^ (n + 4) ≤ ∑' k, r k ^ (n + 4) := by
      refine ge_of_tendsto' s2 fun m => ?_
      obtain ⟨i, hi, hb⟩ := hlow m
      have q1 : Real.exp (-b / l m) ≤ lam m i / lam m (top m) := (le_div_iff₀ (spec m).top_pos).2 hb
      have q2 := pow_le_pow_left₀ (Real.exp_pos _).le q1 ((n + 4) * l m)
      rw [exp_div_pow (hl m)] at q2
      refine q2.trans (YMR110x.ratio_le_exc (spec m) ?_ hi)
      have := Nat.mul_le_mul_right (l m) (show 4 ≤ n + 4 by omega)
      exact (l2 m).trans this
    refine h1.trans ?_
    rw [mul_comm, ← tsum_mul_left]
    refine s1.tsum_le_tsum (fun k => ?_) ((hs 4 le_rfl).1.mul_left _)
    rw [pow_add]
    exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (h0 k) (ha (Nat.zero_le k)) n) (pow_nonneg (h0 k) 4)
  · -- from above
    refine root_le (C := ∑' k, r k ^ 4) (h0 0) (Real.exp_pos _).le fun n => ?_
    obtain ⟨s1, s2⟩ := hs (n + 4) (by omega)
    have h1 : r 0 ^ (n + 4) ≤ ∑' k, r k ^ (n + 4) := s1.le_tsum 0 fun k _ => pow_nonneg (h0 k) _
    refine h1.trans ?_
    have h2 := (hs 4 le_rfl).2.mul_const (Real.exp (-a) ^ n)
    refine le_of_tendsto_of_tendsto' s2 h2 fun m => ?_
    have q := exc_shift (spec m) (hup m) (l2 m) (n * l m)
    rw [exp_div_pow (hl m)] at q
    rw [add_mul, mul_comm (exc _ _ _)]
    exact q

end OnePage
#print axioms OnePage.first_level
