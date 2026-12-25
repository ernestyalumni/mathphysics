import LimitFinal
import FirstLevel
/-!
# YM-R110ye: the spectra converge level by level

`OnePage.LimitAt l β ε j r` (the page `LimitPage.lean`) says that the partition functions, divided by the contribution of the largest eigenvalue,
converge to `1 + ∑ k, r k ^ t` for all times `t > 3`.  Here is what this says about the levels.  Let `ρ n k`, `k = 0, 1, 2, …`, be the ratios of the
eigenvalues of the lattice `n` to the largest one, without this one, in nonincreasing order (`Sorted`; every spectrum has such a sequence,
`sortedExists`).

* `powers_unique`: a nonincreasing sequence of numbers `≥ 0` is fixed by the sums of its powers;
* **`levels_converge`**: `ρ n k ^ l n → r k` for every `k`;
* **`energies_converge`**: if `r k ≠ 0`, the energies `-l n log (ρ n k)`, in units of the side of the small torus, converge to `-log (r k)`;
* `limitAt_unique`: for given lattices, sector and circle there is at most one `r`.

So each level converges, with its multiplicity, and the levels whose energy goes to infinity are those with `r k = 0`.  Nothing about the gauge
theory is used.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology
open YMR110x (exc Spectrum common_subseq sums_converge)

theorem root_le_five {u v C : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) (h : ∀ n : ℕ, u ^ (n + 5) ≤ C * v ^ n) : u ≤ v := by
  rcases hu.eq_or_lt with h0 | h0
  · rw [← h0]; exact hv
  · refine root_le (C := C / u) hu hv fun n => ?_
    rw [div_mul_eq_mul_div, le_div_iff₀ h0, ← pow_succ]
    exact h n

/-- If the sums of the powers of the two tails agree, the first terms compare. -/
theorem first_le {a b : ℕ → ℝ} (a0 : ∀ k, 0 ≤ a k) (b0 : ∀ k, 0 ≤ b k) (hb : Antitone b) (sa : ∀ n : ℕ, Summable fun k => a k ^ (n + 5))
    (sb : ∀ n : ℕ, Summable fun k => b k ^ (n + 5)) (k : ℕ) (h : ∀ n : ℕ, ∑' i, a (i + k) ^ (n + 5) = ∑' i, b (i + k) ^ (n + 5)) :
    a k ≤ b k := by
  refine root_le_five (C := ∑' i, b (i + k) ^ (0 + 5)) (a0 k) (b0 k) fun n => ?_
  have s1 : Summable fun i => a (i + k) ^ (n + 5) := (summable_nat_add_iff (f := fun i => a i ^ (n + 5)) k).2 (sa n)
  have s2 : ∀ n, Summable fun i => b (i + k) ^ (n + 5) := fun n => (summable_nat_add_iff (f := fun i => b i ^ (n + 5)) k).2 (sb n)
  have h1 : a k ^ (n + 5) ≤ ∑' i, a (i + k) ^ (n + 5) := by
    have := s1.le_tsum 0 fun i _ => pow_nonneg (a0 _) _
    rwa [Nat.zero_add] at this
  refine h1.trans ((h n).le.trans ?_)
  rw [← tsum_mul_right]
  refine (s2 n).tsum_le_tsum (fun i => ?_) ((s2 0).mul_right _)
  rw [Nat.zero_add, pow_add, mul_comm]
  exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (b0 _) (hb (Nat.le_add_left k i)) n) (pow_nonneg (b0 _) 5)

/-- **A nonincreasing sequence is fixed by the sums of its powers.** -/
theorem powers_unique {a b : ℕ → ℝ} (a0 : ∀ k, 0 ≤ a k) (b0 : ∀ k, 0 ≤ b k) (ha : Antitone a) (hb : Antitone b)
    (sa : ∀ n : ℕ, Summable fun k => a k ^ (n + 5)) (sb : ∀ n : ℕ, Summable fun k => b k ^ (n + 5))
    (h : ∀ n : ℕ, ∑' k, a k ^ (n + 5) = ∑' k, b k ^ (n + 5)) (k : ℕ) : a k = b k := by
  induction k using Nat.strong_induction_on with
  | _ k ih =>
    have tail : ∀ n : ℕ, ∑' i, a (i + k) ^ (n + 5) = ∑' i, b (i + k) ^ (n + 5) := fun n => by
      have e1 := (sa n).sum_add_tsum_nat_add k
      have e2 := (sb n).sum_add_tsum_nat_add k
      have e3 : ∑ i ∈ Finset.range k, a i ^ (n + 5) = ∑ i ∈ Finset.range k, b i ^ (n + 5) :=
        Finset.sum_congr rfl fun i hi => by rw [ih i (Finset.mem_range.1 hi)]
      linarith [h n]
    exact le_antisymm (first_le a0 b0 hb sa sb k tail) (first_le b0 a0 ha sb sa k fun n => (tail n).symm)

/-- The excited sums at the integer times `4, 5, 6, …` converge. -/
theorem exc_tendsto {l : ℕ → ℕ} {β : ℕ → ℝ} {ε : ℝ} {j : ℕ} {r : ℕ → ℝ} (hl : ∀ n, l n ≠ 0) (hr : LimitAt l β ε j r)
    {ι : ℕ → Type} {lam : ∀ n, ι n → ℝ} {top : ∀ n, ι n} (hread : ∀ n, Reads (Abox (l n) ε (β n)) (j * l n) (lam n) (top n))
    {T : ℕ} (h4 : 4 ≤ T) : (Summable fun k => r k ^ T) ∧ Tendsto (fun n => exc (lam n) (top n) (T * l n)) atTop (𝓝 (∑' k, r k ^ T)) := by
  obtain ⟨-, -, -, hT⟩ := hr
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

/-- **The spectra converge level by level.** -/
theorem levels_converge {l : ℕ → ℕ} {β : ℕ → ℝ} {ε : ℝ} {j : ℕ} {r : ℕ → ℝ} (hl : ∀ n, l n ≠ 0) (hr : LimitAt l β ε j r)
    {ι : ℕ → Type} {lam : ∀ n, ι n → ℝ} {top : ∀ n, ι n} (hread : ∀ n, Reads (Abox (l n) ε (β n)) (j * l n) (lam n) (top n))
    {ρ : ℕ → ℕ → ℝ} (hρ : ∀ n, Sorted (lam n) (top n) (ρ n)) (k : ℕ) : Tendsto (fun n => ρ n k ^ l n) atTop (𝓝 (r k)) := by
  have hE := fun {T : ℕ} (h4 : 4 ≤ T) => exc_tendsto hl hr hread h4
  obtain ⟨ra, r0, -, -⟩ := hr
  -- the ratios to the power `l n`
  obtain ⟨R, hR⟩ : ∃ R : ℕ → ℕ → ℝ, ∀ n k, R n k = ρ n k ^ l n := ⟨fun n k => ρ n k ^ l n, fun _ _ => rfl⟩
  have ρ1 : ∀ n k, ρ n k ≤ 1 := fun n k => (hρ n).le 1 zero_le_one (fun i _ => by
    rw [one_mul]
    exact ((reads_iff _ _ _ _).1 (hread n)).1.le_top i) k
  have R0 : ∀ n k, 0 ≤ R n k := fun n k => by rw [hR]; exact pow_nonneg ((hρ n).nonneg k) _
  have R1 : ∀ n k, R n k ≤ 1 := fun n k => by rw [hR]; exact pow_le_one₀ ((hρ n).nonneg k) (ρ1 n k)
  have Ra : ∀ n, Antitone (R n) := fun n a b hab => by
    rw [hR, hR]
    exact pow_le_pow_left₀ ((hρ n).nonneg b) ((hρ n).anti hab) _
  have hsum : ∀ n {T : ℕ}, 4 ≤ T → HasSum (fun k => R n k ^ (T:ℝ)) (exc (lam n) (top n) (T * l n)) := fun n T h4 => by
    have hx2 : 2 ≤ T * l n := le_trans (by omega) (Nat.mul_le_mul h4 (Nat.one_le_iff_ne_zero.2 (hl n)))
    refine ((hρ n).sum (T * l n) hx2).congr_fun ?_ |>.trans_eq rfl
    intro k
    rw [Real.rpow_natCast, hR, ← pow_mul, mul_comm]
  have goal : Tendsto (fun n => R n k) atTop (𝓝 (r k)) := by
    refine tendsto_of_subseq_tendsto fun ns hns => ?_
    obtain ⟨φ, hφ, ρ', hlim⟩ := common_subseq (ι := Unit) (fun n _ k => R (ns n) k) (fun _ _ _ => R0 _ _) fun _ _ _ => R1 _ _
    refine ⟨φ, ?_⟩
    have hsub : Tendsto (fun n => ns (φ n)) atTop atTop := hns.comp hφ.tendsto_atTop
    -- the sums of the fourth powers are bounded along the subsequence
    obtain ⟨C, hC⟩ := ((hE le_rfl).2.comp hsub).bddAbove_range
    have hC' : ∀ n, ∑' k, R (ns (φ n)) k ^ ((4:ℕ):ℝ) ≤ C := fun n => by
      rw [(hsum (ns (φ n)) le_rfl).tsum_eq]
      exact hC ⟨n, rfl⟩
    have conv : ∀ n : ℕ, (Summable fun k => ρ' () k ^ (n + 5)) ∧ ∑' k, ρ' () k ^ (n + 5) = ∑' k, r k ^ (n + 5) := fun n => by
      have h45 : (((4:ℕ):ℝ)) < ((n + 5 : ℕ) : ℝ) := by exact_mod_cast (by omega : 4 < n + 5)
      obtain ⟨s1, s2⟩ := sums_converge (r := fun m k => R (ns (φ m)) k) (ρ := ρ' ()) (fun _ _ => R0 _ _) (fun _ _ => R1 _ _) (fun _ => Ra _)
        (s := ((4:ℕ):ℝ)) (C := C) (by norm_num) (fun m => (hsum _ le_rfl).summable) hC' (hlim ()) h45 (τ := fun _ => ((n + 5 : ℕ) : ℝ))
        tendsto_const_nhds
      simp only [Real.rpow_natCast] at s1
      refine ⟨s1, ?_⟩
      have s3 := (hE (show 4 ≤ n + 5 by omega)).2.comp hsub
      have s4 : Tendsto (fun m => exc (lam (ns (φ m))) (top (ns (φ m))) ((n + 5) * l (ns (φ m)))) atTop (𝓝 (∑' k, ρ' () k ^ ((n + 5 : ℕ) : ℝ))) :=
        s2.congr fun m => (hsum (ns (φ m)) (show 4 ≤ n + 5 by omega)).tsum_eq
      have e := tendsto_nhds_unique s4 s3
      simpa only [Real.rpow_natCast] using e
    have e := powers_unique (a := ρ' ()) (b := r) (fun k => ge_of_tendsto' (hlim () k) fun _ => R0 _ _) r0
      (fun a b hab => le_of_tendsto_of_tendsto' (hlim () b) (hlim () a) fun _ => Ra _ hab) ra (fun n => (conv n).1)
      (fun n => (hE (show 4 ≤ n + 5 by omega)).1) (fun n => (conv n).2) k
    rw [← e]
    exact hlim () k
  exact goal.congr fun n => hR n k

/-- **The energies converge**, in units of the side of the small torus, for every level that stays at a finite energy. -/
theorem energies_converge {l : ℕ → ℕ} {β : ℕ → ℝ} {ε : ℝ} {j : ℕ} {r : ℕ → ℝ} (hl : ∀ n, l n ≠ 0) (hr : LimitAt l β ε j r)
    {ι : ℕ → Type} {lam : ∀ n, ι n → ℝ} {top : ∀ n, ι n} (hread : ∀ n, Reads (Abox (l n) ε (β n)) (j * l n) (lam n) (top n))
    {ρ : ℕ → ℕ → ℝ} (hρ : ∀ n, Sorted (lam n) (top n) (ρ n)) {k : ℕ} (hk : r k ≠ 0) :
    Tendsto (fun n => -((l n : ℝ) * Real.log (ρ n k))) atTop (𝓝 (-Real.log (r k))) := by
  have h := ((Real.continuousAt_log hk).tendsto.comp (levels_converge hl hr hread hρ k)).neg
  refine h.congr fun n => ?_
  change -Real.log (ρ n k ^ l n) = _
  rw [Real.log_pow]

/-- **The limit of the spectra is unique**, for given lattices. -/
theorem limitAt_unique {l : ℕ → ℕ} {β : ℕ → ℝ} {ε : ℝ} {j : ℕ} {r r' : ℕ → ℝ} (hl : ∀ n, l n ≠ 0) (hr : LimitAt l β ε j r)
    (hr' : LimitAt l β ε j r') {ι : ℕ → Type} {lam : ∀ n, ι n → ℝ} {top : ∀ n, ι n}
    (hread : ∀ n, Reads (Abox (l n) ε (β n)) (j * l n) (lam n) (top n)) : r = r' := by
  choose ρ hρ using fun n => sortedExists (ι n) (lam n) (top n) ((reads_iff _ _ _ _).1 (hread n)).1
  exact funext fun k => tendsto_nhds_unique (levels_converge hl hr hread hρ k) (levels_converge hl hr' hread hρ k)

end OnePage
#print axioms OnePage.levels_converge
#print axioms OnePage.energies_converge
#print axioms OnePage.limitAt_unique
