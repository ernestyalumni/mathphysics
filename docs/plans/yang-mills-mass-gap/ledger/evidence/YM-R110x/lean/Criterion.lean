import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Complex.Exponential
import Mathlib.Topology.Algebra.InfiniteSum.Real
import Mathlib.Data.Nat.Log
import Mathlib.Tactic
/-!
# YM-R110x, Lemma 2 and Proposition 3: one box is enough for every circle

Real analysis about sequences of eigenvalues.  No lattice theory is formalized here.

* `Spectrum lam`: the eigenvalues of a nonnegative trace class operator, the largest one first.
* `tr lam t`, `exc lam t`: the trace of the t-th power, and the same without the first eigenvalue in units of it
  (called Z(t) and s(t) in the note).  `cost lam t` is p(t) = 2 log Z(t) - log Z(2t).
* `Strip lam`: `lam y` are the eigenvalues of the transfer matrix on the circle of length `y`, and the partition function
  of the box (x, y) is the trace of x steps on the circle y and also the trace of y steps on the circle x.
* `all_circles`: if the one number kappa = 2 log Z(n,2n) - log Z(2n,2n) is at most 1/19, then on **every** circle of
  length at least 2n every other eigenvalue satisfies (lam_j / lam_0)^n <= (12/5) kappa.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open Real

/-! ### Lemma 2 -/

/-- The eigenvalues of a nonnegative trace class operator that is not zero, the largest one first. -/
structure Spectrum (lam : ℕ → ℝ) : Prop where
  top_pos : 0 < lam 0
  nonneg : ∀ j, 0 ≤ lam j
  le_top : ∀ j, lam j ≤ lam 0
  summable : Summable lam

def tr (lam : ℕ → ℝ) (t : ℕ) : ℝ := ∑' j, lam j ^ t
def exc (lam : ℕ → ℝ) (t : ℕ) : ℝ := ∑' j, (lam (j+1) / lam 0) ^ t
def cost (lam : ℕ → ℝ) (t : ℕ) : ℝ := 2 * log (tr lam t) - log (tr lam (2*t))

variable {lam : ℕ → ℝ} {t : ℕ}

theorem ratio_nonneg (h : Spectrum lam) (j : ℕ) : 0 ≤ lam (j+1) / lam 0 := div_nonneg (h.nonneg _) h.top_pos.le
theorem ratio_le_one (h : Spectrum lam) (j : ℕ) : lam (j+1) / lam 0 ≤ 1 := (div_le_one h.top_pos).2 (h.le_top _)

theorem summable_exc (h : Spectrum lam) (ht : 1 ≤ t) : Summable fun j => (lam (j+1) / lam 0) ^ t := by
  have hs : Summable fun j => lam (j+1) / lam 0 := ((summable_nat_add_iff 1).mpr h.summable).div_const _
  exact Summable.of_nonneg_of_le (fun j => pow_nonneg (ratio_nonneg h j) t)
    (fun j => pow_le_of_le_one (ratio_nonneg h j) (ratio_le_one h j) (by omega)) hs

theorem exc_nonneg (h : Spectrum lam) (t : ℕ) : 0 ≤ exc lam t := tsum_nonneg fun j => pow_nonneg (ratio_nonneg h j) t

theorem tr_eq (h : Spectrum lam) (ht : 1 ≤ t) : tr lam t = lam 0 ^ t * (1 + exc lam t) := by
  have htop : lam 0 ^ t ≠ 0 := pow_ne_zero _ h.top_pos.ne'
  have e : ∀ j, lam (j+1) ^ t = lam 0 ^ t * (lam (j+1) / lam 0) ^ t := fun j => by
    rw [div_pow, mul_div_cancel₀ _ htop]
  have h1 : Summable fun j => lam (j+1) ^ t := by
    simpa only [e] using (summable_exc h ht).mul_left (lam 0 ^ t)
  have h2 : Summable fun j => lam j ^ t := (summable_nat_add_iff 1).mp h1
  unfold tr exc
  rw [h2.tsum_eq_zero_add]
  simp_rw [e, tsum_mul_left]
  ring

theorem exc_anti (h : Spectrum lam) {t' : ℕ} (ht : 1 ≤ t) (htt : t ≤ t') : exc lam t' ≤ exc lam t :=
  (summable_exc h (ht.trans htt)).tsum_le_tsum
    (fun j => pow_le_pow_of_le_one (ratio_nonneg h j) (ratio_le_one h j) htt) (summable_exc h ht)

theorem ratio_le_exc (h : Spectrum lam) (ht : 1 ≤ t) (j : ℕ) : (lam (j+1) / lam 0) ^ t ≤ exc lam t :=
  (summable_exc h ht).le_tsum j fun i _ => pow_nonneg (ratio_nonneg h i) t

theorem exc_double (h : Spectrum lam) (ht : 1 ≤ t) : exc lam (2*t) ≤ exc lam t ^ 2 := by
  have h1 : ∀ j, (lam (j+1) / lam 0) ^ (2*t) ≤ (lam (j+1) / lam 0) ^ t * exc lam t := by
    intro j
    rw [two_mul, pow_add]
    exact mul_le_mul_of_nonneg_left (ratio_le_exc h ht j) (pow_nonneg (ratio_nonneg h j) t)
  have h2 := (summable_exc h (show 1 ≤ 2*t by omega)).tsum_le_tsum h1 ((summable_exc h ht).mul_right _)
  rw [tsum_mul_right] at h2
  rw [sq]; exact h2

theorem log_tr (h : Spectrum lam) (ht : 1 ≤ t) : log (tr lam t) = t * log (lam 0) + log (1 + exc lam t) := by
  have h1 : (1 + exc lam t) ≠ 0 := by linarith [exc_nonneg h t]
  rw [tr_eq h ht, log_mul (pow_ne_zero _ h.top_pos.ne') h1, log_pow]

theorem cost_eq (h : Spectrum lam) (ht : 1 ≤ t) :
    cost lam t = 2 * log (1 + exc lam t) - log (1 + exc lam (2*t)) := by
  unfold cost
  rw [log_tr h ht, log_tr h (show 1 ≤ 2*t by omega)]
  push_cast; ring

/-- `exp p - 1 ≤ 1.0578 p` for `0 ≤ p ≤ 1/9` (from the package YMFormal). -/
theorem exp_sub_one_le_ninth {p : ℝ} (h0 : 0 ≤ p) (h1 : p ≤ 1 / 9) : exp p - 1 ≤ 10578 / 10000 * p := by
  have h := Real.exp_bound' h0 (by linarith : p ≤ 1) (n := 4) (by norm_num)
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, Nat.factorial] at h
  norm_num at h
  have p2 : p ^ 2 ≤ 1 / 9 * p := by nlinarith
  have p3 : p ^ 3 ≤ 1 / 81 * p := by nlinarith
  have p4 : p ^ 4 ≤ 1 / 729 * p := by nlinarith [mul_nonneg h0 (sq_nonneg p)]
  nlinarith

/-- The two numbers `s = s(t)`, `s' = s(2t)` and the cost. -/
theorem scalar {s s' : ℝ} (hs : 0 ≤ s) (hs' : 0 ≤ s') (h1 : s' ≤ s) (h2 : s' ≤ s ^ 2) :
    0 ≤ 2 * log (1 + s) - log (1 + s') ∧
      (2 * log (1 + s) - log (1 + s') ≤ 1/9 → s ≤ 27/50 * (2 * log (1 + s) - log (1 + s')) ∧
        2 * s ^ 2 ≤ 29/50 * (2 * log (1 + s) - log (1 + s')) ^ 2) := by
  set p := 2 * log (1 + s) - log (1 + s') with hp
  have e : exp p = (1 + s) ^ 2 / (1 + s') := by
    rw [hp, exp_sub, exp_log (by linarith), two_mul, exp_add, exp_log (by linarith), sq]
  have hge : (1 + s) ≤ exp p := by
    rw [e, le_div_iff₀ (by linarith)]
    nlinarith [mul_nonneg (by linarith : (0:ℝ) ≤ 1 + s) (sub_nonneg.2 h1)]
  have hp0 : 0 ≤ p := by rw [← Real.one_le_exp_iff]; linarith
  refine ⟨hp0, fun h9 => ?_⟩
  have hy := exp_sub_one_le_ninth hp0 h9
  have hx : 1 + 2 * s / (1 + s ^ 2) ≤ exp p := by
    have h3 : 1 + 2 * s / (1 + s ^ 2) = (1 + s) ^ 2 / (1 + s ^ 2) := by field_simp; ring
    rw [h3, e]
    exact div_le_div_of_nonneg_left (by positivity) (by linarith) (by linarith)
  set y := exp p - 1 with hyd
  have hx2 : 2 * s ≤ y * (1 + s ^ 2) := by
    rw [← div_le_iff₀ (by positivity)]; linarith
  have hsy : s ≤ y := by linarith
  have hy0 : 0 ≤ y := hs.trans hsy
  have hy1 : y ≤ 1176 / 10000 := by linarith
  have hs2 : s ^ 2 ≤ 1384 / 100000 := by nlinarith
  have hfin : s ≤ 5363 / 10000 * p := by nlinarith [mul_le_mul_of_nonneg_left hs2 hy0]
  refine ⟨by linarith, ?_⟩
  have h5 : s ^ 2 ≤ (5363 / 10000 * p) ^ 2 := pow_le_pow_left₀ hs hfin 2
  nlinarith [sq_nonneg p]

theorem exc_two_le (h : Spectrum lam) (ht : 1 ≤ t) : exc lam (2*t) ≤ exc lam t := exc_anti h ht (by omega)

/-- Lemma 2: `p(t) ≥ 0`. -/
theorem cost_nonneg (h : Spectrum lam) (ht : 1 ≤ t) : 0 ≤ cost lam t := by
  rw [cost_eq h ht]
  exact (scalar (exc_nonneg h t) (exc_nonneg h _) (exc_two_le h ht) (exc_double h ht)).1

/-- Lemma 2: `p(t) ≤ 1/9` gives `s(t) ≤ .54 p(t)`. -/
theorem exc_le (h : Spectrum lam) (ht : 1 ≤ t) (hp : cost lam t ≤ 1/9) : exc lam t ≤ 27/50 * cost lam t := by
  rw [cost_eq h ht] at hp ⊢
  exact ((scalar (exc_nonneg h t) (exc_nonneg h _) (exc_two_le h ht) (exc_double h ht)).2 hp).1

/-- Lemma 2: `p(t) ≤ 1/9` gives `p(2t) ≤ .58 p(t)²`. -/
theorem cost_double (h : Spectrum lam) (ht : 1 ≤ t) (hp : cost lam t ≤ 1/9) :
    cost lam (2*t) ≤ 29/50 * cost lam t ^ 2 := by
  have h2 : 1 ≤ 2*t := by omega
  have h3 : 2 * exc lam t ^ 2 ≤ 29/50 * cost lam t ^ 2 := by
    rw [cost_eq h ht] at hp ⊢
    exact ((scalar (exc_nonneg h t) (exc_nonneg h _) (exc_two_le h ht) (exc_double h ht)).2 hp).2
  have h4 : 0 ≤ log (1 + exc lam (2*(2*t))) := log_nonneg (by linarith [exc_nonneg h (2*(2*t))])
  have h5 : log (1 + exc lam (2*t)) ≤ exc lam (2*t) := by
    have := log_le_sub_one_of_pos (show 0 < 1 + exc lam (2*t) by linarith [exc_nonneg h (2*t)])
    linarith
  have h6 := exc_double h ht
  rw [cost_eq h h2]
  linarith

/-! ### Proposition 3 -/

/-- `lam y`: the eigenvalues of the transfer matrix on the circle of length `y`.  Both ways to read a box agree. -/
structure Strip (lam : ℕ → ℕ → ℝ) : Prop where
  spec : ∀ y, 1 ≤ y → Spectrum (lam y)
  symm : ∀ x y, 1 ≤ x → 1 ≤ y → tr (lam y) x = tr (lam x) y

/-- `kappa(n) = 2 log Z(n,2n) - log Z(2n,2n)` -/
def kap (lam : ℕ → ℕ → ℝ) (n : ℕ) : ℝ := cost (lam (2*n)) n

variable {lam : ℕ → ℕ → ℝ} {n : ℕ}

theorem kap_nonneg (h : Strip lam) (hn : 1 ≤ n) : 0 ≤ kap lam n := cost_nonneg (h.spec _ (by omega)) hn

theorem kap_step (h : Strip lam) (hn : 1 ≤ n) (hk : kap lam n ≤ 1/19) : kap lam (2*n) ≤ 12/5 * kap lam n ^ 2 := by
  have h2 : 1 ≤ 2*n := by omega
  have h4 : 1 ≤ 2*(2*n) := by omega
  have hk0 := kap_nonneg h hn
  -- doubling the time on the circle 2n
  have ha : cost (lam (2*n)) (2*n) ≤ 29/50 * kap lam n ^ 2 := cost_double (h.spec _ h2) hn (by unfold kap at hk; linarith)
  -- doubling the circle, read in the other direction
  have hb : 0 ≤ cost (lam n) (2*n) := cost_nonneg (h.spec _ hn) h2
  have e : cost (lam (2*(2*n))) n = 2 * kap lam n - 2 * cost (lam n) (2*n) + cost (lam (2*n)) (2*n) := by
    unfold kap cost
    rw [h.symm n (2*(2*n)) hn h4, h.symm (2*n) (2*(2*n)) h2 h4, h.symm n (2*n) hn h2]
    ring
  have hc0 : 0 ≤ cost (lam (2*(2*n))) n := cost_nonneg (h.spec _ h4) hn
  have hc : cost (lam (2*(2*n))) n ≤ 2 * kap lam n + 29/50 * kap lam n ^ 2 := by linarith
  have hc9 : 2 * kap lam n + 29/50 * kap lam n ^ 2 ≤ 1/9 := by nlinarith
  have hd := cost_double (h.spec _ h4) hn (hc.trans hc9)
  have h5 : cost (lam (2*(2*n))) n ^ 2 ≤ (2 * kap lam n + 29/50 * kap lam n ^ 2) ^ 2 := pow_le_pow_left₀ hc0 hc 2
  have h6 : (2 + 29/50 * kap lam n) ^ 2 ≤ 120/29 := by nlinarith
  have h7 : (2 * kap lam n + 29/50 * kap lam n ^ 2) ^ 2 = kap lam n ^ 2 * (2 + 29/50 * kap lam n) ^ 2 := by ring
  have h8 := mul_le_mul_of_nonneg_left h6 (sq_nonneg (kap lam n))
  change cost (lam (2*(2*n))) (2*n) ≤ _
  rw [h7] at h5
  linarith

theorem kap_iterate (h : Strip lam) (hn : 1 ≤ n) (hk : kap lam n ≤ 1/19) (i : ℕ) :
    kap lam (2^i * n) ≤ 5/12 * (12/5 * kap lam n) ^ (2^i) := by
  have hk0 := kap_nonneg h hn
  have hq0 : 0 ≤ 12/5 * kap lam n := by linarith
  have hq1 : 12/5 * kap lam n ≤ 1 := by linarith
  induction i with
  | zero => simp only [pow_zero, one_mul, pow_one]; linarith
  | succ i ih =>
    have hpos : 1 ≤ 2^i * n := Nat.mul_pos (Nat.two_pow_pos i) hn
    have h0 := kap_nonneg h hpos
    have h1 : (12/5 * kap lam n) ^ (2^i) ≤ 12/5 * kap lam n := pow_le_of_le_one hq0 hq1 (Nat.two_pow_pos i).ne'
    have h2 := kap_step h hpos (by linarith)
    have h3 := pow_le_pow_left₀ h0 ih 2
    have e1 : 2^(i+1) * n = 2 * (2^i * n) := by ring
    have e2 : (12/5 * kap lam n) ^ (2^(i+1)) = ((12/5 * kap lam n) ^ (2^i)) ^ 2 := by rw [← pow_mul, pow_succ]
    rw [e1, e2]
    linarith

/-- From the box (M, 2M) to every circle between 2M and 4M. -/
theorem between (h : Strip lam) {M y : ℕ} (hM : 1 ≤ M) (hk : kap lam M ≤ 1/19) (h1 : 2*M ≤ y) (h2 : y ≤ 4*M) :
    exc (lam y) M ≤ 11/10 * kap lam M := by
  have hM2 : 1 ≤ 2*M := by omega
  have hy : 1 ≤ y := by omega
  have hk0 := kap_nonneg h hM
  have sM := h.spec M hM
  have s2 := h.spec (2*M) hM2
  set γ := 2 * log (lam M 0) - log (lam (2*M) 0) with hγ
  -- the cost on the circle z, read in the other direction
  have G : ∀ z, 1 ≤ z → cost (lam z) M =
      z * γ + 2 * log (1 + exc (lam M) z) - log (1 + exc (lam (2*M)) z) := by
    intro z hz
    unfold cost
    rw [h.symm M z hM hz, h.symm (2*M) z hM2 hz, log_tr sM hz, log_tr s2 hz, hγ]
    ring
  have pos1 : ∀ z, 0 ≤ log (1 + exc (lam M) z) := fun z => log_nonneg (by linarith [exc_nonneg sM z])
  have pos2 : ∀ z, 0 ≤ log (1 + exc (lam (2*M)) z) := fun z => log_nonneg (by linarith [exc_nonneg s2 z])
  have mono : ∀ z z', 1 ≤ z → z ≤ z' → log (1 + exc (lam M) z') ≤ log (1 + exc (lam M) z) := fun z z' hz hzz =>
    log_le_log (by linarith [exc_nonneg sM z']) (by linarith [exc_anti sM hz hzz])
  have hγ0 : 0 ≤ γ := by
    by_contra hneg
    have hneg : 0 < -γ := by linarith [not_le.1 hneg]
    obtain ⟨z, hz⟩ := exists_nat_gt (2 * log (1 + exc (lam M) 1) / (-γ))
    have hz1 : 1 ≤ z := by
      rcases Nat.eq_zero_or_pos z with h0 | h0
      · exfalso
        rw [h0] at hz
        have : 0 ≤ 2 * log (1 + exc (lam M) 1) / (-γ) := div_nonneg (by linarith [pos1 1]) hneg.le
        push_cast at hz; linarith
      · exact h0
    rw [div_lt_iff₀ hneg] at hz
    have hc := cost_nonneg (h.spec z hz1) hM
    rw [G z hz1] at hc
    have := mono 1 z le_rfl hz1
    linarith [pos2 z]
  have at2 : kap lam M = ((2*M : ℕ) : ℝ) * γ + 2 * log (1 + exc (lam M) (2*M)) - log (1 + exc (lam (2*M)) (2*M)) :=
    G (2*M) hM2
  have hys : (y : ℝ) * γ ≤ 2 * (((2*M : ℕ) : ℝ) * γ) := by
    have : (y : ℝ) ≤ 2 * ((2*M : ℕ) : ℝ) := by push_cast; exact_mod_cast (by omega : y ≤ 2*(2*M))
    nlinarith [mul_le_mul_of_nonneg_right this hγ0]
  have e1 : exc (lam (2*M)) M ≤ 27/50 * kap lam M := exc_le s2 hM (by change kap lam M ≤ _; linarith)
  have e2 : exc (lam (2*M)) (2*M) ≤ (27/50 * kap lam M) ^ 2 :=
    (exc_double s2 hM).trans (pow_le_pow_left₀ (exc_nonneg s2 M) e1 2)
  have e3 : log (1 + exc (lam (2*M)) (2*M)) ≤ exc (lam (2*M)) (2*M) := by
    have := log_le_sub_one_of_pos (show 0 < 1 + exc (lam (2*M)) (2*M) by linarith [exc_nonneg s2 (2*M)])
    linarith
  have hc : cost (lam y) M ≤ 2 * kap lam M + 2 * (27/50 * kap lam M) ^ 2 := by
    rw [G y hy]
    have := mono (2*M) y hM2 h1
    linarith [pos1 (2*M), pos2 y]
  have hc2 : 2 * kap lam M + 2 * (27/50 * kap lam M) ^ 2 ≤ 2031/1000 * kap lam M := by nlinarith
  have hs := exc_le (h.spec y hy) hM (by linarith)
  linarith

/-- **Proposition 3.**  One box is enough for every circle. -/
theorem all_circles (h : Strip lam) (hn : 1 ≤ n) (hk : kap lam n ≤ 1/19) {y : ℕ} (hy : 2*n ≤ y) (j : ℕ) :
    (lam y (j+1) / lam y 0) ^ n ≤ 12/5 * kap lam n := by
  have hk0 := kap_nonneg h hn
  have hq0 : 0 ≤ 12/5 * kap lam n := by linarith
  have hq1 : 12/5 * kap lam n ≤ 1 := by linarith
  -- the dyadic scale
  set i := Nat.log 2 (y / (2*n)) with hi
  have hn2 : 0 < 2*n := by omega
  have hd : y / (2*n) ≠ 0 := (Nat.div_pos hy hn2).ne'
  have lo : 2 * (2^i * n) ≤ y := by
    have h1 : 2^i ≤ y / (2*n) := Nat.pow_log_le_self 2 hd
    have h2 := (Nat.le_div_iff_mul_le hn2).1 h1
    calc 2 * (2^i * n) = 2^i * (2*n) := by ring
      _ ≤ y := h2
  have hi' : y ≤ 4 * (2^i * n) := by
    have h1 : y / (2*n) < 2^(i+1) := Nat.lt_pow_succ_log_self (by norm_num) _
    have h2 := (Nat.div_lt_iff_lt_mul hn2).1 h1
    calc y ≤ 2^(i+1) * (2*n) := h2.le
      _ = 4 * (2^i * n) := by ring
  have hM : 1 ≤ 2^i * n := Nat.mul_pos (Nat.two_pow_pos i) hn
  have hit := kap_iterate h hn hk i
  have h1 : (12/5 * kap lam n) ^ (2^i) ≤ 12/5 * kap lam n := pow_le_of_le_one hq0 hq1 (Nat.two_pow_pos i).ne'
  have hb := between h hM (by linarith) lo hi'
  have hpow : 0 ≤ (12/5 * kap lam n) ^ (2^i) := pow_nonneg hq0 _
  have sy := h.spec y (by omega)
  have hr := ratio_le_exc sy hM j
  have hfin : ((lam y (j+1) / lam y 0) ^ n) ^ (2^i) ≤ (12/5 * kap lam n) ^ (2^i) := by
    rw [← pow_mul, mul_comm n (2^i)]
    linarith
  exact (pow_le_pow_iff_left₀ (pow_nonneg (ratio_nonneg sy j) n) hq0 (Nat.two_pow_pos i).ne').1 hfin

end YMR110x
#print axioms YMR110x.all_circles
