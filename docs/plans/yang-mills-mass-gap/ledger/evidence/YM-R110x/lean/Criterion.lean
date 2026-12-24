import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Complex.Exponential
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Topology.Algebra.InfiniteSum.Real
import Mathlib.Data.Nat.Log
import Mathlib.Tactic
/-!
# YM-R110x, Lemma 2 and Proposition 3: one box is enough for every circle

Real analysis about families of eigenvalues.  No lattice theory is formalized here.

* `Spectrum lam top`: the eigenvalues of a nonnegative Hilbert-Schmidt operator that is not zero, `lam top` the largest one.
  Only powers with exponent at least 2 have a trace here.
* `tr lam t`, `exc lam top t`: the trace of the t-th power, and the same without the eigenvalue `lam top` in units of it
  (called Z(t) and s(t) in the note).
* `Strip Z`: `Z x y` is the partition function of the box (x, y).  It is symmetric, and for every length `y` of the circle
  it is the trace of the x-th power of one operator.  `cost Z x y` is `2 log Z(x,y) - log Z(2x,y)`.
* `all_circles`: if the one number kappa = cost Z n (2n) is at most 1/19, then on **every** circle of length `y ≥ 2n`
  every eigenvalue except the largest one satisfies (lam j / lam top)^n <= (12/5) kappa.  In particular the largest
  eigenvalue is simple.
-/
set_option autoImplicit false
noncomputable section
namespace YMR110x
open Real

/-! ### Lemma 2 -/

/-- The eigenvalues of a nonnegative Hilbert-Schmidt operator that is not zero; `lam top` is the largest one. -/
structure Spectrum {ι : Type*} (lam : ι → ℝ) (top : ι) : Prop where
  top_pos : 0 < lam top
  nonneg : ∀ j, 0 ≤ lam j
  le_top : ∀ j, lam j ≤ lam top
  summable : Summable fun j => lam j ^ 2

section One
variable {ι : Type*} {lam : ι → ℝ} {top : ι} {t : ℕ}

def tr (lam : ι → ℝ) (t : ℕ) : ℝ := ∑' j, lam j ^ t

open Classical in
def exc (lam : ι → ℝ) (top : ι) (t : ℕ) : ℝ := ∑' j, if j = top then 0 else (lam j / lam top) ^ t

theorem ratio_nonneg (h : Spectrum lam top) (j : ι) : 0 ≤ lam j / lam top := div_nonneg (h.nonneg _) h.top_pos.le
theorem ratio_le_one (h : Spectrum lam top) (j : ι) : lam j / lam top ≤ 1 := (div_le_one h.top_pos).2 (h.le_top _)

theorem summable_ratio (h : Spectrum lam top) (ht : 2 ≤ t) : Summable fun j => (lam j / lam top) ^ t := by
  have hs : Summable fun j => (lam j / lam top) ^ 2 := by
    simp only [div_pow]; exact h.summable.div_const _
  exact Summable.of_nonneg_of_le (fun j => pow_nonneg (ratio_nonneg h j) t)
    (fun j => pow_le_pow_of_le_one (ratio_nonneg h j) (ratio_le_one h j) ht) hs

open Classical in
theorem term_nonneg (h : Spectrum lam top) (t : ℕ) (j : ι) : 0 ≤ if j = top then 0 else (lam j / lam top) ^ t := by
  split_ifs
  · exact le_rfl
  · exact pow_nonneg (ratio_nonneg h j) t

open Classical in
theorem summable_exc (h : Spectrum lam top) (ht : 2 ≤ t) :
    Summable fun j => if j = top then 0 else (lam j / lam top) ^ t := by
  refine Summable.of_nonneg_of_le (term_nonneg h t) (fun j => ?_) (summable_ratio h ht)
  split_ifs
  · exact pow_nonneg (ratio_nonneg h j) t
  · exact le_rfl

theorem exc_nonneg (h : Spectrum lam top) (t : ℕ) : 0 ≤ exc lam top t := tsum_nonneg (term_nonneg h t)

theorem tr_eq (h : Spectrum lam top) (ht : 2 ≤ t) : tr lam t = lam top ^ t * (1 + exc lam top t) := by
  classical
  have htop : lam top ≠ 0 := h.top_pos.ne'
  have e : ∀ j, lam j ^ t = lam top ^ t * (lam j / lam top) ^ t := fun j => by
    rw [div_pow, mul_div_cancel₀ _ (pow_ne_zero _ htop)]
  unfold tr exc
  rw [tsum_congr e, tsum_mul_left, (summable_ratio h ht).tsum_eq_add_tsum_ite top, div_self htop, one_pow]

theorem exc_anti (h : Spectrum lam top) {t' : ℕ} (ht : 2 ≤ t) (htt : t ≤ t') : exc lam top t' ≤ exc lam top t := by
  refine (summable_exc h (ht.trans htt)).tsum_le_tsum (fun j => ?_) (summable_exc h ht)
  split_ifs
  · exact le_rfl
  · exact pow_le_pow_of_le_one (ratio_nonneg h j) (ratio_le_one h j) htt

theorem ratio_le_exc (h : Spectrum lam top) (ht : 2 ≤ t) {j : ι} (hj : j ≠ top) :
    (lam j / lam top) ^ t ≤ exc lam top t := by
  classical
  have h1 := (summable_exc h ht).le_tsum j fun i _ => term_nonneg h t i
  rw [if_neg hj] at h1
  exact h1

theorem exc_double (h : Spectrum lam top) (ht : 2 ≤ t) : exc lam top (2*t) ≤ exc lam top t ^ 2 := by
  classical
  have h1 : ∀ j, (if j = top then 0 else (lam j / lam top) ^ (2*t)) ≤
      (if j = top then 0 else (lam j / lam top) ^ t) * exc lam top t := by
    intro j
    split_ifs with hj
    · simp
    · rw [two_mul, pow_add]
      exact mul_le_mul_of_nonneg_left (ratio_le_exc h ht hj) (pow_nonneg (ratio_nonneg h j) t)
  have h2 := (summable_exc h (show 2 ≤ 2*t by omega)).tsum_le_tsum h1 ((summable_exc h ht).mul_right _)
  rw [tsum_mul_right] at h2
  rw [sq]; exact h2

theorem log_tr (h : Spectrum lam top) (ht : 2 ≤ t) : log (tr lam t) = t * log (lam top) + log (1 + exc lam top t) := by
  have h1 : (1 + exc lam top t) ≠ 0 := by linarith [exc_nonneg h t]
  rw [tr_eq h ht, log_mul (pow_ne_zero _ h.top_pos.ne') h1, log_pow]

theorem cost_eq (h : Spectrum lam top) (ht : 2 ≤ t) :
    2 * log (tr lam t) - log (tr lam (2*t)) = 2 * log (1 + exc lam top t) - log (1 + exc lam top (2*t)) := by
  rw [log_tr h ht, log_tr h (show 2 ≤ 2*t by omega)]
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
end One

/-! ### Proposition 3 -/

def cost (Z : ℕ → ℕ → ℝ) (x y : ℕ) : ℝ := 2 * log (Z x y) - log (Z (2*x) y)

/-- `lam` are the eigenvalues of the transfer matrix on the circle of length `y`. -/
def Reads (Z : ℕ → ℕ → ℝ) (y : ℕ) {ι : Type} (lam : ι → ℝ) (top : ι) : Prop :=
  Spectrum lam top ∧ ∀ x, 2 ≤ x → Z x y = tr lam x

/-- `Z x y`: the partition function of the box (x, y).  Both ways to read a box agree. -/
structure Strip (Z : ℕ → ℕ → ℝ) : Prop where
  symm : ∀ x y, 2 ≤ x → 2 ≤ y → Z x y = Z y x
  spec : ∀ y, 2 ≤ y → ∃ (ι : Type) (lam : ι → ℝ) (top : ι), Reads Z y lam top

section Reads
variable {Z : ℕ → ℕ → ℝ} {x y : ℕ} {ι : Type} {lam : ι → ℝ} {top : ι}

theorem Reads.cost_eq (h : Reads Z y lam top) (hx : 2 ≤ x) :
    cost Z x y = 2 * log (1 + exc lam top x) - log (1 + exc lam top (2*x)) := by
  unfold cost
  rw [h.2 x hx, h.2 (2*x) (by omega), YMR110x.cost_eq h.1 hx]

theorem Reads.log_eq (h : Reads Z y lam top) (hx : 2 ≤ x) : log (Z x y) = x * log (lam top) + log (1 + exc lam top x) := by
  rw [h.2 x hx, log_tr h.1 hx]

theorem exc_two_le {ι : Type*} {lam : ι → ℝ} {top : ι} {t : ℕ} (h : Spectrum lam top) (ht : 2 ≤ t) :
    exc lam top (2*t) ≤ exc lam top t := exc_anti h ht (by omega)

/-- Lemma 2: `p(t) ≤ 1/9` gives `s(t) ≤ .54 p(t)`. -/
theorem Reads.exc_le (h : Reads Z y lam top) (hx : 2 ≤ x) (hp : cost Z x y ≤ 1/9) : exc lam top x ≤ 27/50 * cost Z x y := by
  rw [h.cost_eq hx] at hp ⊢
  exact ((scalar (exc_nonneg h.1 x) (exc_nonneg h.1 _) (exc_two_le h.1 hx) (exc_double h.1 hx)).2 hp).1
end Reads

variable {Z : ℕ → ℕ → ℝ} {n x y : ℕ}

/-- Lemma 2: `p(t) ≥ 0`. -/
theorem cost_nonneg (h : Strip Z) (hx : 2 ≤ x) (hy : 2 ≤ y) : 0 ≤ cost Z x y := by
  obtain ⟨ι, lam, top, hr⟩ := h.spec y hy
  rw [hr.cost_eq hx]
  exact (scalar (exc_nonneg hr.1 x) (exc_nonneg hr.1 _) (exc_two_le hr.1 hx) (exc_double hr.1 hx)).1

/-- Lemma 2: `p(t) ≤ 1/9` gives `p(2t) ≤ .58 p(t)²`. -/
theorem cost_double (h : Strip Z) (hx : 2 ≤ x) (hy : 2 ≤ y) (hp : cost Z x y ≤ 1/9) :
    cost Z (2*x) y ≤ 29/50 * cost Z x y ^ 2 := by
  obtain ⟨ι, lam, top, hr⟩ := h.spec y hy
  have h2 : 2 ≤ 2*x := by omega
  have h3 : 2 * exc lam top x ^ 2 ≤ 29/50 * cost Z x y ^ 2 := by
    rw [hr.cost_eq hx] at hp ⊢
    exact ((scalar (exc_nonneg hr.1 x) (exc_nonneg hr.1 _) (exc_two_le hr.1 hx) (exc_double hr.1 hx)).2 hp).2
  have h4 : 0 ≤ log (1 + exc lam top (2*(2*x))) := log_nonneg (by linarith [exc_nonneg hr.1 (2*(2*x))])
  have h5 : log (1 + exc lam top (2*x)) ≤ exc lam top (2*x) := by
    have := log_le_sub_one_of_pos (show 0 < 1 + exc lam top (2*x) by linarith [exc_nonneg hr.1 (2*x)])
    linarith
  have h6 := exc_double hr.1 hx
  rw [hr.cost_eq h2]
  linarith

/-- `kappa(n) = 2 log Z(n,2n) - log Z(2n,2n)` -/
def kap (Z : ℕ → ℕ → ℝ) (n : ℕ) : ℝ := cost Z n (2*n)

theorem kap_nonneg (h : Strip Z) (hn : 2 ≤ n) : 0 ≤ kap Z n := cost_nonneg h hn (by omega)

theorem kap_step (h : Strip Z) (hn : 2 ≤ n) (hk : kap Z n ≤ 1/19) : kap Z (2*n) ≤ 12/5 * kap Z n ^ 2 := by
  have h2 : 2 ≤ 2*n := by omega
  have h4 : 2 ≤ 2*(2*n) := by omega
  have hk0 := kap_nonneg h hn
  -- doubling the time on the circle 2n
  have ha : cost Z (2*n) (2*n) ≤ 29/50 * kap Z n ^ 2 := cost_double h hn h2 (by unfold kap at hk; linarith)
  -- doubling the circle, read in the other direction
  have hb : 0 ≤ cost Z (2*n) n := cost_nonneg h h2 hn
  have e : cost Z n (2*(2*n)) = 2 * kap Z n - 2 * cost Z (2*n) n + cost Z (2*n) (2*n) := by
    unfold kap cost
    rw [h.symm n (2*(2*n)) hn h4, h.symm (2*n) (2*(2*n)) h2 h4, h.symm n (2*n) hn h2]
    ring
  have hc0 : 0 ≤ cost Z n (2*(2*n)) := cost_nonneg h hn h4
  have hc : cost Z n (2*(2*n)) ≤ 2 * kap Z n + 29/50 * kap Z n ^ 2 := by linarith
  have hc9 : 2 * kap Z n + 29/50 * kap Z n ^ 2 ≤ 1/9 := by nlinarith
  have hd := cost_double h hn h4 (hc.trans hc9)
  have h5 : cost Z n (2*(2*n)) ^ 2 ≤ (2 * kap Z n + 29/50 * kap Z n ^ 2) ^ 2 := pow_le_pow_left₀ hc0 hc 2
  have h6 : (2 + 29/50 * kap Z n) ^ 2 ≤ 120/29 := by nlinarith
  have h7 : (2 * kap Z n + 29/50 * kap Z n ^ 2) ^ 2 = kap Z n ^ 2 * (2 + 29/50 * kap Z n) ^ 2 := by ring
  have h8 := mul_le_mul_of_nonneg_left h6 (sq_nonneg (kap Z n))
  change cost Z (2*n) (2*(2*n)) ≤ _
  rw [h7] at h5
  linarith

theorem kap_iterate (h : Strip Z) (hn : 2 ≤ n) (hk : kap Z n ≤ 1/19) (i : ℕ) :
    kap Z (2^i * n) ≤ 5/12 * (12/5 * kap Z n) ^ (2^i) := by
  have hk0 := kap_nonneg h hn
  have hq0 : 0 ≤ 12/5 * kap Z n := by linarith
  have hq1 : 12/5 * kap Z n ≤ 1 := by linarith
  induction i with
  | zero => simp only [pow_zero, one_mul, pow_one]; linarith
  | succ i ih =>
    have hpos : 2 ≤ 2^i * n := hn.trans (Nat.le_mul_of_pos_left n (Nat.two_pow_pos i))
    have h0 := kap_nonneg h hpos
    have h1 : (12/5 * kap Z n) ^ (2^i) ≤ 12/5 * kap Z n := pow_le_of_le_one hq0 hq1 (Nat.two_pow_pos i).ne'
    have h2 := kap_step h hpos (by linarith)
    have h3 := pow_le_pow_left₀ h0 ih 2
    have e1 : 2^(i+1) * n = 2 * (2^i * n) := by ring
    have e2 : (12/5 * kap Z n) ^ (2^(i+1)) = ((12/5 * kap Z n) ^ (2^i)) ^ 2 := by rw [← pow_mul, pow_succ]
    rw [e1, e2]
    linarith

/-- From the box (M, 2M) to every circle between 2M and 4M. -/
theorem between (h : Strip Z) {M : ℕ} (hM : 2 ≤ M) (hk : kap Z M ≤ 1/19) (h1 : 2*M ≤ y) (h2 : y ≤ 4*M)
    {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads Z y lam top) : exc lam top M ≤ 11/10 * kap Z M := by
  have hM2 : 2 ≤ 2*M := by omega
  have hy : 2 ≤ y := by omega
  have hk0 := kap_nonneg h hM
  obtain ⟨ι₁, l₁, t₁, r₁⟩ := h.spec M hM
  obtain ⟨ι₂, l₂, t₂, r₂⟩ := h.spec (2*M) hM2
  have s₁ := r₁.1
  have s₂ := r₂.1
  set γ := 2 * log (l₁ t₁) - log (l₂ t₂) with hγ
  -- the cost on the circle z, read in the other direction
  have G : ∀ z, 2 ≤ z → cost Z M z = z * γ + 2 * log (1 + exc l₁ t₁ z) - log (1 + exc l₂ t₂ z) := by
    intro z hz
    unfold cost
    rw [h.symm M z hM hz, h.symm (2*M) z hM2 hz, r₁.log_eq hz, r₂.log_eq hz, hγ]
    ring
  have pos1 : ∀ z, 0 ≤ log (1 + exc l₁ t₁ z) := fun z => log_nonneg (by linarith [exc_nonneg s₁ z])
  have pos2 : ∀ z, 0 ≤ log (1 + exc l₂ t₂ z) := fun z => log_nonneg (by linarith [exc_nonneg s₂ z])
  have mono : ∀ z z', 2 ≤ z → z ≤ z' → log (1 + exc l₁ t₁ z') ≤ log (1 + exc l₁ t₁ z) := fun z z' hz hzz =>
    log_le_log (by linarith [exc_nonneg s₁ z']) (by linarith [exc_anti s₁ hz hzz])
  have hγ0 : 0 ≤ γ := by
    by_contra hneg
    have hneg : 0 < -γ := by linarith [not_le.1 hneg]
    obtain ⟨z, hz⟩ := exists_nat_gt (2 * log (1 + exc l₁ t₁ 2) / (-γ) + 2)
    have hq : 0 ≤ 2 * log (1 + exc l₁ t₁ 2) / (-γ) := div_nonneg (by linarith [pos1 2]) hneg.le
    have hz2 : 2 ≤ z := by
      have : (2:ℝ) ≤ z := by linarith
      exact_mod_cast this
    have hz' : 2 * log (1 + exc l₁ t₁ 2) / (-γ) < z := by linarith
    rw [div_lt_iff₀ hneg] at hz'
    have hc := cost_nonneg h hM hz2
    rw [G z hz2] at hc
    have := mono 2 z le_rfl hz2
    linarith [pos2 z]
  have at2 : kap Z M = ((2*M : ℕ) : ℝ) * γ + 2 * log (1 + exc l₁ t₁ (2*M)) - log (1 + exc l₂ t₂ (2*M)) :=
    G (2*M) hM2
  have hys : (y : ℝ) * γ ≤ 2 * (((2*M : ℕ) : ℝ) * γ) := by
    have : (y : ℝ) ≤ 2 * ((2*M : ℕ) : ℝ) := by push_cast; exact_mod_cast (by omega : y ≤ 2*(2*M))
    nlinarith [mul_le_mul_of_nonneg_right this hγ0]
  have e1 : exc l₂ t₂ M ≤ 27/50 * kap Z M := r₂.exc_le hM (by change kap Z M ≤ _; linarith)
  have e2 : exc l₂ t₂ (2*M) ≤ (27/50 * kap Z M) ^ 2 :=
    (exc_double s₂ hM).trans (pow_le_pow_left₀ (exc_nonneg s₂ M) e1 2)
  have e3 : log (1 + exc l₂ t₂ (2*M)) ≤ exc l₂ t₂ (2*M) := by
    have := log_le_sub_one_of_pos (show 0 < 1 + exc l₂ t₂ (2*M) by linarith [exc_nonneg s₂ (2*M)])
    linarith
  have hc : cost Z M y ≤ 2 * kap Z M + 2 * (27/50 * kap Z M) ^ 2 := by
    rw [G y hy]
    have := mono (2*M) y hM2 h1
    linarith [pos1 (2*M), pos2 y]
  have hc2 : 2 * kap Z M + 2 * (27/50 * kap Z M) ^ 2 ≤ 2031/1000 * kap Z M := by nlinarith
  have hs := hr.exc_le hM (by linarith)
  linarith

/-- **Proposition 3.**  One box is enough for every circle. -/
theorem all_circles (h : Strip Z) (hn : 2 ≤ n) (hk : kap Z n ≤ 1/19) (hy : 2*n ≤ y)
    {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads Z y lam top) {j : ι} (hj : j ≠ top) :
    (lam j / lam top) ^ n ≤ 12/5 * kap Z n := by
  have hk0 := kap_nonneg h hn
  have hq0 : 0 ≤ 12/5 * kap Z n := by linarith
  have hq1 : 12/5 * kap Z n ≤ 1 := by linarith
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
  have hM : 2 ≤ 2^i * n := hn.trans (Nat.le_mul_of_pos_left n (Nat.two_pow_pos i))
  have hit := kap_iterate h hn hk i
  have h1 : (12/5 * kap Z n) ^ (2^i) ≤ 12/5 * kap Z n := pow_le_of_le_one hq0 hq1 (Nat.two_pow_pos i).ne'
  have hb := between h hM (by linarith) lo hi' hr
  have hpow : 0 ≤ (12/5 * kap Z n) ^ (2^i) := pow_nonneg hq0 _
  have hs := ratio_le_exc hr.1 hM hj
  have hfin : ((lam j / lam top) ^ n) ^ (2^i) ≤ (12/5 * kap Z n) ^ (2^i) := by
    rw [← pow_mul, mul_comm n (2^i)]
    linarith
  exact (pow_le_pow_iff_left₀ (pow_nonneg (ratio_nonneg hr.1 j) n) hq0 (Nat.two_pow_pos i).ne').1 hfin

/-- The numbers of Theorem 1: a cost of at most .0084 on the box (3l, 6l) gives the gap 1.3/l on every circle of length at
least 6l. -/
theorem gap_of_cost (h : Strip Z) {l : ℕ} (hl : 1 ≤ l) (hk : cost Z (3*l) (6*l) ≤ 84/10000) (hy : 6*l ≤ y)
    {ι : Type} {lam : ι → ℝ} {top : ι} (hr : Reads Z y lam top) {j : ι} (hj : j ≠ top) :
    lam j ≤ exp (-(13/10) / l) * lam top := by
  have e : kap Z (3*l) = cost Z (3*l) (6*l) := by unfold kap; congr 1; ring
  have h1 := all_circles h (n := 3*l) (by omega) (by rw [e]; linarith) (by omega) hr hj
  rw [e] at h1
  have hl0 : (0:ℝ) < l := by exact_mod_cast hl
  have h2 : (12/5 * (84/10000) : ℝ) ≤ exp (-(13/10) / l) ^ (3*l) := by
    have e1 : exp (-(13/10) / l) ^ (3*l) = exp (-(39/10)) := by
      rw [← exp_nat_mul]; congr 1; push_cast; field_simp; ring
    rw [e1, exp_neg]
    rw [show (12/5 * (84/10000) : ℝ) = (625/12.6)⁻¹ by norm_num]
    apply inv_anti₀ (exp_pos _)
    have e2 : exp (39/10) = exp 1 ^ 4 * exp (-(1/10)) := by
      rw [← exp_nat_mul, ← exp_add]; congr 1; norm_num
    have h3 := exp_one_lt_d9
    have h4 : exp (-(1/10)) ≤ 90485/100000 := by
      have h5 := Real.quadratic_le_exp_of_nonneg (x := 1/10) (by norm_num)
      have h6 : (1:ℝ) + 1/10 + (1/10)^2/2 + (1/10)^3/6 ≤ exp (1/10) := by
        have := Real.sum_le_exp_of_nonneg (x := 1/10) (by norm_num) 4
        norm_num [Finset.sum_range_succ, Nat.factorial] at this ⊢
        linarith
      rw [exp_neg]
      calc (exp (1/10))⁻¹ ≤ ((1:ℝ) + 1/10 + (1/10)^2/2 + (1/10)^3/6)⁻¹ := inv_anti₀ (by norm_num) h6
        _ ≤ _ := by norm_num
    rw [e2]
    have h7 : exp 1 ^ 4 ≤ (2.7182818286:ℝ)^4 := pow_le_pow_left₀ (exp_pos _).le h3.le 4
    calc exp 1 ^ 4 * exp (-(1/10)) ≤ (2.7182818286:ℝ)^4 * (90485/100000) := by
          exact mul_le_mul h7 h4 (exp_pos _).le (by positivity)
      _ ≤ _ := by norm_num
  have h3 : (lam j / lam top) ^ (3*l) ≤ exp (-(13/10) / l) ^ (3*l) := by
    refine h1.trans (le_trans ?_ h2)
    linarith
  have h4 := (pow_le_pow_iff_left₀ (ratio_nonneg hr.1 j) (exp_pos _).le (by omega : 3*l ≠ 0)).1 h3
  exact (div_le_iff₀ hr.1.top_pos).1 h4

end YMR110x
#print axioms YMR110x.all_circles
#print axioms YMR110x.gap_of_cost
