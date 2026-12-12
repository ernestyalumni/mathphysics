import BinaryCuts

set_option autoImplicit false
set_option maxHeartbeats 2000000

noncomputable section
namespace YMR185
open Real Set MeasureTheory

/-- Each cut is traversed in decreasing log tilt. This only asks for
monotonicity of H across the unused part between two tested windows. -/
structure Strip (r : ℕ) where
  cut : ℕ → Cut
  boundary : ℕ → ℝ
  top : boundary 0 ≤ 1
  start : ∀ j < r, (cut j).H 1 ≤ boundary j
  stop : ∀ j < r, boundary (j+1) = (cut j).H (-1)

variable {r : ℕ} {a b m : ℝ} (p : Strip r)

def Good (m : ℝ) (S : ℕ → Set ℝ) : Prop :=
  (∀ j < r, MeasurableSet (S j) ∧ Tests (p.cut j) m (S j)) ∧
  m/4 ≤ ∑ j ∈ Finset.range r, volume.real (S j)

def Captures (a b : ℝ) := ∀ j < r, Tracks (p.cut j) a b

def height (j : ℕ) := p.boundary j - 1/144

lemma finite_steps (z : ℕ → ℝ) (n : ℕ) :
    (∑ j ∈ Finset.range n, (z j - z (j+1))) = z 0 - z n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_range_succ, ih]
    ring

theorem cost_sum {S : ℕ → Set ℝ} (hm : 0 < m) (test : Good p m S)
    (lo : ∀ j < r, ∀ s, 1/144 < above (p.cut j) s) :
    5 ≤ log (height p 0) - log (height p r) := by
  have step (j : ℕ) (hj : j < r) :
      20/m * volume.real (S j) ≤ log (height p j) - log (height p (j+1)) := by
    have hs : above (p.cut j) 1 ≤ height p j := sub_le_sub (p.start j hj) le_rfl
    have ha : 0 < above (p.cut j) 1 := lt_trans (by norm_num) (lo j hj 1)
    have h0 : height p (j+1) = above (p.cut j) (-1) := by
      unfold height above
      rw [p.stop j hj]
    rw [h0]
    exact (pay hm (lo j hj) (test.1 j hj).2 (test.1 j hj).1).trans
      (sub_le_sub (log_le_log ha hs) le_rfl)
  have tel : 20/m * (∑ j ∈ Finset.range r, volume.real (S j)) ≤
      log (height p 0) - log (height p r) := by
    rw [Finset.mul_sum]
    have eq : (∑ j ∈ Finset.range r, (log (height p j) - log (height p (j+1)))) =
        log (height p 0) - log (height p r) :=
      finite_steps (fun j => log (height p j)) r
    rw [← eq]
    exact Finset.sum_le_sum fun j hj => step j (Finset.mem_range.mp hj)
  have eq : (5 : ℝ) = 20 / m * (m / 4) := by
    field_simp
    norm_num
  exact le_trans (le_of_eq eq) ((mul_le_mul_of_nonneg_left test.2 (by positivity)).trans tel)

lemma exp_five : (144:ℝ) < exp 5 := by
  apply lt_of_lt_of_le _ (Real.sum_le_exp_of_nonneg (x := 5) (by norm_num) 13)
  norm_num [Finset.sum_range_succ, Nat.factorial]

theorem binary_strict {S : ℕ → Set ℝ} (hr : 0 < r)
    (hm : 0 < m) (ha : 0 < a) (tracks : Captures p a b) (test : Good p m S) :
    50 * a^2 < 53 * b := by
  by_contra! bad
  have lo := fun j hj => lower ha bad (tracks j hj)
  have hlast : 1/144 < height p r := by
    let j := r - 1
    have hj : j < r := by unfold j; omega
    have h : height p r = above (p.cut j) (-1) := by
      unfold height above
      rw [← p.stop j hj, show j+1 = r by unfold j; omega]
    rw [h]
    exact lo j hj (-1)
  have first := lt_trans (by norm_num : (0:ℝ) < 1/144) (lo 0 hr 1)
  have hi : 0 < height p 0 := first.trans_le (sub_le_sub (p.start 0 hr) le_rfl)
  have last : 0 < height p r := lt_trans (by norm_num) hlast
  have charge := cost_sum p hm test lo
  rw [← log_div hi.ne' last.ne'] at charge
  have div : exp 5 ≤ height p 0 / height p r := (Real.le_log_iff_exp_le (by positivity)).mp charge
  have contra := (lt_div_iff₀ last).mp (exp_five.trans_le div)
  unfold height at contra hlast
  linarith only [hlast, contra, p.top]

#print axioms finite_steps
#print axioms cost_sum
#print axioms exp_five
#print axioms binary_strict

end YMR185
end
