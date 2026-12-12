import Cross

set_option autoImplicit false
set_option maxHeartbeats 2800000

noncomputable section
namespace YMR157
open YM YMR134 MeasureTheory Real Set
open scoped Topology

variable (G : Gauge)

/-- Either an integrated price bound or an instantaneous one only in the
open crossing region. Both are signed. -/
def Paid (b : ℕ) (s t lo : ℝ) : Prop :=
  s ≤ t ∧ ((∫ z in s..t, response G b z) ≤ 1/34 - lo ∨
    ∀ z ∈ Ioo s t, kappa G z b ∈ Ioo lo (1/34) →
      (t-s) * response G b z ≤ 1/34 - lo)

theorem paid_step {b : ℕ} {s t lo : ℝ} (low : lo < 1/34)
    (start : kappa G s b ≤ lo) (paid : Paid G b s t lo) :
    kappa G t b ≤ 1/34 := by
  rcases paid with ⟨ord, net | localBound⟩
  · rw [signed_change] at net
    linarith
  · exact action_band G b ord low start localBound

theorem double_entry {b : ℕ} {t : ℝ} (ht : 0 ≤ t) (hb : 512 ≤ b)
    (seed : kappa G t b ≤ 1/34) : kappa G t (2*b) ≤ 1/68 := by
  have pos : 0 < b := by omega
  have hp : (0:ℝ) < b := by exact_mod_cast pos
  have nn : 0 ≤ kappa G t b :=
    cost_nn (wilson_positive G t) (wilson_transfers G ht) pos
  have key := wilson_growth_wide G ht hb (show b ≤ 2*b by omega) (seed.trans (by norm_num))
  have pow2 : ((2*b:ℕ) : ℝ) / b = ((2:ℕ) : ℝ) := by
    push_cast
    field_simp
  rw [pow2, Real.rpow_natCast] at key
  have sq := pow_le_pow_left₀ (show (0:ℝ) ≤ 1699/100 * kappa G t b by positivity)
    (mul_le_mul_of_nonneg_left seed (show (0:ℝ) ≤ 1699/100 by norm_num)) 2
  linarith only [key, sq]

/-- A finite list of bare endpoints, with one signed test per width.
The first interval runs from zero. The other tests can mix the two options. -/
structure Schedule (b : ℕ → ℕ) (t : ℕ → ℝ) (k : ℕ) : Prop where
  size : 512 ≤ b 0
  first : Paid G (b 0) 0 (t 0) 0
  step (i : ℕ) : i < k → b (i+1) = 2*b i ∧ Paid G (b (i+1)) (t i) (t (i+1)) (1/68)

variable {b : ℕ → ℕ} {t : ℕ → ℝ} {k : ℕ}

theorem at_level (S : Schedule G b t k) (j : ℕ) (hj : j ≤ k) :
    512 ≤ b j ∧ 0 ≤ t j ∧ kappa G (t j) (b j) ≤ 1/34 := by
  induction j with
  | zero =>
    exact ⟨S.size,S.first.1,paid_step G (by norm_num) (zero_cost G _).le S.first⟩
  | succ i ih =>
    obtain ⟨big,pos,seed⟩ := ih (by omega)
    obtain ⟨eq,paid⟩ := S.step i (by omega)
    have entry : kappa G (t i) (b (i+1)) ≤ 1/68 := by
      rw [eq]
      exact double_entry G pos big seed
    exact ⟨by omega,pos.trans paid.1,paid_step G (by norm_num) entry paid⟩

theorem terminal_cost (S : Schedule G b t k) : kappa G (t k) (b k) ≤ 1/34 :=
  (at_level G S k le_rfl).2.2

theorem terminal_ratio (S : Schedule G b t k) {n : ℕ} (hn : b k ≤ n) :
    wilson G (t k) n (2*n) (2*n) (2*n) ^ 2 /
      wilson G (t k) (2*n) (2*n) (2*n) (2*n) - 1 ≤
      425/6796 * ((1/2 : ℝ) ^ ((n:ℝ)/b k)) := by
  obtain ⟨big,pos,seed⟩ := at_level G S k le_rfl
  have h := wilson_ratio_wide G pos big hn (by norm_num : (0:ℝ) < 1/34)
    (by norm_num) seed
  exact h.trans (mul_le_mul_of_nonneg_left
    (Real.rpow_le_rpow (by norm_num) (by norm_num) (by positivity)) (by norm_num))

theorem terminal_seed (S : Schedule G b t k) :
    50 * wilson G (t k) (b k) (2*b k) (2*b k) (2*b k) ^ 2 ≤
      53 * wilson G (t k) (2*b k) (2*b k) (2*b k) (2*b k) := by
  have h := terminal_ratio G S (n := b k) le_rfl
  have big := (at_level G S k le_rfl).1
  have p : 0 < b k := by omega
  have eq : (b k : ℝ) / b k = 1 := div_self (by positivity)
  rw [eq, Real.rpow_one] at h
  have den := wilson_positive G (t k) (2*b k) (2*b k) (2*b k) (2*b k)
    (by omega) (by omega) (by omega) (by omega)
  have r := (div_le_iff₀ den).mp (sub_le_iff_le_add.mp h)
  linarith only [r, den]

#print axioms paid_step
#print axioms double_entry
#print axioms at_level
#print axioms terminal_cost
#print axioms terminal_ratio
#print axioms terminal_seed
end YMR157
end
