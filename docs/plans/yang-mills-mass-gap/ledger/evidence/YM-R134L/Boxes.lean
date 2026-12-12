import GrowthBase

set_option autoImplicit false
set_option maxHeartbeats 1200000

noncomputable section
namespace YMR134
open Real Finset Set Filter
open scoped Topology

/-! Pure rectangle algebra. A one-axis function gives the logarithm of
the partition at any time length on one fixed transverse box. -/

def cost (f : ℕ → ℝ) (m : ℕ) := 2 * f m - f (2*m)

def dilation (f : ℕ → ℝ) (m : ℕ) :=
  (1 + 1/(m:ℝ)) * f (2*m) - f (2*(m+1))

/-- Separate interface for the one-axis analysis. -/
structure Rules (B : Budget) (f : ℕ → ℝ) : Prop where
  nn : ∀ m, 0 < m → 0 ≤ cost f m
  grow : ∀ m, 0 < m → 0 ≤ dilation f m
  entropy : ∀ m, 0 < m → cost f m < B.cut →
    dilation f m ≤ (1/(m:ℝ))*B.eta * cost f m
  contract : ∀ m, 0 < m → cost f m < B.cut →
    cost f (m+1) ≤ cost f m ^ (1 + 1/(m:ℝ)) * exp ((1/(m:ℝ)) * (B.eps - log 2))

abbrev BoxLog := ℕ → ℕ → ℕ → ℕ → ℝ

def axis (g : BoxLog) (b c d : ℕ) : ℕ → ℝ := fun t => g t b c d

/-- These two permutations generate the axis symmetries needed below. -/
structure Symmetry (g : BoxLog) : Prop where
  swap : ∀ a b c d, 0 < a → 0 < b → 0 < c → 0 < d → g a b c d = g b a c d
  cycle : ∀ a b c d, 0 < a → 0 < b → 0 < c → 0 < d → g a b c d = g a c d b

def boxCost (g : BoxLog) (m : ℕ) := cost (axis g (2*m) (2*m) (2*m)) m

def AxisRules (B : Budget) (g : BoxLog) : Prop :=
  ∀ b c d : ℕ, 0 < b → 0 < c → 0 < d → Rules B (axis g b c d)

variable {g : BoxLog} {m c d : ℕ}

/-- Exchange the short direction and the transverse direction to be
lengthened. A positive dilation cost remains on the doubled box. -/
theorem exchange (S : Symmetry g) (hm : 0 < m) (hc : 0 < c) (hd : 0 < d) :
    cost (axis g (2*(m+1)) c d) m =
      (1 + 1/(m:ℝ)) * cost (axis g (2*m) c d) m -
      2 * dilation (axis g m c d) m + dilation (axis g (2*m) c d) m := by
  have a := S.swap m (2*(m+1)) c d hm (by positivity) hc hd
  have b := S.swap (2*m) (2*(m+1)) c d (by positivity) (by positivity) hc hd
  have e := S.swap m (2*m) c d hm (by positivity) hc hd
  simp only [cost, dilation, axis, a, b, e]
  ring

/-- The cycle places the next unaltered side first. -/
theorem cross {B : Budget} (S : Symmetry g) (R : AxisRules B g)
    (hm : 0 < m) (hc : 0 < c) (hd : 0 < d)
    (small : cost (axis g (2*m) c d) m < B.cut) :
    cost (axis g c d (2*(m+1))) m ≤
      factor B (1/(m:ℝ)) * cost (axis g (2*m) c d) m := by
  have rot : cost (axis g c d (2*(m+1))) m = cost (axis g (2*(m+1)) c d) m := by
    simp only [cost,axis]
    rw [S.cycle m (2*(m+1)) c d hm (by positivity) hc hd,
        S.cycle (2*m) (2*(m+1)) c d (by positivity) (by positivity) hc hd]
  rw [rot, exchange S hm hc hd]
  have lo := (R m c d hm hc hd).grow m hm
  have hi := (R (2*m) c d (by positivity) hc hd).entropy m hm small
  unfold factor
  linarith only [lo, hi]

theorem three_steps {B : Budget} (S : Symmetry g) (R : AxisRules B g)
    (hm : B.start ≤ m) (seed : boxCost g m ≤ B.bound) :
    let P := cost (axis g (2*(m+1)) (2*(m+1)) (2*(m+1))) m
    P ≤ factor B (1/(m:ℝ)) ^ 3 * boxCost g m ∧ P < B.cut := by
  intro P
  have mp := B.start_pos.trans_le hm
  have h : 1/(m:ℝ) ≤ 1 / (B.start:ℝ) := one_div_le_one_div_of_le (by exact_mod_cast B.start_pos) (by exact_mod_cast hm)
  let C := factor B (1 / (m : ℝ))
  have co : 1 ≤ C := factor_one B (by positivity)
  have cp : 0 ≤ C := by linarith
  have cap : C ^ 3 * B.bound < B.cut := factor_cap B (by positivity) h
  have nn := (R (2*m) (2*m) (2*m) (by positivity) (by positivity) (by positivity)).nn m mp
  change 0 ≤ boxCost g m at nn
  have size : ∀ j : ℕ, j ≤ 3 → C ^ j * boxCost g m < B.cut := by
    intro j hj
    exact lt_of_le_of_lt (mul_le_mul (pow_le_pow_right₀ co hj) seed nn (by positivity)) cap
  have b0 : boxCost g m < B.cut := by simpa using size 0 (by decide)
  have b1 : cost (axis g (2*m) (2*m) (2*(m+1))) m ≤ C ^ 1 * boxCost g m := by
    rw [pow_one]
    exact cross S R mp (by positivity) (by positivity) b0
  have b2 : cost (axis g (2*m) (2*(m+1)) (2*(m+1))) m ≤ C ^ 2 * boxCost g m := by
    refine (cross S R mp (by positivity) (by positivity) (b1.trans_lt (size 1 (by decide)))).trans ?_
    exact (mul_le_mul_of_nonneg_left b1 cp).trans_eq (by ring)
  have b3 : P ≤ C ^ 3 * boxCost g m := by
    refine (cross S R mp (by positivity) (by positivity) (b2.trans_lt (size 2 (by decide)))).trans ?_
    exact (mul_le_mul_of_nonneg_left b2 cp).trans_eq (by ring)
  exact ⟨b3,b3.trans_lt (size 3 le_rfl)⟩

theorem one_step {B : Budget} (S : Symmetry g) (R : AxisRules B g)
    (hm : B.start ≤ m) (seed : boxCost g m ≤ B.bound) :
    B.scale * boxCost g (m+1) ≤ (B.scale * boxCost g m) ^ (1 + 1 / (m:ℝ)) := by
  have mp := B.start_pos.trans_le hm
  have h : 1/(m:ℝ) ≤ 1 / (B.start:ℝ) := one_div_le_one_div_of_le (by exact_mod_cast B.start_pos) (by exact_mod_cast hm)
  obtain ⟨mixed,cap⟩ := three_steps S R hm seed
  have r := R (2*(m+1)) (2*(m+1)) (2*(m+1)) (by positivity) (by positivity) (by positivity)
  exact endpoint B (by positivity) h
    ((R (2*m) (2*m) (2*m) (by positivity) (by positivity) (by positivity)).nn m mp)
    (r.nn m mp) mixed (r.contract m mp cap)

theorem growth_of_rules {B : Budget} (S : Symmetry g) (R : AxisRules B g)
    {n : ℕ} (hm : B.start ≤ m) (hmn : m ≤ n) (seed : boxCost g m ≤ B.bound) :
    B.scale * boxCost g n ≤ (B.scale * boxCost g m) ^ ((n : ℝ) / m) := by
  apply iterate B (boxCost g) _ (fun _ => one_step S R) hm hmn seed
  intro k hk
  have kp := B.start_pos.trans_le hk
  exact (R (2*k) (2*k) (2*k) (by positivity) (by positivity) (by positivity)).nn k kp

#print axioms exchange
#print axioms three_steps
#print axioms growth_of_rules

end YMR134
end
