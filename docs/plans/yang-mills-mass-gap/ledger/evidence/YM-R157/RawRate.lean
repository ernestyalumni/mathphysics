import Dyadic

set_option autoImplicit false
set_option maxHeartbeats 3000000

noncomputable section
namespace YMR157
open Filter YM YMR134 Real

variable (G : Gauge)

/-- This event is the pointwise body of the unmarked six-percent test. -/
def Six (t : ℝ) (m : ℕ) : Prop :=
  0 ≤ t ∧ 50 * wilson G t m (2*m) (2*m) (2*m) ^ 2 ≤
    53 * wilson G t (2*m) (2*m) (2*m) (2*m)

/-- Only a bound on the final width. Stages, widths and bare endpoints can vary. -/
def Reached (z : ℝ) (limit : ℕ) : Prop :=
  ∃ (b : ℕ → ℕ) (t : ℕ → ℝ) (k : ℕ),
    Schedule G b t k ∧ t k = z ∧ b k ≤ limit

theorem seed_of_reached {z : ℝ} {m : ℕ} (paid : Reached G z m) : Six G z m := by
  obtain ⟨b,t,k,S,rfl,hm⟩ := paid
  obtain ⟨big,pos,_⟩ := at_level G S k le_rfl
  refine ⟨pos, ?_⟩
  have p : 0 < b k := by omega
  have hp : (0:ℝ) < b k := by exact_mod_cast p
  have ep : (1:ℝ) ≤ (m:ℝ) / b k := (le_div_iff₀ hp).mpr (by
    rw [one_mul]
    exact_mod_cast hm)
  have h := terminal_ratio G S hm
  have power := Real.rpow_le_rpow_of_exponent_ge (show (0:ℝ) < 1/2 by norm_num)
    (by norm_num) ep
  rw [Real.rpow_one] at power
  have den := wilson_positive G (t k) (2*m) (2*m) (2*m) (2*m)
    (by omega) (by omega) (by omega) (by omega)
  have r := (div_le_iff₀ den).mp (sub_le_iff_le_add.mp
    (h.trans (mul_le_mul_of_nonneg_left power (by norm_num))))
  linarith only [r, den]

theorem six_cost {z : ℝ} {m : ℕ} (p : 0 < m) (h : Six G z m) :
    kappa G z m ≤ 99/1699 := by
  have pos := wilson_positive G z
  have aux {A B : ℝ} (a : 0 < A) (b : 0 < B) (r : 50*A^2 ≤ 53*B) :
      2 * log A - log B ≤ 99/1699 := by
    have ex : (53:ℝ)/50 ≤ exp (99/1699) := by
      apply le_trans _ (Real.sum_le_exp_of_nonneg (x := 99/1699) (by norm_num) 5)
      norm_num [Finset.sum_range_succ, Nat.factorial]
    have hr : A^2/B ≤ 53/50 := (div_le_iff₀ b).mpr (by linarith)
    have v := (Real.log_le_iff_le_exp (by positivity : 0 < A^2/B)).mpr (hr.trans ex)
    rw [Real.log_div (by positivity) b.ne', Real.log_pow] at v
    simpa using v
  have h2 : 0 < 2*m := by omega
  exact aux (pos _ _ _ _ p h2 h2 h2) (pos _ _ _ _ h2 h2 h2 h2) h.2

theorem geometric :
    (99/100:ℝ)^(70:ℕ) ≤ 1699/3400 := by
  norm_num

/-- Only normalized mean actions enter this test. -/
def Net (z : ℝ) (m : ℕ) : Prop :=
  512 ≤ m ∧ 0 ≤ z ∧ (∫ u in (0:ℝ)..z, response G m u) ≤ 1/34

theorem net_of_seed {z : ℝ} {m : ℕ} (hm : 512 ≤ m) (seed : Six G z m) :
    Net G z (70*m) := by
  have p : 0 < m := by omega
  have hp : (0:ℝ) < m := by exact_mod_cast p
  have nn : 0 ≤ kappa G z m :=
    cost_nn (wilson_positive G z) (wilson_transfers G seed.1) p
  have h := wilson_growth_wide G seed.1 hm (show m ≤ 70*m by omega)
    ((six_cost G p seed).trans (by norm_num))
  have e : ((70*m : ℕ) : ℝ)/m = ((70:ℕ) : ℝ) := by push_cast; field_simp
  rw [e, Real.rpow_natCast] at h
  have cap : 1699/100 * kappa G z m ≤ 99/100 := by linarith [six_cost G p seed]
  have low := h.trans ((pow_le_pow_left₀ (by positivity) cap _).trans geometric)
  refine ⟨by omega,seed.1,?_⟩
  rw [cost_integral]
  linarith only [low]

theorem reached_of_net {z : ℝ} {m : ℕ} (h : Net G z m) : Reached G z m := by
  refine ⟨fun _ => m, fun _ => z, 0, ?_, rfl, le_rfl⟩
  refine ⟨h.1, ⟨h.2.1,Or.inl ?_⟩, fun i hi => by omega⟩
  simpa only [sub_zero] using h.2.2

theorem reached_of_seed {z : ℝ} {m : ℕ} (hm : 512 ≤ m) (seed : Six G z m) :
    Reached G z (70*m) := reached_of_net G (net_of_seed G hm seed)

variable {Γ : Type*} (F : Filter Γ) (β : Γ → ℝ) (M : Γ → ℕ)

/-- The fixed multiplier precedes the frequency quantifier. No choice of a
separate frequent set for each interval is permitted. -/
theorem frequent_iff (large : Tendsto M F atTop) :
    (∃ L : ℕ, 0 < L ∧ ∃ᶠ r in F, Six G (β r) (L*M r)) ↔
    (∃ L : ℕ, 0 < L ∧ ∃ᶠ r in F, Reached G (β r) (L*M r)) := by
  constructor
  · rintro ⟨L,hl,h⟩
    refine ⟨70*L,by positivity, (h.and_eventually (large.eventually
      (eventually_ge_atTop 512))).mono ?_⟩
    rintro r ⟨seed,hM⟩
    rw [Nat.mul_assoc]
    exact reached_of_seed G (hM.trans (Nat.le_mul_of_pos_left _ hl)) seed
  · rintro ⟨L,hl,h⟩
    exact ⟨L,hl,h.mono fun r paid => seed_of_reached G paid⟩

/-- Equivalent single-integral statement. The price comparison is at exactly
L times the mesh, with the same bare parameter and frequency filter. -/
theorem net_iff (large : Tendsto M F atTop) :
    (∃ L : ℕ, 0 < L ∧ ∃ᶠ r in F, Six G (β r) (L*M r)) ↔
    (∃ L : ℕ, 0 < L ∧ ∃ᶠ r in F, Net G (β r) (L*M r)) := by
  constructor
  · rintro ⟨L,hl,h⟩
    refine ⟨70*L,by positivity, (h.and_eventually (large.eventually
      (eventually_ge_atTop 512))).mono ?_⟩
    rintro r ⟨seed,hM⟩
    rw [Nat.mul_assoc]
    exact net_of_seed G (hM.trans (Nat.le_mul_of_pos_left _ hl)) seed
  · rintro ⟨L,hl,h⟩
    exact ⟨L,hl,h.mono fun r paid => seed_of_reached G (reached_of_net G paid)⟩

#print axioms seed_of_reached
#print axioms six_cost
#print axioms geometric
#print axioms net_of_seed
#print axioms reached_of_net
#print axioms net_iff
#print axioms reached_of_seed
#print axioms frequent_iff
end YMR157
end
