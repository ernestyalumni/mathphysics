import NativeMargin

/-! Dyadic bracketing of an arbitrary integer period and quantitative recession
of its selected scale. No divisibility of the native period is used. -/
set_option autoImplicit false
noncomputable section
namespace YMA07
open Filter
open scoped Topology

theorem bracket_exists {b N : ℕ} (hb : 0 < b) (hn : 4*b ≤ N) :
    ∃ k : ℕ, 4*(2^k*b) ≤ N ∧ N < 8*(2^k*b) := by
  have growth (n : ℕ) : n < 2^n := by
    induction n with
    | zero => decide
    | succ n ih => rw [pow_succ]; omega
  have ex : ∃ k : ℕ, N < 8*(2^k*b) := by
    refine ⟨N,?_⟩
    have pos : 1 ≤ b := hb
    have h := Nat.mul_le_mul_left (2^N) pos
    simp only [Nat.mul_one] at h
    have := growth N
    omega
  let k := Nat.find ex
  refine ⟨k,?_,Nat.find_spec ex⟩
  cases h : k with
  | zero => simpa using hn
  | succ a =>
    have small : a < Nat.find ex := by change a < k; omega
    have prev := Nat.find_min ex small
    change ¬ N < 8*(2^a*b) at prev
    rw [pow_succ]
    have e : 4*(2^a*2*b) = 8*(2^a*b) := by ring
    omega

theorem bracket_recedes {b N k l : ℕ}
    (room : 8*(2^l*b) ≤ N) (upper : N < 8*(2^k*b)) : l < k := by
  by_contra! h
  have hpow : (2:ℕ)^k ≤ 2^l := Nat.pow_le_pow_right (by decide) h
  have := Nat.mul_le_mul_right b hpow
  omega

/-- On the actual unit conversion (P and L physical, M mesh denominator), each
fixed exponent is eventually exceeded whenever the physical period escapes.
No convergence or bound on M is needed beyond positivity. -/
theorem bracket_tendsto {δ : Type*} {f : Filter δ} {P M k : δ → ℕ} {L : ℕ}
    (mesh : ∀ᶠ a in f, 0 < M a) (escape : Tendsto P f atTop)
    (upper : ∀ᶠ a in f, P a*M a < 8*(2^(k a)*(L*M a))) :
    Tendsto k f atTop := by
  apply tendsto_atTop.2
  intro l
  filter_upwards [mesh, upper, (tendsto_atTop.1 escape) (8*(2^l*L))] with a hm hu hp
  by_contra! h
  have hpow : (2:ℕ)^(k a) ≤ 2^l := Nat.pow_le_pow_right (by decide) h.le
  have bound := Nat.mul_le_mul_right (L*M a) hpow
  have bound2 := Nat.mul_le_mul_right (M a) hp
  rw [show 8*(2^l*L)*M a = 8*(2^l*(L*M a)) by ring] at bound2
  omega

theorem z_succ (k : ℕ) : z (k+1) = (z k)^2 := by
  simp only [z,pow_succ 2 k,pow_mul]

theorem allowance_le (k : ℕ) : z k/44 ≤ 1/45 := by
  have h : 1 ≤ (2:ℕ)^k := Nat.one_le_iff_ne_zero.mpr (by positivity)
  have p := pow_le_pow_of_le_one (by norm_num [alpha]: 0 ≤ alpha) (by norm_num [alpha] : alpha ≤ 1) h
  simp only [pow_one] at p
  unfold z
  norm_num [alpha] at p ⊢
  linarith

theorem z_tendsto : Tendsto z atTop (𝓝 0) := by
  have h : Tendsto (fun m : ℕ => alpha^m) atTop (𝓝 0) :=
    tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num [alpha]) (by norm_num [alpha])
  have j : Tendsto (fun j : ℕ => 2^j) atTop atTop :=
    tendsto_pow_atTop_atTop_of_one_lt (by decide)
  exact h.comp j

theorem eventual_tail_room {δ : Type*} {f : Filter δ} {k : δ → ℕ}
    (escape : Tendsto k f atTop) {ε : ℝ} (ep : 0 < ε) :
    ∀ᶠ a in f, 9*(z (k a + 1))^2/16 < ε := by
  have step : Tendsto (fun a => k a + 1) f atTop := by
    exact tendsto_atTop.2 fun j => ((tendsto_atTop.1 escape) j).mono (fun _ h => by omega)
  have h := (((z_tendsto.comp step).pow 2).const_mul (9:ℝ)).div_const 16
  have conv : Tendsto (fun a => 9*(z (k a+1))^2/16) f (𝓝 0) := by
    simpa only [Function.comp_apply,zero_pow (by decide : 2 ≠ 0),mul_zero,zero_div] using h
  exact (tendsto_order.mp conv).2 ε ep

#print axioms bracket_exists
#print axioms bracket_tendsto
#print axioms eventual_tail_room
end YMA07
end
