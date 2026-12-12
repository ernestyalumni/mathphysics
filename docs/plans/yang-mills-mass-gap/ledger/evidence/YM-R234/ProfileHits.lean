import EntropyWilson

set_option autoImplicit false
set_option maxHeartbeats 2400000

noncomputable section
namespace YMR234
open YM YMR134 YMR168 Finset Filter
open scoped Topology

variable {t : ℝ} {m N J : ℕ} {C : ℕ → ℝ}

/-- At q = 1/64 it is enough to take N with 2^N at least the period. -/
theorem first_term (u : t ≤ (m:ℝ)) (hm : 100 ≤ m)
    (hN : m ≤ 2^N) :
    start t m (1/64) N J ≤ 1/40 := by
  have hbig : (100:ℝ) ≤ m := by exact_mod_cast hm
  have hp : 0 < (m:ℝ) := by linarith
  have h : (m:ℝ) ≤ 2^(N+J) := by
    have h' : (m:ℝ) ≤ 2^N := by exact_mod_cast hN
    exact h'.trans (pow_le_pow_right₀ (by norm_num) (by omega))
  have h₁ : (m:ℝ)^6 * (1/64:ℝ)^(N+J) ≤ 1 := by
    apply le_trans (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hp.le h 6) (by positivity))
    rw [← pow_mul, Nat.mul_comm, pow_mul, ← mul_pow]
    norm_num
  have h₂ : (m:ℝ)^2 ≥ 10000 := by
    linarith only [pow_le_pow_left₀ (by norm_num) hbig 2]
  unfold start
  apply le_trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left u (by norm_num : (0:ℝ) ≤ 24))
      (by positivity : 0 ≤ (2*(m:ℝ))^3)) (by positivity))
  apply le_of_mul_le_mul_left _ (sq_pos_of_pos hp)
  linarith only [h₁,h₂]

/-- The list has a repeated cost at index J. The bound also applies if
N or J is zero. -/
theorem positive_charges {q : ℝ} (hq : 0 ≤ q)
    (hC : ∀ j ≤ J, 0 ≤ C j) :
    charges q N J C ≤ ∑ j ∈ range (J+1), 4*q^j*C j := by
  have a : 0 ≤ ∑ j ∈ range J, q^j*C j :=
    sum_nonneg fun j hj => mul_nonneg (pow_nonneg hq _) (hC j (mem_range.mp hj).le)
  have b : 0 ≤ q^J * q^N * C J := mul_nonneg
    (mul_nonneg (pow_nonneg hq _) (pow_nonneg hq _)) (hC J le_rfl)
  have id : (∑ j ∈ range J, 4*q^j*C j) = 4*(∑ j ∈ range J, q^j*C j) := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j _
    ring
  unfold charges
  rw [sum_range_succ, id]
  linarith only [b, mul_nonneg hq a]

theorem profile_sum {f : ℕ → ℝ} (hf : ∀ j, 0 ≤ f j)
    (hs : Summable f)
    (hC : ∀ j ≤ J, 0 ≤ C j ∧ 4*(1/64:ℝ)^j*C j ≤ f j) :
    charges (1/64) N J C ≤ ∑' j, f j := by
  apply (positive_charges (by norm_num) (fun j hj => (hC j hj).1)).trans
  apply le_trans _ (hs.sum_le_tsum (range (J+1)) fun j _ => hf j)
  exact Finset.sum_le_sum fun j hj => (hC j (by have := mem_range.mp hj; omega)).2

/-- Pointwise in the dyadic index and uniform in the fine mesh. -/
def Hits (G : Gauge) (f : ℕ → ℝ) (t : ℝ) (m : ℕ) : Prop :=
  100 ≤ m ∧ t ≤ (m:ℝ) ∧ ∃ N J A C,
    m ≤ 2^N ∧ Chain Step t m (1/64) N J (kappa G t m) A C ∧
    ∀ j ≤ J, 0 ≤ C j ∧ 4*(1/64:ℝ)^j*C j ≤ f j

variable (G : Gauge) {ι : Type*} (l : Filter ι) (β : ι → ℝ) (M : ι → ℕ)

/-- A common summable envelope lets us fix one multiplier before taking
frequent hits. The chains and the lengths of their lists may still vary. -/
theorem fixed_multiplier {f : ℕ → ℕ → ℝ} {w : ℕ → ℝ} (hw : Summable w)
    (dom : ∀ L j, 0 ≤ f L j ∧ f L j ≤ w j)
    (limit : ∀ j, Tendsto (fun L => f L j) atTop (𝓝 0))
    (many : ∃ᶠ L in atTop, ∃ᶠ i in l, Hits G (f L) (β i) (L*M i)) :
    Often l β M (Six G) := by
  have lim : Tendsto (fun L => ∑' j, f L j) atTop (𝓝 0) := by
    have aux := tendsto_tsum_of_dominated_convergence (f := f) (g := fun _ => 0) hw
      limit (Eventually.of_forall fun L j => by
        rw [Real.norm_eq_abs, abs_of_nonneg (dom L j).1]
        exact (dom L j).2)
    simpa using aux
  have ev := (eventually_gt_atTop (0:ℕ)).and (lim.eventually
    (gt_mem_nhds (by norm_num : (0:ℝ) < 1/40)))
  obtain ⟨L,occur,hL,small⟩ := (many.and_eventually ev).exists
  have hs : Summable (f L) :=
    Summable.of_nonneg_of_le (fun j => (dom L j).1) (fun j => (dom L j).2) hw
  refine ⟨L,hL,occur.mono ?_⟩
  rintro i ⟨hm,ht,N,J,A,C,hN,chain,cap⟩
  have bg := first_term (J := J) ht hm hN
  have costs := profile_sum (N := N) (fun j => (dom L j).1) hs cap
  refine wilson_six G (by omega) chain ?_
  unfold budget
  linarith only [bg,costs,small]

#print axioms first_term
#print axioms positive_charges
#print axioms profile_sum
#print axioms fixed_multiplier

end YMR234
end
