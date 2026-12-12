import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 3200000

noncomputable section
namespace YMR212

open Real Filter

/- T is the total regression information and e is the exceptional charge.
After screening, G bounds the contracted part from good observations. -/
theorem screening (K G T e α S B : ℝ)
    (hK : K ≤ G+e) (hg : G ≤ α*(T-e))
    (ha : 0 ≤ α) (ht : T ≤ 4*S^3*B) :
    K ≤ 4*α*S^3*B+(1-α)*e := by
  linarith only [hK, hg, mul_le_mul_of_nonneg_left ht ha]

theorem sameRatio (L b M : ℝ) (hb : 0 < b) (hm : 0 < M) :
    2*(L*M)/(b*M)-1 = 2*L/b-1 := by
  field_simp

def priceLimit (b c B L : ℝ) : ℝ :=
  20*B*(2*L/b-1)^3 * exp (-(c*(L/2-b)))

theorem referenceBound (K S R α e x L b c B : ℝ)
    (hK : K ≤ 4*α*S^3*R+(1-α)*e)
    (hS : S = 2*L/b-1) (hs : 0 ≤ S)
    (hr : 0 ≤ R) (hB : R ≤ B) (ha : 0 ≤ α) (hu : α ≤ 1)
    (hx : c*(L/2-b) ≤ x) (hd : α ≤ 5*exp (-x)) (he : e ≤ 1/40) :
    K ≤ priceLimit b c B L+1/40 := by
  have h1 : α ≤ 5*exp (-(c*(L/2-b))) :=
    hd.trans (mul_le_mul_of_nonneg_left (Real.exp_le_exp.mpr (neg_le_neg hx)) (by norm_num))
  have h2 := mul_le_mul_of_nonneg_right
    (mul_le_mul h1 hB hr (by positivity)) (pow_nonneg hs 3)
  have h3 := mul_le_mul_of_nonneg_left he (sub_nonneg.mpr hu)
  unfold priceLimit
  rw [← hS]
  linarith only [hK,h2,h3,ha]

theorem largeMultiplier (b c B : ℝ) (hb : 0 < b) (hc : 0 < c) (hB : 0 ≤ B) :
    ∃ n : ℕ, ∀ L : ℕ, n ≤ L → 2*b < L ∧ priceLimit b c B L < 1/40 := by
  let D := 20*B*(4/(b*c))^3*exp (c*b)
  have ht : Tendsto (fun x : ℝ => D*(x^3*exp (-x))) atTop (nhds 0) := by
    simpa using (Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero 3).const_mul D
  obtain ⟨y,hy⟩ := eventually_atTop.mp (ht.eventually (gt_mem_nhds
    (show (0:ℝ) < 1/40 by norm_num)))
  obtain ⟨n,hn⟩ := exists_nat_gt (max (2*b) (2*y/c))
  refine ⟨n,?_⟩
  intro L hnL
  have hl : max (2*b) (2*y/c) < (L:ℝ) := hn.trans_le (by exact_mod_cast hnL)
  have h1 := (max_lt_iff.mp hl).1
  have h2 := (div_lt_iff₀ hc).mp (max_lt_iff.mp hl).2
  refine ⟨h1,?_⟩
  have h3 := hy (c*L/2) (by linarith only [h2])
  have h4 : 0 ≤ 2*(L:ℝ)/b-1 := by
    apply sub_nonneg.mpr
    exact (le_div_iff₀ hb).mpr (by linarith)
  have h5 : (2*(L:ℝ)/b-1)^3 ≤ (2*(L:ℝ)/b)^3 :=
    pow_le_pow_left₀ h4 (by linarith) 3
  apply lt_of_le_of_lt _ h3
  change priceLimit b c B L ≤ D*((c*L/2)^3*exp (-(c*L/2)))
  calc
    _ ≤ 20*B*(2*(L:ℝ)/b)^3*exp (-(c*(L/2-b))) :=
      mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left h5 (by positivity)) (by positivity)
    _ = _ := by
      unfold D
      rw [show -(c*((L:ℝ)/2-b)) = c*b + -(c*L/2) by ring, Real.exp_add]
      field_simp
      ring

/- x is κD. The positive lower slope c can be smaller than its
limiting coefficient. All data at a hit must use the same mesh. -/
theorem cofinalHits (b c B : ℝ) (hb : 0 < b) (hc : 0 < c) (hB : 0 ≤ B)
    (K : ℕ → ℕ → ℝ) (R : ℕ → ℝ) (valid : ℕ → ℕ → Prop)
    (hits : ∀ n : ℕ, ∃ L : ℕ, n ≤ L ∧ ∀ m : ℕ, ∃ M : ℕ, m ≤ M ∧ valid L M ∧
      ∃ α e x : ℝ, 0 ≤ R M ∧ R M ≤ B ∧ 0 ≤ α ∧ α ≤ 1 ∧
      c*((L:ℝ)/2-b) ≤ x ∧ α ≤ 5*exp (-x) ∧ e ≤ 1/40 ∧
      K L M ≤ 4*α*(2*(L:ℝ)/b-1)^3*R M+(1-α)*e) :
    ∃ L : ℕ, 2*b < L ∧ ∀ m : ℕ, ∃ M : ℕ, m ≤ M ∧ valid L M ∧ K L M < 1/20 := by
  obtain ⟨n,hn⟩ := largeMultiplier b c B hb hc hB
  obtain ⟨L,hL,h⟩ := hits n
  obtain ⟨hl,hp⟩ := hn L hL
  have hs : 0 ≤ 2*(L:ℝ)/b-1 := by
    apply sub_nonneg.mpr
    exact (le_div_iff₀ hb).mpr (by linarith)
  refine ⟨L,hl,?_⟩
  intro m
  obtain ⟨M,hM,hv,α,e,x,hr,hR,ha,hu,hx,hd,he,hK⟩ := h m
  refine ⟨M,hM,hv,?_⟩
  have hz := referenceBound (K L M) _ (R M) α e x L b c B hK
    rfl hs hr hR ha hu hx hd he
  linarith only [hz,hp]

theorem sixPercent : (1:ℝ)/20 < log (53/50) := by
  rw [Real.lt_log_iff_exp_lt (by norm_num)]
  have h : exp (1/20) ≤ 1/(1-1/20) :=
    Real.exp_bound_div_one_sub_of_interval (by norm_num) (by norm_num)
  linarith

#print axioms screening
#print axioms sameRatio
#print axioms referenceBound
#print axioms largeMultiplier
#print axioms cofinalHits
#print axioms sixPercent

end YMR212
end
