import JointMass

/-! A uniform estimate from the square tails on the original torus,
including repeated points and zero lag. The tolerance has no lag factor. -/
set_option autoImplicit false
set_option maxHeartbeats 2600000
noncomputable section
namespace YMR148
open Filter Matrix YM YM.GraphWilson YMR134S YMR134B YMR147
open scoped Topology BigOperators Classical ComplexOrder

variable {s N t n : ℕ} {H : Gauge} {A β : ℝ}

theorem finite_cut (K : MatrixAt s) (e : Entries K) (v : Fin s → ℂ)
    (ha : 0 < A) (ht : t ≤ N) :
    |corr K v N t - corr K (clip A ∘ v) N t| ≤
      corr K v N 0 - corr K (clip A ∘ v) N 0 := by
  let w := clip A ∘ v
  let L := ∑ i, ∑ l, loss A (v i) * joint K N t i l
  let R := ∑ i, ∑ l, loss A (v l) * joint K N t i l
  have p : corr K v N 0 - corr K w N 0 = L := by
    rw [left_sum K e v ht,left_sum K e w ht]
    simp only [L,loss,w,Function.comp_apply,← Finset.sum_sub_distrib,sub_mul]
  have q : corr K v N 0 - corr K w N 0 = R := by
    rw [right_sum K e v ht,right_sum K e w ht]
    simp only [R,loss,w,Function.comp_apply,← Finset.sum_sub_distrib,sub_mul]
  have b : 2 * |corr K v N t - corr K w N t| ≤ L + R := by
    rw [two_sum K e,two_sum K e]
    simp only [L,R,← Finset.sum_sub_distrib,← Finset.sum_add_distrib]
    refine (mul_le_mul_of_nonneg_left (Finset.abs_sum_le_sum_abs _ _) (by norm_num : (0:ℝ) ≤ 2)).trans ?_
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun i _ => ?_
    refine (mul_le_mul_of_nonneg_left (Finset.abs_sum_le_sum_abs _ _) (by norm_num : (0:ℝ) ≤ 2)).trans ?_
    rw [Finset.mul_sum]
    refine Finset.sum_le_sum fun l _ => ?_
    rw [← sub_mul,← add_mul,abs_mul,abs_of_nonneg (joint_nn K e N t i l),
      ← mul_assoc,← Complex.sub_re]
    apply mul_le_mul_of_nonneg_right _ (joint_nn K e N t i l)
    exact (mul_le_mul_of_nonneg_left (Complex.abs_re_le_norm _) (by norm_num : (0:ℝ) ≤ 2)).trans
      (product_loss ha (v i) (v l))
  change |corr K v N t - corr K w N t| ≤ corr K v N 0 - corr K w N 0
  linarith only [p,q,b]

def tail (b : ℝ) (ha : 0 < A) (f : Test H n) : ℝ :=
  atLag b f 0 - atLag b (cap ha f) 0

theorem lag_tends (f : Test H n) (hb : 0 ≤ β) (ht : 1+t+1 ≤ 2*n) :
    Tendsto (fun j => corr (graphSample (transverse n) H β j) (f.values j) (2*n) t)
      atTop (𝓝 (atLag β f t)) := by
  rw [increment_eq hb _ ht]
  exact actual_delay f (by omega) hb ht

theorem haar_cut (f : Test H n) (hb : 0 ≤ β) (ha : 0 < A) (ht : 1+t+1 ≤ 2*n) :
    |atLag β f t - atLag β (cap ha f) t| ≤ tail β ha f := by
  have h : 1+0+1 ≤ 2*n := by omega
  apply le_of_tendsto_of_tendsto
    ((lag_tends f hb ht).sub (lag_tends (cap ha f) hb ht)).abs
    ((lag_tends f hb h).sub (lag_tends (cap ha f) hb h))
  exact Eventually.of_forall fun j => finite_cut _ (graph_entries _ _ _ j) (f.values j)
    ha (show t ≤ 2*n by omega)

#print axioms finite_cut
#print axioms lag_tends
#print axioms haar_cut
end YMR148
end
