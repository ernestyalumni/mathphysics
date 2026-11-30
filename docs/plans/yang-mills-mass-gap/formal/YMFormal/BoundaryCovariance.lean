import YMFormal.ReplicaSwap

namespace YMFormal
open Real Finset
open scoped BigOperators

/-- Secant bound for the real logarithm, written without dividing by the difference. -/
theorem boundary_log_secant {x y : ℝ} (hx : 0 < x) (hy : 0 < y) (hle : y ≤ x) :
    2*(x-y) ≤ (x+y)*(Real.log x-Real.log y) := by
  let f := fun a : ℝ => Real.log a - 2*(a-y)/(a+y)
  have der (a : ℝ) (ha : 0 < a) :
      HasDerivAt f ((a-y)^2/(a*(a+y)^2)) a := by
    have h := (Real.hasDerivAt_log ha.ne').sub
      ((((hasDerivAt_id a).sub_const y).const_mul 2).div
        ((hasDerivAt_id a).add_const y) (show a+y ≠ 0 by positivity))
    convert h using 1
    · rfl
    · dsimp
      field_simp [ha.ne', (add_pos ha hy).ne']
      ring
  have mono : MonotoneOn f (Set.Ioi 0) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ioi _)
    · exact fun a ha => (der a ha).continuousAt.continuousWithinAt
    · exact fun a ha => (der a (interior_subset ha)).differentiableAt.differentiableWithinAt
    · intro a ha
      have hp : 0 < a := interior_subset ha
      rw [(der a hp).deriv]
      positivity
  have h := mono hy hx hle
  simp only [f, sub_self, mul_zero, zero_div, sub_zero] at h
  have hd : 2*(x-y)/(x+y) ≤ Real.log x - Real.log y := by linarith
  simpa [mul_comm] using (div_le_iff₀ (show 0 < x+y by positivity)).mp hd

/-- Pairwise Jeffreys divergence controls the squared Hellinger discrepancy. -/
theorem boundary_swap_log {x y : ℝ} (hx : 0 < x) (hy : 0 < y) :
    2*(x-y)^2 ≤ (x^2-y^2)*(Real.log x-Real.log y) := by
  have step {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (hle : b ≤ a) :
      2*(a-b)^2 ≤ (a^2-b^2)*(Real.log a-Real.log b) := by
    nlinarith only [mul_le_mul_of_nonneg_left (boundary_log_secant ha hb hle) (sub_nonneg.mpr hle)]
  rcases le_total y x with h|h
  · exact step hx hy h
  · nlinarith only [step hy hx h]

/-- Average one signed log ratio under the original two-replica law. With squared
amplitude mass one the left is exactly twice the purity deficit. -/
theorem endpoint_defect_le_mean_log {ι : Type*} [Fintype ι] (e : ι ≃ ι)
    (he : ∀ i, e (e i) = i) (a : ι → ℝ) (ha : ∀ i, 0 < a i) :
    2*((∑ i, (a i)^2) - ∑ i, a i*a (e i)) ≤
      ∑ i, (a i)^2*(Real.log (a i)-Real.log (a (e i))) := by
  let w := fun i => (a i)^2*(Real.log (a i)-Real.log (a (e i)))
  let z := fun i => (a i)^2-a i*a (e i)
  have each (i : ι) : 2*(z i+z (e i)) ≤ w i+w (e i) := by
    simp only [z,w,he]
    nlinarith only [boundary_swap_log (ha i) (ha (e i))]
  have total := sum_le_sum (s := univ) (fun i _ => each i)
  simp only [mul_add, Finset.sum_add_distrib, ← Finset.mul_sum] at total
  have sw : (∑ i, w (e i)) = ∑ i, w i := Equiv.sum_comp e w
  have sz : (∑ i, z (e i)) = ∑ i, z i := Equiv.sum_comp e z
  rw [sw,sz] at total
  change 2*((∑ i, (a i)^2) - ∑ i, a i*a (e i)) ≤ ∑ i, w i
  have zs : (∑ i, z i) = (∑ i, (a i)^2) - ∑ i, a i*a (e i) := by simp [z, Finset.sum_sub_distrib]
  linarith

/-- The covariance of two boundary forces needs no partition-function ratio once
we can draw two independent bridge interiors from the normalized tilted law. -/
theorem independent_pair_covariance {ι : Type*} [Fintype ι] (p X Y : ι → ℝ)
    (hn : ∑ i, p i = 1) :
    (∑ i, ∑ j, p i*p j*(X i-X j)*(Y i-Y j)) =
      2*((∑ i, p i*X i*Y i)-(∑ i, p i*X i)*(∑ i, p i*Y i)) := by
  have expand (i j : ι) :
      p i*p j*(X i-X j)*(Y i-Y j) =
        p i*X i*Y i*p j - p i*X i*(p j*Y j) -
        p i*Y i*(p j*X j) + p i*(p j*X j*Y j) := by ring
  simp_rw [expand,Finset.sum_add_distrib,Finset.sum_sub_distrib,← Finset.mul_sum,hn,mul_one]
  simp_rw [← Finset.sum_mul,hn,one_mul]
  ring

/-- Differentiating the first force under a finite exponential tilt gives
the connected part. The initial weights already include the tilt at the evaluation point. -/
theorem tilted_boundary_covariance {ι : Type*} [Fintype ι] (p X Y : ι → ℝ) (hn : ∑ i, p i = 1) :
    HasDerivAt (fun t : ℝ => (∑ i, p i*X i*Real.exp (t*Y i)) /
      ∑ i, p i*Real.exp (t*Y i))
      ((∑ i, p i*X i*Y i) - (∑ i, p i*X i)*(∑ i, p i*Y i)) 0 := by
  have term (c y : ℝ) : HasDerivAt (fun t : ℝ => c*Real.exp (t*y)) (c*y) 0 := by
    simpa using (((hasDerivAt_id (0:ℝ)).mul_const y).exp.const_mul c)
  have top := HasDerivAt.fun_sum (u := Finset.univ) (fun i _ => term (p i*X i) (Y i))
  have bot := HasDerivAt.fun_sum (u := Finset.univ) (fun i _ => term (p i) (Y i))
  have hb : (∑ i, p i*Real.exp ((0:ℝ)*Y i)) ≠ 0 := by simp [hn]
  simpa [Pi.div_def,hn] using top.div bot hb

/-- A globally controlled signed boundary-force expectation suffices for the cost seed. -/
theorem wide_seed_from_boundary_force {purity mean : ℝ}
    (bound : 4*(1-purity) ≤ mean) (small : mean ≤ 4*(1-Real.exp (-(1/45:ℝ)))) :
    -Real.log purity ≤ 1/45 := by
  have he : Real.exp (-(1/45:ℝ)) ≤ purity := by linarith
  have hl := Real.log_le_log (Real.exp_pos _) he
  rw [Real.log_exp] at hl
  linarith

end YMFormal
