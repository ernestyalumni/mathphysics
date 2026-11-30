import Mathlib

namespace YMFormal
open Filter Finset
open scoped BigOperators Topology

/-- A nonnegative influence budget pays for every loss of covariance as one
iterates the random-scan heat-bath conditional expectation. -/
theorem covariance_budget (c v : ℕ → ℝ) (hv : ∀ k, 0 ≤ v k)
    (step : ∀ k, |c k - c (k+1)| ≤ v k - v (k+1))
    (limit : Tendsto c atTop (𝓝 0)) : |c 0| ≤ v 0 := by
  have rough (k : ℕ) : |c 0-c k| ≤ v 0-v k := by
    induction k with
    | zero => simp
    | succ k ih =>
      calc
        _ = |(c 0-c k) + (c k-c (k+1))| := by congr 1; ring
        _ ≤ _ := abs_add_le _ _
        _ ≤ _ := by linarith [step k]
  have lim : Tendsto (fun k => |c 0-c k|) atTop (𝓝 |c 0|) := by
    simpa using ((tendsto_const_nhds (x := c 0)).sub limit).abs
  exact le_of_tendsto lim (Eventually.of_forall (fun k => (rough k).trans (by linarith [hv k])))

/-- A nonuniform nonnegative supersolution on links is enough; the influences need
not be translation invariant or symmetric. The oscillator updates act on columns. -/
theorem influence_step {ι : Type*} [Fintype ι] (m : ℝ) (hm : 1 ≤ m)
    (C : ι → ι → ℝ) (x y d p : ι → ℝ) (hx : ∀ i, 0 ≤ x i) (hp : ∀ i, 0 ≤ p i)
    (super : ∀ i, d i + ∑ j, C i j*p j ≤ p i)
    (update : ∀ j, m*y j ≤ (m-1)*x j + ∑ i, x i*C i j) :
    (∑ i, x i*d i)/m ≤ (∑ i, x i*p i) - ∑ i, y i*p i := by
  have total := Finset.sum_le_sum (s := Finset.univ)
    (fun j _ => mul_le_mul_of_nonneg_right (update j) (hp j))
  have price := Finset.sum_le_sum (s := Finset.univ)
    (fun i _ => mul_le_mul_of_nonneg_left (super i) (hx i))
  have cross : (∑ j, (∑ i, x i*C i j)*p j) = ∑ i, x i*(∑ j, C i j*p j) := by
    simp_rw [Finset.sum_mul, Finset.mul_sum, mul_assoc]
    rw [Finset.sum_comm]
  simp only [add_mul,Finset.sum_add_distrib,mul_assoc,←Finset.mul_sum] at total
  simp only [mul_add,Finset.sum_add_distrib] at price
  rw [cross] at total
  apply (div_le_iff₀ (show 0 < m by linarith)).mpr
  nlinarith

/-- A graph-distance exponential is a supersolution for any nonnegative influence
matrix with row sums bounded by alpha, provided one update crosses at most one layer. -/
theorem influence_distance_super {ι : Type*} [Fintype ι] (C : ι → ι → ℝ) (dist : ι → ℕ)
    (d : ι → ℝ) (α M : ℝ) (hα : 0 < α) (hα1 : α < 1) (hM : 0 ≤ M)
    (nonneg : ∀ i j, 0 ≤ C i j) (rows : ∀ i, ∑ j, C i j ≤ α)
    (reach : ∀ i j, C i j ≠ 0 → dist i ≤ dist j + 1)
    (small : ∀ i, d i ≤ M) (away : ∀ i, dist i ≠ 0 → d i = 0) (i : ι) :
    let p := fun j => M*α^(dist j)/(1-α)
    d i + ∑ j, C i j*p j ≤ p i := by
  dsimp only
  have hden : 0 < 1-α := by linarith
  have all (m : ℕ) (h : ∀ j, C i j ≠ 0 → m ≤ dist j) :
      (∑ j, C i j*(M*α^(dist j)/(1-α))) ≤ α*(M*α^m/(1-α)) := by
    calc
      _ ≤ ∑ j, C i j*(M*α^m/(1-α)) := by
        apply Finset.sum_le_sum
        intro j _
        by_cases hz : C i j = 0
        · simp [hz]
        apply mul_le_mul_of_nonneg_left _ (nonneg i j)
        apply div_le_div_of_nonneg_right _ hden.le
        exact mul_le_mul_of_nonneg_left (pow_le_pow_of_le_one hα.le hα1.le (h j hz)) hM
      _ = (∑ j, C i j)*(M*α^m/(1-α)) := (Finset.sum_mul ..).symm
      _ ≤ _ := mul_le_mul_of_nonneg_right (rows i) (by positivity)
  cases h : dist i with
  | zero =>
      have t := all 0 (fun _ _ => Nat.zero_le _)
      simp only [pow_zero,mul_one] at t ⊢
      have eq : M+α*(M/(1-α))=M/(1-α) := by field_simp; ring
      linarith [small i]
  | succ k =>
      have hi : dist i ≠ 0 := by omega
      rw [away i hi,zero_add]
      have t := all k (fun j hc => by have := reach i j hc; omega)
      exact t.trans_eq (by rw [pow_succ]; ring)

/-- Conservative exact rational target for a rectangular purity. -/
theorem influence_purity_seed {P : ℝ} (deficit : 1-P ≤ 1/46) : -Real.log P ≤ 1/45 := by
  have h : (45:ℝ)/46 ≤ P := by linarith
  have compare := Real.log_le_log (by norm_num : 0 < (45:ℝ)/46) h
  have hlog := Real.log_le_sub_one_of_pos (by norm_num : 0 < (46:ℝ)/45)
  have rev : Real.log ((45:ℝ)/46) = -Real.log ((46:ℝ)/45) := by
    rw [← Real.log_inv]; congr 1; norm_num
  linarith


/-- A sufficient heat-bath estimate with explicit coordinate oscillations and a
coordinatewise supersolution. Only convergence of the original covariance is needed. -/
theorem influence_covariance {ι : Type*} [Fintype ι] (m : ℝ) (hm : 1 ≤ m)
    (C : ι → ι → ℝ) (osc : ℕ → ι → ℝ) (d p : ι → ℝ) (c : ℕ → ℝ)
    (ho : ∀ k i, 0 ≤ osc k i) (hp : ∀ i, 0 ≤ p i)
    (super : ∀ i, d i + ∑ j, C i j*p j ≤ p i)
    (update : ∀ k j, m*osc (k+1) j ≤ (m-1)*osc k j + ∑ i, osc k i*C i j)
    (loss : ∀ k, |c k-c (k+1)| ≤ (∑ i, osc k i*d i)/(4*m))
    (limit : Tendsto c atTop (𝓝 0)) : |c 0| ≤ (∑ i, osc 0 i*p i)/4 := by
  apply covariance_budget c (fun k => (∑ i, osc k i*p i)/4) _ _ limit
  · intro k
    exact div_nonneg (Finset.sum_nonneg fun i _ => mul_nonneg (ho k i) (hp i)) (by norm_num)
  · intro k
    have bound := influence_step m hm C (osc k) (osc (k+1)) d p (ho k) hp super (update k)
    have fourth : (∑ i, osc k i*d i)/(4*m)=((∑ i, osc k i*d i)/m)/4 := by ring
    have pay := loss k
    rw [fourth] at pay
    linarith

/-- For fixed small bare beta the actual transverse area grows cubically in b.
Geometric decay of the comparison still gives a finite sufficient width. -/
theorem influence_cubic_tail (α A : ℝ) (hα : 0 < α) (h1 : α < 1) :
    Tendsto (fun b : ℕ => A*(b:ℝ)^3*α^(b-2)) atTop (𝓝 0) := by
  have core := tendsto_pow_const_mul_const_pow_of_lt_one 3 hα.le h1
  have base : Tendsto (fun b : ℕ => (A/α^2)*((b:ℝ)^3*α^b)) atTop (𝓝 0) := by
    simpa using core.const_mul (A/α^2)
  apply base.congr'
  filter_upwards [eventually_ge_atTop 2] with b hb
  rw [show α^b = α^(b-2)*α^2 by rw [← pow_add]; congr 1; omega]
  field_simp


/-- Connected boundary forces on a strip. The coordinate oscillation and
random-scan hypotheses are displayed explicitly so they can be audited separately. -/
theorem influence_strip_covariance {ι : Type*} [Fintype ι]
    (m E β : ℝ) (hm : 1 ≤ m) (hβ : 0 < β) (small : 18*β < 1)
    (b : ℕ) (C : ι → ι → ℝ) (dist : ι → ℕ) (osc : ℕ → ι → ℝ) (d : ι → ℝ) (c : ℕ → ℝ)
    (nonneg : ∀ i j, 0 ≤ C i j) (rows : ∀ i, ∑ j, C i j ≤ 18*β)
    (reach : ∀ i j, C i j ≠ 0 → dist i ≤ dist j+1)
    (right : ∀ i, d i ≤ 24*β) (away : ∀ i, dist i ≠ 0 → d i=0)
    (left : (∑ i, osc 0 i) ≤ 12*β*E) (remote : ∀ i, osc 0 i ≠ 0 → b-2 ≤ dist i)
    (ho : ∀ k i, 0 ≤ osc k i)
    (update : ∀ k j, m*osc (k+1) j ≤ (m-1)*osc k j + ∑ i, osc k i*C i j)
    (loss : ∀ k, |c k-c (k+1)| ≤ (∑ i, osc k i*d i)/(4*m))
    (limit : Tendsto c atTop (𝓝 0)) :
    |c 0| ≤ 72*E*β^2*(18*β)^(b-2)/(1-18*β) := by
  let α := 18*β
  let K := 24*β
  let p := fun i => K*α^(dist i)/(1-α)
  have ha : 0 < α := by dsimp [α]; positivity
  have hd : 0 < 1-α := by dsimp [α]; linarith
  have hk : 0 ≤ K := by dsimp [K]; positivity
  have nn (i) : 0 ≤ p i := div_nonneg (mul_nonneg hk (pow_nonneg ha.le _)) hd.le
  have sup := influence_distance_super C dist d α K ha small hk nonneg rows reach right away
  have cov := influence_covariance m hm C osc d p c ho nn sup update loss limit
  let A := K*α^(b-2)/(1-α)
  have aa : 0 ≤ A := div_nonneg (mul_nonneg hk (pow_nonneg ha.le _)) hd.le
  have bound : (∑ i, osc 0 i*p i) ≤ (∑ i, osc 0 i)*A := by
    rw [Finset.sum_mul]; apply Finset.sum_le_sum; intro i _
    by_cases z : osc 0 i = 0
    · simp [z]
    apply mul_le_mul_of_nonneg_left _ (ho 0 i)
    exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left
      (pow_le_pow_of_le_one ha.le small.le (remote i z)) hk) hd.le
  have total := bound.trans (mul_le_mul_of_nonneg_right left aa)
  calc
    _ ≤ _ := cov
    _ ≤ (12*β*E*A)/4 := div_le_div_of_nonneg_right total (by norm_num)
    _ = _ := by dsimp [A,K,α]; ring

end YMFormal
