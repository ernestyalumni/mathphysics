import Matrix

set_option autoImplicit false
set_option maxHeartbeats 1200000

noncomputable section
namespace YMR134
open Real Finset Set Filter
open scoped Topology

/-! Native strip bounds with no condition on the ratio of side lengths.
The period is 2*n. The seed and the spectral margin use length m. -/

open Matrix Unitary
open scoped ComplexOrder

/-- A normalized basis suitable for the native row estimates, including
the sum of all nonleading powers at the full period. -/
def Margin {ι : Type*} [Fintype ι] [DecidableEq ι]
    (K : Kernel ι) (m N : ℕ) (q z : ℝ) : Prop :=
  ∃ (U : unitary (Kernel ι)) (w : ι → ℝ) (o : ι) (L : ℝ),
    0 < L ∧ w o = 1 ∧ (∀ i, 0 ≤ w i ∧ w i ≤ 1) ∧
    ((L⁻¹:ℝ):ℂ) • K = conjStarAlgAut ℂ _ U (diag w) ∧
    (∀ i, i ≠ o → w i ^ m ≤ q) ∧ (∑ i ∈ univ.erase o, w i ^ N) < 9*z^2/16

variable {Z : BoxLog} {m n : ℕ} {d : ℝ}

lemma cost_nn (p : PositiveBoxes Z) (T : Transfers Z) (hm : 0 < m) :
    0 ≤ boxCost (logBox Z) m :=
  ((T.moments p).rules (2*m) (2*m) (2*m) (by positivity) (by positivity)
    (by positivity)).nn m hm

lemma exp_cost {c z : ℝ} (nn : 0 ≤ c) (hc : 17*c ≤ z) (hz : z ≤ 17/18) :
    exp c - 1 ≤ 18/289 * z := by
  have u := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (-c)) (Real.exp_pos c).le
  rw [← Real.exp_add, add_neg_cancel, Real.exp_zero] at u
  have cap : c ≤ 1/18 := by linarith
  have hi : exp c ≤ 18/17 := by
    linarith only [u, mul_le_mul_of_nonneg_left cap (Real.exp_pos c).le]
  linarith only [u,hc,mul_le_mul_of_nonneg_right hi nn]

/-- The native ratio uses the full spatial torus of side 2*n. -/
theorem native_ratio (p : PositiveBoxes Z) (S : Symmetry Z) (T : Transfers Z)
    (hm : 128 ≤ m) (hmn : m ≤ n) (hd : 0 < d) (cap : d ≤ 1/18)
    (seed : boxCost (logBox Z) m ≤ d) :
    Z n (2*n) (2*n) (2*n) ^ 2 / Z (2*n) (2*n) (2*n) (2*n) - 1 ≤
      18/289 * ((17*d) ^ ((n:ℝ)/m)) := by
  have hp : 0 < m := by omega
  have np : 0 < n := by omega
  have e : 1 ≤ (n:ℝ)/m :=
    (one_le_div (by positivity)).2 (by exact_mod_cast hmn)
  have small := rectangle_growth S.logBox (T.moments p) hm hmn (seed.trans cap)
  have bd := small.trans (Real.rpow_le_rpow (mul_nonneg (by norm_num) (cost_nn p T hp))
    (mul_le_mul_of_nonneg_left seed (by norm_num)) (by positivity))
  have ub : (17*d) ^ ((n:ℝ)/m) ≤ 17/18 :=
    (Real.rpow_le_self_of_le_one (by positivity) (by linarith) e).trans (by linarith)
  have a := p n (2*n) (2*n) (2*n) np (by positivity) (by positivity) (by positivity)
  have b := p (2*n) (2*n) (2*n) (2*n) (by positivity) (by positivity) (by positivity)
    (by positivity)
  have step := exp_cost (cost_nn p T np) bd ub
  unfold boxCost cost axis logBox at step
  rw [Real.exp_sub,two_mul,Real.exp_add,Real.exp_log a,Real.exp_log b,← sq] at step
  exact step

section Spectrum
variable {ι : Type*} [Fintype ι] [DecidableEq ι] {w : ι → ℝ} {o : ι} {q : ℝ}

def tail (w : ι → ℝ) (o : ι) (n : ℕ) := ∑ i ∈ univ.erase o, w i ^ n

lemma moment_tail (wo : w o = 1) (n : ℕ) :
    moment w n = 1 + tail w o n := by
  unfold moment tail
  rw [← sum_erase_add _ _ (mem_univ o),wo,one_pow,add_comm]

lemma tail_single (nn : ∀ i, 0 ≤ w i) {i : ι} (hi : i ≠ o) (n : ℕ) :
    w i ^ n ≤ tail w o n :=
  single_le_sum (f:=fun j => w j ^ n) (fun j _ => pow_nonneg (nn j) _)
    (mem_erase.mpr ⟨hi, mem_univ _⟩)

lemma tail_double (nn : ∀ i, 0 ≤ w i) (o : ι) (n : ℕ) :
    tail w o (2*n) ≤ (tail w o n)^2 := by
  rw [sq]
  unfold tail
  rw [Finset.sum_mul]
  refine sum_le_sum fun i hi => ?_
  rw [mul_comm 2 n,pow_mul,sq]
  exact mul_le_mul_of_nonneg_left (tail_single nn (mem_erase.mp hi).1 n) (pow_nonneg (nn i) n)

lemma tail_ratio (wo : w o = 1) (range : ∀ i, 0 ≤ w i ∧ w i ≤ 1) (n : ℕ) :
    tail w o n ≤ moment w n ^ 2 / moment w (2*n) - 1 := by
  have ord : moment w (2*n) ≤ moment w n :=
    sum_le_sum fun i _ => pow_le_pow_of_le_one (range i).1 (range i).2 (by omega)
  have p (k : ℕ) : 0 < moment w k := by
    rw [moment_tail wo]
    exact add_pos_of_pos_of_nonneg zero_lt_one (sum_nonneg fun i _ => pow_nonneg (range i).1 _)
  rw [le_sub_iff_add_le,add_comm,← moment_tail wo,le_div_iff₀ (p _),sq]
  exact mul_le_mul_of_nonneg_left ord (p n).le

lemma margin_from_ratio (wo : w o = 1) (range : ∀ i, 0 ≤ w i ∧ w i ≤ 1)
    (hm : 0 < m) (hn : 0 < n) (hq : 0 < q)
    (ratio : moment w n ^ 2 / moment w (2*n) - 1 < 3 * (q ^ ((n:ℝ)/m))/4) :
    (∀ i, i ≠ o → w i ^ m ≤ q) ∧ tail w o (2*n) < 9*(q ^ ((n:ℝ)/m))^2/16 := by
  have f : ∀ i, 0 ≤ w i := fun i => (range i).1
  have first := (tail_ratio wo range n).trans_lt ratio
  have z : 0 < q ^ ((n:ℝ)/m) := by positivity
  constructor
  · intro i hi
    have vp : 0 < (n:ℝ)/m := by positivity
    apply (Real.rpow_le_rpow_iff (pow_nonneg (f i) m) hq.le vp).1
    rw [← Real.rpow_natCast_mul (f i),show (m:ℝ)*((n:ℝ)/m)=n by field_simp,Real.rpow_natCast]
    exact (tail_single f hi n).trans (by linarith)
  · have t0 : 0 ≤ tail w o n := sum_nonneg fun i _ => pow_nonneg (f i) n
    exact (tail_double f o n).trans_lt
      ((pow_lt_pow_left₀ first t0 (by decide : (2:ℕ) ≠ 0)).trans_eq (by ring))

omit [DecidableEq ι] in
lemma normalized_ratio (w : ι → ℝ) {L : ℝ} (hp : 0 < L) (n : ℕ) :
    moment (fun i => w i / L) n ^ 2 / moment (fun i => w i / L) (2*n) =
    moment w n ^ 2 / moment w (2*n) := by
  simp only [moment,div_pow,← Finset.sum_div]
  rw [show L ^ (2*n) = (L ^ n)^2 by rw [mul_comm 2 n,pow_mul]]
  exact div_div_div_cancel_right₀ (by positivity) _ _

lemma matrix_margin {K : Kernel ι} (p : K.PosSemidef)
    (hm : 0 < m) (hn : 0 < n) (hq : 0 < q)
    (fresh : 0 < ((K^n).trace).re)
    (ratio : ((K^n).trace).re ^ 2 / ((K^(2*n)).trace).re - 1 < 3*(q^((n:ℝ)/m))/4) :
    Margin K m (2*n) q (q^((n:ℝ)/m)) := by
  let v := p.isHermitian.eigenvalues
  have nn : ∀ i, 0 ≤ v i := p.eigenvalues_nonneg
  simp only [psd_trace p,Complex.ofReal_re] at fresh ratio
  have pos : ∃ i, 0 < v i := by
    by_contra! hnz
    have allzero : v = fun _ => 0 := funext fun i => le_antisymm (hnz i) (nn i)
    change 0 < moment v n at fresh
    simp [moment,allzero,zero_pow hn.ne'] at fresh
  obtain ⟨k,hk⟩ := pos
  obtain ⟨o,_,maximal⟩ := univ.exists_max_image v ⟨k,mem_univ k⟩
  have top := hk.trans_le (maximal k (mem_univ k))
  let U := p.isHermitian.eigenvectorUnitary
  have dec : K = conjStarAlgAut ℂ _ U (diag v) := p.isHermitian.spectral_theorem
  let a := fun i => v i / v o
  have ao : a o = 1 := div_self top.ne'
  have rangeA : ∀ i, 0 ≤ a i ∧ a i ≤ 1 :=
    fun i => ⟨div_nonneg (nn i) top.le,(div_le_one top).2 (maximal i (mem_univ i))⟩
  refine ⟨U,a,o,v o,top,ao,rangeA,?_,?_⟩
  · rw [dec,←map_smul]
    congr 1
    ext i j
    by_cases e : i = j
    · subst j
      simp [diag,a,div_eq_inv_mul]
    · simp [diag,e]
  · apply margin_from_ratio ao rangeA hm hn hq
    rw [normalized_ratio v top]
    exact ratio

end Spectrum

/-- For every actual positive transfer approximation on the native
spatial slice, the same finite matrix eventually has the margin and tail.
No restriction to a dyadic subsequence or a selected sector is made. -/
theorem sample_margin (p : PositiveBoxes Z) (S : Symmetry Z) (T : Transfers Z)
    (hm : 128 ≤ m) (hmn : m ≤ n) (hd : 0 < d) (cap : d ≤ 1/18)
    (seed : boxCost (logBox Z) m ≤ d)
    (Q : Samples (axis Z (2*n) (2*n) (2*n))) :
    ∀ᶠ j in atTop, Margin (Q.K j) m (2*n) (17*d) ((17*d)^((n:ℝ)/m)) := by
  have mp : 0 < m := by omega
  have np : 0 < n := by omega
  have a := p n (2*n) (2*n) (2*n) np (by positivity) (by positivity) (by positivity)
  have b := p (2*n) (2*n) (2*n) (2*n) (by positivity) (by positivity) (by positivity)
    (by positivity)
  have sz := native_ratio p S T hm hmn hd cap seed
  have slack : Z n (2*n) (2*n) (2*n) ^ 2 / Z (2*n) (2*n) (2*n) (2*n) - 1 <
      3 * ((17*d)^((n:ℝ)/m)) / 4 := by
    linarith only [sz,show 0 < (17*d)^((n:ℝ)/m) by positivity]
  have close := (((Q.tends n np).pow 2).div (Q.tends (2*n) (by positivity)) b.ne').sub_const 1
  filter_upwards [(Q.tends n np).eventually (lt_mem_nhds a),
    close.eventually (gt_mem_nhds slack)] with j fresh ratio
  exact matrix_margin (Q.psd j) mp np (by positivity) fresh ratio

#print axioms native_ratio
#print axioms sample_margin

end YMR134
end
