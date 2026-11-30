import YMFormal.CollisionSeed

namespace YMFormal

open Filter
open scoped BigOperators Topology

/-- Real spectral weights on complex diagonal entries. -/
theorem finite_complex_cauchy {ι : Type*} (s : Finset ι) (a : ι → ℝ) (z : ι → ℂ) :
    ‖∑ i ∈ s, (a i : ℂ) * z i‖^2 ≤
      (∑ i ∈ s, (a i)^2)*(∑ i ∈ s, ‖z i‖^2) := by
  simp only [Complex.sq_norm, Complex.normSq_apply, ← sq, Complex.re_sum, Complex.im_sum,
    Complex.mul_re, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im, zero_mul, sub_zero,
    add_zero]
  rw [Finset.sum_add_distrib, mul_add]
  exact add_le_add
    (Finset.sum_mul_sq_le_sq_mul_sq s a (fun i => (z i).re))
    (Finset.sum_mul_sq_le_sq_mul_sq s a (fun i => (z i).im))

/-- The error from selecting the distinguished atom is bounded by its odds times variance. -/
theorem thermal_variance_algebra (v f t : ℂ) (u j : ℝ)
    (hf : (((1+u:ℝ):ℂ)*f) = v+t)
    (hs : ‖t‖^2 ≤ u*(j-‖v‖^2)) :
    (1+u)*‖f-v‖^2 ≤ u*(j-(1+u)*‖f‖^2) := by
  have ht : t = (((1 + u : ℝ) : ℂ) * f) - v := by
    rw [hf]
    abel
  subst t
  simp [Complex.sq_norm, Complex.normSq_apply, Complex.mul_re, Complex.mul_im] at hs ⊢
  nlinarith

/-- A reflected doubled slab contains every diagonal term at any legal separation. -/
theorem diagonal_le_double_sum {ι : Type*} [Fintype ι] (w : ι → ι → ℝ)
    (h : ∀ i j, 0 ≤ w i j) : (∑ i, w i i) ≤ ∑ i, ∑ j, w i j := by
  exact Finset.sum_le_sum fun i _ =>
    Finset.single_le_sum (fun j _ => h i j) (Finset.mem_univ i)

/-- Countably many excited levels with arbitrary complex slab entries. The doubled-slab
trace j includes at least the vacuum and all excited diagonal squares. -/
theorem countable_slab_variance (v f : ℂ) (a : ℕ → ℝ) (z : ℕ → ℂ) (j : ℝ)
    (ha : Summable (fun i => (a i)^2)) (hz : Summable (fun i => ‖z i‖^2))
    (hat : Summable (fun i => (a i : ℂ)*z i))
    (hf : ((1+(∑' i, (a i)^2):ℝ):ℂ)*f = v + ∑' i, (a i : ℂ)*z i)
    (hj : ‖v‖^2 + ∑' i, ‖z i‖^2 ≤ j) :
    (1+∑' i, (a i)^2)*‖f-v‖^2 ≤ (∑' i, (a i)^2)*(j-(1+∑' i, (a i)^2)*‖f‖^2) := by
  have left := (hat.hasSum.tendsto_sum_nat.norm.pow 2)
  have right := ha.hasSum.tendsto_sum_nat.mul hz.hasSum.tendsto_sum_nat
  have cs := le_of_tendsto_of_tendsto' left right (fun n => finite_complex_cauchy (Finset.range n) a z)
  apply thermal_variance_algebra v f _ _ j hf
  exact cs.trans (mul_le_mul_of_nonneg_left (by linarith) (tsum_nonneg fun i => sq_nonneg (a i)))

/-- Vanishing full excited trace and a bounded reflected second moment give equality of
the limiting periodic and vacuum functionals for a fixed (possibly unbounded in norm) slab. -/
theorem slab_error_vanishes {ι : Type*} {l : Filter ι} (u : ι → ℝ) (e : ι → ℝ)
    (C : ℝ) (hu : Tendsto u l (𝓝 0)) (he : ∀ᶠ i in l, 0 ≤ e i ∧ e i ^ 2 ≤ u i*C) :
    Tendsto e l (𝓝 0) := by
  have hlim : Tendsto (fun i => u i*C) l (𝓝 0) := by simpa using hu.mul_const C
  have hsq : Tendsto (fun i => e i^2) l (𝓝 0) := by
    exact squeeze_zero' (Eventually.of_forall fun i => sq_nonneg (e i)) (he.mono fun _ h => h.2) hlim
  have hroot := Real.continuous_sqrt.continuousAt.tendsto.comp hsq
  have heq : (fun i => Real.sqrt (e i^2)) =ᶠ[l] e :=
    he.mono fun i h => Real.sqrt_sq h.1
  exact (by simpa using hroot.congr' heq : Tendsto e l (𝓝 0))


/-- An explicit finite transfer with nonnegative heat eigenvalues, leading value one, and
an arbitrary complex matrix D. The normalized periodic first moment and its reflected
second moment use the same length 2(d+h). The second gap r may be any integer in [0,2h]. -/
theorem finite_thermal_slab {n : ℕ} (w : Fin (n+1) → ℝ) (hw : ∀ i, 0 ≤ w i) (hw0 : w 0 = 1)
    (D : Fin (n+1) → Fin (n+1) → ℂ) (d h r : ℕ) (hr : r ≤ 2*h) :
    let u := ∑ i : Fin n, w i.succ^(2*(d+h))
    let Z := 1+u
    let F := (∑ i, (w i^(d+2*h) : ℝ) • D i i) / (Z:ℂ)
    let J := ∑ i, ∑ k, w i^r*w k^(2*h-r)*‖D i k‖^2
    Z*‖F-D 0 0‖^2 ≤ u*(J-Z*‖F‖^2) := by
  let a (i : Fin n) := w i.succ^(d+h)
  let z (i : Fin n) := (w i.succ^h : ℝ) • D i.succ i.succ
  let Z := 1 + ∑ i, (a i)^2
  let F := (∑ i, (w i^(d+2*h) : ℝ) • D i i) / (Z:ℂ)
  let J := ∑ i, ∑ k, w i^r*w k^(2*h-r)*‖D i k‖^2
  have hu : (∑ i : Fin n, w i.succ^(2*(d+h))) = ∑ i, (a i)^2 := by
    apply Finset.sum_congr rfl
    intro i _
    dsimp [a]
    rw [← pow_mul, Nat.mul_comm]
  have hZ : 0 < Z := by dsimp [Z]; positivity
  have ht : ((Z:ℝ):ℂ)*F = D 0 0 + ∑ i, (a i:ℂ)*z i := by
    dsimp [F]
    have cancel (x : ℂ) : (Z:ℂ)*(x/(Z:ℂ)) = x := by
      field_simp [show (Z:ℂ) ≠ 0 by exact_mod_cast hZ.ne']
    rw [cancel, Fin.sum_univ_succ, hw0, one_pow, Complex.ofReal_one, one_mul]
    congr 1
    apply Finset.sum_congr rfl
    intro i _
    dsimp [a,z]
    rw [show d+2*h = (d+h)+h by omega, pow_add]
    simp [mul_assoc]
  have hdiag := diagonal_le_double_sum (fun i k => w i^r*w k^(2*h-r)*‖D i k‖^2)
    (fun i k => by positivity [hw i, hw k])
  have hz : ‖D 0 0‖^2 + ∑ i, ‖z i‖^2 ≤ J := by
    convert hdiag using 1
    rw [Fin.sum_univ_succ, hw0]
    simp only [one_pow, one_mul]
    congr 1
    apply Finset.sum_congr rfl
    intro i _
    dsimp [z]
    rw [norm_mul, Complex.norm_real, Real.norm_eq_abs, abs_of_nonneg (pow_nonneg (hw _) _),
        mul_pow, ← pow_mul, ← pow_add, (show r+(2*h-r)=2*h by omega), Nat.mul_comm h 2]
  have hs := finite_complex_cauchy Finset.univ a z
  have T := thermal_variance_algebra (D 0 0) F _ _ J ht
    (hs.trans (mul_le_mul_of_nonneg_left (by linarith) (Finset.sum_nonneg fun i _ => sq_nonneg (a i))))
  dsimp only
  rw [hu]
  exact T


/-- A widened physical seed controls the complete thermal weight on the doubled
hypercube at every dyadic size, uniformly in the transfer family. -/
theorem full_period_excited_bound (F : (Fin 4 → ℕ) → ℝ)
    (lam : (Fin 4 → ℕ) → Fin 4 → ℕ → ℝ)
    (hspec : ∀ x i, (∀ j, 0 < x j) → Spectrum (lam x i))
    (trace_id : ∀ x i, (∀ j, 0 < x j) → ∀ t, 0 < t →
      F (Function.update x i t) = Real.log (partition (lam x i) t))
    {n : ℕ} (hn : 1 ≤ n) (seed : ∀ i, shortCost F n i ≤ 1/45) (k : ℕ) (i : Fin 4) :
    let m := 2^k*n
    excited (lam (shortBox m i) i) (2*m) ≤ ((44/45:ℝ)^(2^k)/22)^2 := by
  let A (l : ℕ) : ℝ := (44/45:ℝ)^(2^l)/44
  have a0 : A 0 = 1/45 := by norm_num [A]
  have apos (l : ℕ) : 0 ≤ A l := by dsimp [A]; positivity
  have astep (l : ℕ) : A (l+1) = 44*(A l)^2 := by
    dsimp [A]
    rw [pow_succ 2 l, pow_mul]
    ring
  have small (l : ℕ) : A l ≤ 1/45 := by
    induction l with
    | zero => rw [a0]
    | succ l ih =>
      rw [astep]
      nlinarith [mul_nonneg (apos l) (show 0 ≤ 1/45-A l by linarith)]
  have pair (x : Fin 4 → ℕ) (d : Fin 4) (hx : ∀ j, 0 < x j) :=
    trace_cost_pair F x d (lam x d) (hx d) (trace_id x d hx)
  have all (l : ℕ) : ∀ d, shortCost F (2^l*n) d ≤ A l := by
    induction l with
    | zero => simpa [a0] using seed
    | succ l ih =>
      intro d
      rw [show 2^(l+1)*n = 2*(2^l*n) by ring, astep]
      apply wide_box_short_recurrence F (by change 0 < 2^l*n; positivity) _ _ _ (small l) ih d
      · intro j x hx
        rw [(pair x j hx).1]
        exact doubling_cost_nonneg (hspec _ _ hx) (hx j)
      · intro j x hx hs
        rw [(pair x j hx).1] at hs ⊢
        rw [(pair x j hx).2]
        exact doubling_cost_sharp (hspec _ _ hx) (hx j) hs
      · intro j x hx hs
        rw [(pair x j hx).1] at hs ⊢
        rw [(pair x j hx).2]
        exact doubling_cost_three_sixteenths (hspec _ _ hx) (hx j) hs
  let m := 2^k*n
  let x := shortBox m i
  have hm : 0 < m := by dsimp [m]; positivity
  have hx : ∀ j, 0 < x j := fun j => by dsimp [x,shortBox]; split_ifs <;> omega
  have side : x i = m := by simp [x,shortBox]
  have H := hspec x i hx
  have eqc : shortCost F m i = -Real.log (purity (lam x i) m) := by
    change sideCost F i x = _
    rw [(pair x i hx).1,side,doublingCost_eq H hm]
  have uc := (purity_bounds H hm).2.2.1
  have hc : excited (lam x i) m ≤ Real.exp (A k) - 1 := by
    have cp : Real.exp (shortCost F m i) = 1 / purity (lam x i) m := by
      rw [eqc,Real.exp_neg,Real.exp_log (purity_pos H hm),one_div]
    rw [← cp] at uc
    exact uc.trans (sub_le_sub_right (Real.exp_le_exp.mpr (all k i)) 1)
  have taper := exp_sub_one_le_ninth (apos k) ((small k).trans (by norm_num))
  have h2 : excited (lam x i) m ≤ (44/45:ℝ)^(2^k)/22 := by
    have e : (44/45:ℝ)^(2^k)/22 = 2*A k := by dsimp [A]; ring
    rw [e]
    nlinarith [apos k]
  exact (purity_bounds H hm).2.2.2.2.trans
    (pow_le_pow_left₀ (tsum_nonneg fun j => (ratio_mem_unit H m j).1) h2 2)


/-- Fixed-volume row convergence followed by convergence along the volume sequence. A
sufficiently fine inner index may depend on the outer volume. -/
theorem ordered_rows_tendsto {X : Type*} [PseudoMetricSpace X]
    (P : ℕ × ℕ → X) (m : ℕ → X) (v : X)
    (rows : ∀ᶠ k in atTop, Tendsto (fun n => P (k,n)) atTop (𝓝 (m k)))
    (outer : Tendsto m atTop (𝓝 v)) :
    Tendsto P ((atTop : Filter ℕ).curry atTop) (𝓝 v) := by
  apply Metric.tendsto_nhds.mpr
  intro ε he
  rw [Filter.eventually_curry_iff]
  filter_upwards [rows, Metric.tendsto_nhds.mp outer (ε/2) (by positivity)] with k hk hm
  filter_upwards [Metric.tendsto_nhds.mp hk (ε/2) (by positivity)] with n hn
  exact (dist_triangle (P (k,n)) (m k) v).trans_lt (by linarith)

/-- Only periodic first and reflected second moments need limits. A separate vacuum limit
at each fixed physical volume is not an input. -/
theorem ordered_vacuum_from_periodic
    (P V : ℕ × ℕ → ℂ) (J u : ℕ × ℕ → ℝ) (rows : ℕ → ℂ) (qrows : ℕ → ℝ) (v : ℂ) (j : ℝ)
    (hP : ∀ᶠ k in atTop, Tendsto (fun n => P (k,n)) atTop (𝓝 (rows k)))
    (hJ : ∀ᶠ k in atTop, Tendsto (fun n => J (k,n)) atTop (𝓝 (qrows k)))
    (pouter : Tendsto rows atTop (𝓝 v)) (jouter : Tendsto qrows atTop (𝓝 j))
    (hu : Tendsto u ((atTop : Filter ℕ).curry atTop) (𝓝 0))
    (error : ∀ᶠ k in atTop, ∀ᶠ n in atTop, ‖V (k,n)-P (k,n)‖^2 ≤ u (k,n)*J (k,n)) :
    Tendsto V ((atTop : Filter ℕ).curry atTop) (𝓝 v) := by
  let f := (atTop : Filter ℕ).curry (atTop : Filter ℕ)
  have p := ordered_rows_tendsto P rows v hP pouter
  have h := ordered_rows_tendsto J qrows j hJ jouter
  have bound : Tendsto (fun i => u i * J i) f (𝓝 0) := by simpa [f] using hu.mul h
  have e : ∀ᶠ i in f, ‖V i-P i‖^2 ≤ u i * J i := Filter.eventually_curry_iff.mpr error
  have sq0 := squeeze_zero' (Eventually.of_forall fun i => sq_nonneg ‖V i-P i‖) e bound
  have norm0 : Tendsto (fun i => ‖V i-P i‖) f (𝓝 0) := by
    simpa [Function.comp_def, Real.sqrt_sq (norm_nonneg _)] using Real.continuous_sqrt.continuousAt.tendsto.comp sq0
  have z : Tendsto (fun i => V i - P i) f (𝓝 0) := tendsto_zero_iff_norm_tendsto_zero.mpr norm0
  simpa [f] using z.add p

end YMFormal
