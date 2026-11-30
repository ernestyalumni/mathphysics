import YMFormal.SlabComparison

namespace YMFormal
open Finset Filter
open scoped BigOperators Topology

/-- Even at an intermediate regulator the complete half-period impurity
controls every nonleading eigenvalue and the whole full-period weight.
The slack factor three allows the original scalar traces to be approximated. -/
theorem quadrature_ratio_thermal {lam : ℕ → ℝ} (h : Spectrum lam) {n k : ℕ} (hn : 0 < n)
    (margin : 1 / purity lam (2^k*n) - 1 ≤ 3*((44/45:ℝ)^(2^k)/44)) :
    (∀ j, (lam (j+1)/lam 0)^n ≤ 44/45) ∧
      excited lam (2*(2^k*n)) ≤ (3*((44/45:ℝ)^(2^k)/44))^2 := by
  let m := 2^k*n
  have hm : 0 < m := by dsimp [m]; positivity
  have small : excited lam m ≤ 3*((44/45:ℝ)^(2^k)/44) :=
    (purity_bounds h hm).2.2.1.trans margin
  have nonneg : 0 ≤ excited lam m := tsum_nonneg fun j => (ratio_mem_unit h m j).1
  constructor
  · intro j
    have lower := (summable_ratio h hm).le_tsum j (fun i _ => (ratio_mem_unit h m i).1)
    have a : 0 ≤ lam (j+1)/lam 0 := div_nonneg (h.nonneg _) h.top_pos.le
    have cap : (lam (j+1)/lam 0)^m ≤ (44/45:ℝ)^(2^k) := by
      change (lam (j+1)/lam 0)^m ≤ excited lam m at lower
      linarith [small, pow_nonneg (by norm_num : (0:ℝ)≤44/45) (2^k)]
    apply (pow_le_pow_iff_left₀ (pow_nonneg a n) (by norm_num : (0:ℝ)≤44/45) (pow_ne_zero k two_ne_zero)).mp
    rwa [←pow_mul,Nat.mul_comm]
  · exact (purity_bounds h hm).2.2.2.2.trans (pow_le_pow_left₀ nonneg small 2)

theorem half_period_quad_margin {ι : Type*} (F : Filter ι) (cost : ι → ℝ)
    (c : ℝ) (k : ℕ) (lim : Tendsto cost F (𝓝 c))
    (cap : c ≤ 2*((44/45:ℝ)^(2^k)/44)) :
    ∀ᶠ i in F, cost i ≤ 3*((44/45:ℝ)^(2^k)/44) := by
  have pos : 0 < (44/45:ℝ)^(2^k)/44 := by positivity
  exact (lim.eventually (gt_mem_nhds (show c < 3*((44/45:ℝ)^(2^k)/44) by linarith))).mono fun _ h => h.le

/-- In a diagonal heat basis an arbitrary complex combination of source
columns has the same ground component at zero and positive time. -/
theorem finite_column_centered {d : ℕ} (c : Fin (d+1) → ℂ) (w : Fin (d+1) → ℝ)
    (t : ℕ) (h0 : w 0 = 1) (q : ℝ)
    (gate : ∀ i : Fin d, w i.succ ^ t ≤ q)
    (nn : ∀ i : Fin d, 0 ≤ w i.succ ^ t) :
    (∑ i, w i^(2*t)*‖c i‖^2) - ‖c 0‖^2 ≤
      q^2*((∑ i, ‖c i‖^2)-‖c 0‖^2) := by
  rw [Fin.sum_univ_succ,Fin.sum_univ_succ (fun i => ‖c i‖^2),h0,one_pow,one_mul]
  simp only [add_sub_cancel_left,Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i _
  apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
  rw [Nat.mul_comm,pow_mul]
  exact pow_le_pow_left₀ (nn i) (gate i) 2

/-- The finer mesh/volume filter can use a different finite quadrature in
every regulator. The finite vacuum may vary freely. Only scalar moments pass
to the limit. The three error bounds include reflected controls from R24. -/
theorem periodic_centered_from_controls {ι : Type*} {F : Filter ι} [F.NeBot]
    (p b : ι → ℂ) (h0 hs v0 vs : ι → ℝ) (u j : ι → ℝ) (B : ℂ) (H0 Hs J q : ℝ)
    (mean : Tendsto p F (𝓝 B)) (zero : Tendsto h0 F (𝓝 H0)) (shift : Tendsto hs F (𝓝 Hs))
    (thermal : Tendsto u F (𝓝 0)) (control : Tendsto j F (𝓝 J))
    (errors : ∀ᶠ i in F, ‖b i-p i‖^2 ≤ u i*j i ∧
      |v0 i-h0 i|^2 ≤ u i*j i ∧ |vs i-hs i|^2 ≤ u i*j i)
    (gap : ∀ᶠ i in F, vs i-‖b i‖^2 ≤ q^2*(v0 i-‖b i‖^2)) :
    Hs-‖B‖^2 ≤ q^2*(H0-‖B‖^2) := by
  have lim : Tendsto (fun i => u i*j i) F (𝓝 0) := by simpa using thermal.mul control
  have clos (z : ι → ℝ) (nn : ∀ i, 0 ≤ z i) (e : ∀ᶠ i in F, (z i)^2 ≤ u i*j i) :
      Tendsto z F (𝓝 0) := by
    have sq := squeeze_zero' (Eventually.of_forall fun i => sq_nonneg (z i)) e lim
    simpa only [Function.comp_def,Real.sqrt_sq (nn _),Real.sqrt_zero] using
      Real.continuous_sqrt.continuousAt.tendsto.comp sq
  have bm := clos (fun i => ‖b i-p i‖) (fun _ => norm_nonneg _) (errors.mono fun _ e => e.1)
  have hb : Tendsto b F (𝓝 B) := by
    have ee := tendsto_zero_iff_norm_tendsto_zero.mpr bm
    simpa using ee.add mean
  have move (v h : ι → ℝ) (y : ℝ) (limh : Tendsto h F (𝓝 y))
      (err : ∀ᶠ i in F, |v i-h i|^2 ≤ u i*j i) : Tendsto v F (𝓝 y) := by
    have cl := clos (fun i => |v i-h i|) (fun _ => abs_nonneg _) err
    have ee : Tendsto (fun i => v i-h i) F (𝓝 0) := tendsto_zero_iff_norm_tendsto_zero.mpr cl
    simpa using ee.add limh
  have vzero := move v0 h0 H0 zero (errors.mono fun _ e => e.2.1)
  have vshift := move vs hs Hs shift (errors.mono fun _ e => e.2.2)
  exact le_of_tendsto_of_tendsto (vshift.sub (hb.norm.pow 2))
    (tendsto_const_nhds.mul (vzero.sub (hb.norm.pow 2))) gap


/-- Quadrature is taken at fixed regulator. Its threshold may depend on the
regulator, which can itself be on an iterated mesh-then-volume filter. -/
theorem nested_quadrature_limit {ι X : Type*} [PseudoMetricSpace X]
    (F : Filter ι) (v : ι → ℕ → X) (p : ι → X) (x : X)
    (row : ∀ᶠ i in F, Tendsto (v i) atTop (𝓝 (p i))) (outer : Tendsto p F (𝓝 x)) :
    Tendsto (fun z : ι × ℕ => v z.1 z.2) (F.curry atTop) (𝓝 x) := by
  apply Metric.tendsto_nhds.mpr
  intro ε he
  rw [Filter.eventually_curry_iff]
  filter_upwards [row,Metric.tendsto_nhds.mp outer (ε/2) (by positivity)] with i h hi
  filter_upwards [Metric.tendsto_nhds.mp h (ε/2) (by positivity)] with k hk
  exact (dist_triangle (v i k) (p i) x).trans_lt (by linarith)

/-- The individual finite-matrix thermal weights need no fixed-regulator
limit, provided the bound controlling their eventual tail vanishes outside. -/
theorem nested_thermal_zero {ι : Type*} (F : Filter ι) (u : ι → ℕ → ℝ) (e : ι → ℝ)
    (outer : Tendsto e F (𝓝 0)) (small : ∀ᶠ i in F, ∀ᶠ k in atTop, 0 ≤ u i k ∧ u i k ≤ e i) :
    Tendsto (fun z : ι × ℕ => u z.1 z.2) (F.curry atTop) (𝓝 0) := by
  have ge : ∀ᶠ z : ι × ℕ in F.curry atTop, 0 ≤ u z.1 z.2 :=
    Filter.eventually_curry_iff.mpr (small.mono fun _ h => h.mono fun _ z => z.1)
  have le : ∀ᶠ z : ι × ℕ in F.curry atTop, u z.1 z.2 ≤ e z.1 :=
    Filter.eventually_curry_iff.mpr (small.mono fun _ h => h.mono fun _ z => z.2)
  exact squeeze_zero' ge le (nested_quadrature_limit F (fun i _ => e i) e 0
    (Eventually.of_forall fun _ => tendsto_const_nhds) outer)


/-- C44 on the actual rectangular log partitions bounds the half-period
trace ratio itself. This scalar bound can be transferred to quadrature before
making any claims about convergence of finite-dimensional vacuum vectors. -/
theorem seed_half_impurity (F : (Fin 4 → ℕ) → ℝ)
    (lam : (Fin 4 → ℕ) → Fin 4 → ℕ → ℝ)
    (hspec : ∀ x i, (∀ j, 0 < x j) → Spectrum (lam x i))
    (trace_id : ∀ x i, (∀ j, 0 < x j) → ∀ t, 0 < t →
      F (Function.update x i t) = Real.log (partition (lam x i) t))
    {n : ℕ} (hn : 1 ≤ n) (seed : ∀ i, shortCost F n i ≤ 1/45) (k : ℕ) (i : Fin 4) :
    Real.exp (shortCost F (2^k*n) i) - 1 ≤ 2*((44/45:ℝ)^(2^k)/44) := by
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
  have expcost := sub_le_sub_right (Real.exp_le_exp.mpr (all k i)) 1
  have taper := exp_sub_one_le_ninth (apos k) ((small k).trans (by norm_num))
  change Real.exp (shortCost F (2^k*n) i) - 1 ≤ 2*A k
  linarith [apos k]

end YMFormal
