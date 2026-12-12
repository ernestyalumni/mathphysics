import EveryWord

/-! Arbitrarily late windows suffice under positivity and log convexity.
The real analysis lemmas persistent and every_ratio are copied verbatim
from YM-R106 PhaseSupport lines 23 through 89. Only the namespace and
the surrounding imports change. No phase or Wightman object is imported. -/
set_option autoImplicit false
set_option maxHeartbeats 2400000
noncomputable section
namespace YMR139
open Function Set Filter MeasureTheory Measure YM YMR134S
open scoped Topology

theorem persistent {a : ℕ → ℝ} (convex : ∀ n, a (n+1)^2 ≤ a n*a (n+2))
    (n : ℕ) (r : ℝ) (hr : 0<r) (ha : 0<a n) (h : r*a n ≤ a (n+1)) :
    ∀ k, r^k*a n ≤ a (n+k) := by
  have step (k : ℕ) : 0<a (n+k) ∧ r*a (n+k) ≤ a (n+k+1) := by
    induction k with
    | zero => simpa using And.intro ha h
    | succ k ih =>
      have p : 0<a (n+k+1) := (mul_pos hr ih.1).trans_le ih.2
      refine ⟨p,(le_of_mul_le_mul_left ?_ ih.1)⟩
      calc
        a (n+k)*(r*a (n+k+1)) = (r*a (n+k))*a (n+k+1) := by ring
        _ ≤ a (n+k+1)*a (n+k+1) := mul_le_mul_of_nonneg_right ih.2 p.le
        _ ≤ _ := by simpa only [sq,Nat.add_assoc] using convex (n+k)
  intro k
  induction k with
  | zero => simp
  | succ k ih =>
    calc
      r^(k+1)*a n = r*(r^k*a n) := by ring
      _ ≤ r*a (n+k) := mul_le_mul_of_nonneg_left ih hr.le
      _ ≤ a (n+k+1) := (step k).2

/-- An exponential bound on the undecorated integral forces every finite
log-convex forward ratio below that rate, in every character. -/
theorem every_ratio {I : Type*} [TopologicalSpace I] [MeasurableSpace I] [BorelSpace I]
    (μ : Measure I) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (D : ℕ → I → ℝ) (cont : ∀ n, Continuous (D n)) (integrable : ∀ n, Integrable (D n) μ)
    (nonneg : ∀ n i, 0≤D n i)
    (convex : ∀ n i, D (n+1) i^2 ≤ D n i*D (n+2) i)
    (q K : ℝ) (hq : 0≤q) (mean : ∀ n, (∫ i,D n i ∂μ) ≤ K*q^n) :
    ∀ n i, D (n+1) i ≤ q*D n i := by
  intro n i
  by_contra! bad
  have hp : 0<D n i := by
    rcases (nonneg n i).eq_or_lt with h | h
    · have hc := convex n i
      rw [← h,zero_mul] at hc
      have hnext : D (n+1) i=0 := by nlinarith [sq_nonneg (D (n+1) i)]
      rw [← h,hnext,mul_zero] at bad
      exact False.elim ((lt_irrefl 0) bad)
    · exact h
  obtain ⟨r,hrq,hri⟩ := exists_between ((lt_div_iff₀ hp).mpr bad)
  have hr := hq.trans_lt hrq
  let a := D n i / 2
  have ha : 0<a := half_pos hp
  let U := {j | a<D n j} ∩ {j | r*D n j < D (n+1) j}
  have hu : IsOpen U := (isOpen_lt continuous_const (cont n)).inter
    (isOpen_lt (continuous_const.mul (cont n)) (cont (n+1)))
  have existsU : U.Nonempty := ⟨i,half_lt_self hp,(lt_div_iff₀ hp).mp hri⟩
  have hc : 0<μ.real U := ENNReal.toReal_pos (IsOpenPosMeasure.open_pos U hu existsU) (measure_ne_top μ U)
  have lower (k : ℕ) : (μ.real U*a)*r^k ≤ K*q^(n+k) := by
    calc
      _ = ∫ _ in U,r^k*a ∂μ := by
        simp only [setIntegral_const,smul_eq_mul]
        ring
      _ ≤ ∫ j in U,D (n+k) j ∂μ := by
        apply setIntegral_mono_on (integrable_const _) (integrable (n+k)).integrableOn hu.measurableSet
        intro j hj
        exact (mul_le_mul_of_nonneg_left hj.1.le (pow_nonneg hr.le k)).trans
          (persistent (a := fun k => D k j) (fun n => convex n j) n r hr (ha.trans hj.1) hj.2.le k)
      _ ≤ ∫ j,D (n+k) j ∂μ := setIntegral_le_integral (integrable _) (ae_of_all μ (nonneg _))
      _ ≤ _ := mean _
  have small (k : ℕ) : μ.real U*a ≤ K*q^n*(q/r)^k := by
    rw [div_pow,← mul_div_assoc (K*q^n) (q^k) (r^k),le_div_iff₀ (pow_pos hr k)]
    simpa [pow_add,mul_assoc] using lower k
  have tends := tendsto_pow_atTop_nhds_zero_of_lt_one (div_nonneg hq hr.le) ((div_lt_one hr).mpr hrq)
  exact (mul_pos hc ha).not_ge (by simpa only [mul_zero] using ge_of_tendsto' (tends.const_mul (K*q^n)) small)

/-- An excessive adjacent ratio cannot be followed by an admissible ratio
in a nonnegative log-convex sequence. -/
theorem ratio_of_frequent {A : ℕ → ℝ} {q : ℝ} (hq : 0 ≤ q)
    (nn : ∀ j, 0 ≤ A j) (lc : ∀ j, A (j+1)^2 ≤ A j*A (j+2))
    (ok : ∃ᶠ j in atTop, A (j+1) ≤ q*A j) : ∀ j, A (j+1) ≤ q*A j := by
  intro j
  by_contra! h
  have bad (m : ℕ) : q*A (j+m) < A (j+m+1) := by
    induction m with
    | zero => simpa using h
    | succ m ih =>
      have hp : 0 < A (j+m+1) := (mul_nonneg hq (nn _)).trans_lt ih
      have hm := mul_lt_mul_of_pos_right ih hp
      have cross := lt_of_lt_of_le hm (show A (j+m+1)*A (j+m+1) ≤
        A (j+m)*A (j+m+2) by simpa only [sq] using lc (j+m))
      by_contra! fail
      have opposite := mul_le_mul_of_nonneg_left fail (nn (j+m))
      rw [show j + (m + 1) = j+m+1 by omega,
          show j+m+1+1 = j+m+2 by omega] at opposite
      linarith only [cross,opposite]
  obtain ⟨l,good,le⟩ := (ok.and_eventually (eventually_ge_atTop j)).exists
  obtain ⟨m,rfl⟩ := Nat.exists_eq_add_of_le le
  exact (bad m).not_ge good

variable {Γ I : Type*} {F : Filter Γ} {H : Gauge} {β : Γ → ℝ}
    {n M P : Γ → ℕ} {L : ℕ}

/-- The window locations need not form an arithmetic progression. -/
def Sparse (F : Filter Γ) (H : Gauge) (β : Γ → ℝ) (n M P : Γ → ℕ)
    (L : ℕ) (A : ℕ → ℝ) : Prop :=
  ∃ᶠ j in atTop, Triple F H β n M P L j (A j) (A (j+1))

theorem sparse_decay (hL : 0 < L) (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2*n r = P r * M r)
    (seed : RawSeed F H β (fun r => L*M r)) {A : ℕ → ℝ}
    (data : Sparse F H β n M P L A) (nn : ∀ j, 0 ≤ A j)
    (lc : ∀ j, A (j+1)^2 ≤ A j*A (j+2)) (j : ℕ) :
    A j ≤ A 0 * ((99/100:ℝ)^2)^j := by
  have step := ratio_of_frequent (q := (99/100:ℝ)^2) (by positivity) nn lc
    (data.mono fun _ hm => return_step hL hM hP period seed hm)
  induction j with
  | zero => simp
  | succ j ih =>
    apply (step j).trans
    have h := mul_le_mul_of_nonneg_left ih (sq_nonneg (99/100:ℝ))
    rw [pow_succ]
    exact h.trans_eq (by ring)

variable [TopologicalSpace I] [MeasurableSpace I] [BorelSpace I]

omit [TopologicalSpace I] [BorelSpace I] in
theorem convex_mean (μ : Measure I) (D : ℕ → I → ℝ)
    (hi : ∀ j, Integrable (D j) μ) (hp : ∀ j i, 0 ≤ D j i)
    (lc : ∀ j i, D (j+1) i ^ 2 ≤ D j i * D (j+2) i) (j : ℕ) :
    (∫ i, D (j+1) i ∂μ)^2 ≤ (∫ i, D j i ∂μ)*(∫ i, D (j+2) i ∂μ) := by
  have poly (z : ℝ) : 0 ≤ (∫ i, D j i ∂μ) * (z*z) +
      (-2*(∫ i, D (j+1) i ∂μ))*z + (∫ i,D (j+2) i ∂μ) := by
    have pp : 0 ≤ ∫ i, (z*z*D j i + (-2*z)*D (j+1) i) + D (j+2) i ∂μ := by
      apply integral_nonneg
      intro i
      obtain e | p := (hp j i).eq_or_lt
      · have u : D (j+1) i = 0 := by
          have c := lc j i
          rw [← e, zero_mul] at c
          nlinarith [sq_nonneg (D (j+1) i)]
        simpa [← e, u] using hp (j+2) i
      · apply nonneg_of_mul_nonneg_left _ p
        nlinarith only [sq_nonneg (z*D j i - D (j+1) i), lc j i]
    have ix := (hi j).const_mul (z*z)
    have iy := (hi (j+1)).const_mul (-2*z)
    have ixy : Integrable (fun i => z*z*D j i + (-2*z)*D (j+1) i) μ := ix.add iy
    rw [integral_add ixy (hi (j+2)), integral_add ix iy,
        integral_const_mul, integral_const_mul] at pp
    linarith only [pp]
  have h := discrim_le_zero poly
  unfold discrim at h
  nlinarith only [h]

/-- Even a character of zero singleton mass is covered by the conclusion. -/
theorem sparse_character (hL : 0 < L) (hM : Tendsto M F atTop) (hP : Tendsto P F atTop)
    (period : ∀ᶠ r in F, 2*n r = P r * M r)
    (seed : RawSeed F H β (fun r => L*M r))
    (μ : Measure I) [IsFiniteMeasure μ] [μ.IsOpenPosMeasure]
    (D : ℕ → I → ℝ) (cont : ∀ j, Continuous (D j)) (hi : ∀ j, Integrable (D j) μ)
    (hp : ∀ j i, 0 ≤ D j i) (lc : ∀ j i, D (j+1) i ^ 2 ≤ D j i * D (j+2) i)
    (data : Sparse F H β n M P L (fun j => ∫ i, D j i ∂μ)) :
    ∀ j i, D (j+1) i ≤ (99/100:ℝ)^2 * D j i :=
  every_ratio μ D cont hi hp lc _ (∫ i,D 0 i ∂μ) (by positivity)
    (sparse_decay hL hM hP period seed data (fun j => integral_nonneg (hp j))
      (convex_mean μ D hi hp lc))

#print axioms persistent
#print axioms every_ratio
#print axioms ratio_of_frequent
#print axioms sparse_decay
#print axioms convex_mean
#print axioms sparse_character
end YMR139
end
