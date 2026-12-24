import Mathlib

/-!
# YM-R110xa, part 1: alternating sums over a period and iterated differences

For a function `g` of one complex variable which is periodic with period `N * h` (`N` even),
the alternating sum `∑ k < N, (-1)^k g (k h)` equals `(-1/2)^n` times the alternating sum of the
`n`-th forward difference of `g`.  If `g` is differentiable and bounded by `B` in the
`ρ`-neighborhood of a real segment of length `n h`, the `n`-th difference at the left end is at
most `B ((n + 1) h / ρ)^n` (Cauchy's estimate, `n` times).  Together: `alt_sum_bound`.

Mathlib only.
-/

set_option maxHeartbeats 400000

open Finset

namespace YMAlt

/-- Forward difference with the real step `h`. -/
def fd (h : ℝ) (g : ℂ → ℂ) : ℂ → ℂ := fun z => g (z + h) - g z

/-- `g` is differentiable and bounded by `B` on the `ρ`-neighborhood (in `ℂ`) of the real
segment `[a, b]`. -/
def Good (a b ρ B : ℝ) (g : ℂ → ℂ) : Prop :=
  ∀ t : ℝ, a ≤ t → t ≤ b → ∀ z : ℂ, ‖z - t‖ < ρ → DifferentiableAt ℂ g z ∧ ‖g z‖ ≤ B

theorem Good.step {a b ρ B h ρ' : ℝ} {g : ℂ → ℂ} (hg : Good a (b + h) ρ B g)
    (hh : 0 ≤ h) (hρ' : 0 < ρ') : Good a b (ρ - ρ') (B * (h / ρ')) (fd h g) := by
  intro t hat htb z hz
  have hz' : ‖z - t‖ < ρ := by linarith
  have d0 : DifferentiableAt ℂ g z := (hg t hat (by linarith) z hz').1
  have d1 : DifferentiableAt ℂ g (z + h) := by
    have e : (z + (h : ℂ)) - ((t + h : ℝ) : ℂ) = z - t := by push_cast; ring
    exact (hg (t + h) (by linarith) (by linarith) (z + h) (by rw [e]; exact hz')).1
  refine ⟨?_, ?_⟩
  · have d2 : DifferentiableAt ℂ (fun y : ℂ => g (y + h)) z :=
      differentiableAt_comp_add_const.mpr d1
    exact d2.sub d0
  · have key : ∀ x ∈ segment ℝ z (z + h), DifferentiableAt ℂ g x ∧ ‖deriv g x‖ ≤ B / ρ' := by
      intro x hx
      obtain ⟨u, v, hu, hv, huv, rfl⟩ := hx
      have hx' : u • z + v • (z + (h : ℂ)) = z + ((v * h : ℝ) : ℂ) := by
        have hu' : (u : ℂ) = 1 - v := by
          have : u = 1 - v := by linarith
          rw [this]; push_cast; ring
        simp only [Complex.real_smul]
        rw [hu']; push_cast; ring
      rw [hx']
      have hv1 : v ≤ 1 := by linarith
      have hvh0 : 0 ≤ v * h := mul_nonneg hv hh
      have hvh1 : v * h ≤ h := by nlinarith
      have hxs : ‖(z + ((v * h : ℝ) : ℂ)) - ((t + v * h : ℝ) : ℂ)‖ < ρ - ρ' := by
        have e : (z + ((v * h : ℝ) : ℂ)) - ((t + v * h : ℝ) : ℂ) = z - t := by push_cast; ring
        rw [e]; exact hz
      have hball : ∀ y : ℂ, ‖y - (z + ((v * h : ℝ) : ℂ))‖ ≤ ρ' →
          DifferentiableAt ℂ g y ∧ ‖g y‖ ≤ B := by
        intro y hy
        apply hg (t + v * h) (by linarith) (by linarith) y
        have e : y - ((t + v * h : ℝ) : ℂ)
            = (y - (z + ((v * h : ℝ) : ℂ))) + ((z + ((v * h : ℝ) : ℂ)) - ((t + v * h : ℝ) : ℂ)) := by
          ring
        rw [e]
        exact lt_of_le_of_lt (norm_add_le _ _) (by linarith)
      refine ⟨(hball _ (by simp [hρ'.le])).1, ?_⟩
      have hd : DiffContOnCl ℂ g (Metric.ball (z + ((v * h : ℝ) : ℂ)) ρ') := by
        refine ⟨fun y hy => ((hball y ?_).1).differentiableWithinAt,
          fun y hy => ((hball y ?_).1).continuousAt.continuousWithinAt⟩
        · have h1 := Metric.mem_ball.mp hy
          rw [dist_eq_norm] at h1
          exact h1.le
        · have h1 := Metric.mem_closedBall.mp (Metric.closure_ball_subset_closedBall hy)
          rw [dist_eq_norm] at h1
          exact h1
      exact Complex.norm_deriv_le_of_forall_mem_sphere_norm_le hρ' hd (fun y hy => by
        have h1 := Metric.mem_sphere.mp hy
        rw [dist_eq_norm] at h1
        exact (hball y h1.le).2)
    have h2 := Convex.norm_image_sub_le_of_norm_deriv_le (f := g) (s := segment ℝ z (z + h))
      (C := B / ρ') (fun x hx => (key x hx).1) (fun x hx => (key x hx).2) (convex_segment _ _)
      (left_mem_segment ℝ z (z + h)) (right_mem_segment ℝ z (z + h))
    have e : (z + (h : ℂ)) - z = (h : ℂ) := by ring
    rw [e, Complex.norm_real, Real.norm_of_nonneg hh] at h2
    have e2 : B * (h / ρ') = B / ρ' * h := by ring
    rw [e2]
    exact h2

theorem Good.iter {a h ρ' : ℝ} (hh : 0 ≤ h) (hρ' : 0 < ρ') :
    ∀ (n : ℕ) {b ρ B : ℝ} {g : ℂ → ℂ}, Good a (b + n * h) ρ B g →
      Good a b (ρ - n * ρ') (B * (h / ρ') ^ n) ((fd h)^[n] g) := by
  intro n
  induction n with
  | zero =>
    intro b ρ B g hg
    simpa using hg
  | succ n ih =>
    intro b ρ B g hg
    have e0 : b + ((n + 1 : ℕ) : ℝ) * h = b + n * h + h := by push_cast; ring
    rw [e0] at hg
    have h3 := ih (hg.step hh hρ')
    have e1 : ρ - ρ' - n * ρ' = ρ - ((n + 1 : ℕ) : ℝ) * ρ' := by push_cast; ring
    have e2 : B * (h / ρ') * (h / ρ') ^ n = B * (h / ρ') ^ (n + 1) := by ring
    rw [e1, e2] at h3
    rw [Function.iterate_succ_apply]
    exact h3

/-- The `n`-th difference at the left end of a segment of length `n h`. -/
theorem fd_iter_bound {a h ρ B : ℝ} {g : ℂ → ℂ} (n : ℕ) (hh : 0 ≤ h) (hρ : 0 < ρ)
    (hg : Good a (a + n * h) ρ B g) :
    ‖((fd h)^[n] g) a‖ ≤ B * ((n + 1) * h / ρ) ^ n := by
  have hn : (0 : ℝ) < (n : ℝ) + 1 := by positivity
  have hρ' : 0 < ρ / (n + 1) := div_pos hρ hn
  have h1 := Good.iter hh hρ' n hg
  have hlt : (n : ℝ) * (ρ / (n + 1)) < ρ := by
    rw [← mul_div_assoc, div_lt_iff₀ hn]
    nlinarith
  have h2 := (h1 a le_rfl le_rfl (a : ℂ) (by
    simp only [sub_self, norm_zero]
    linarith)).2
  have e : h / (ρ / (n + 1)) = (n + 1) * h / ρ := by
    rw [div_div_eq_mul_div]; ring
  rw [e] at h2
  exact h2

/-- The alternating sum over the points `k h`, `k < N`. -/
def altSum (h : ℝ) (N : ℕ) (g : ℂ → ℂ) : ℂ :=
  ∑ k ∈ range N, (-1 : ℂ) ^ k * g (((k : ℝ) * h : ℝ) : ℂ)

theorem sum_shift (N : ℕ) (F : ℕ → ℂ) (hF : F N = F 0) :
    ∑ k ∈ range N, F (k + 1) = ∑ k ∈ range N, F k := by
  have e1 := Finset.sum_range_succ F N
  have e2 := Finset.sum_range_succ' F N
  rw [e1] at e2
  have e3 : ∑ k ∈ range N, F (k + 1) = ∑ k ∈ range N, F k + F N - F 0 := by rw [e2]; ring
  rw [e3, hF]; ring

theorem altSum_fd {h : ℝ} {N : ℕ} (hN : Even N) {g : ℂ → ℂ}
    (hper : ∀ z, g (z + (((N : ℝ) * h : ℝ) : ℂ)) = g z) :
    altSum h N g = -(1 / 2) * altSum h N (fd h g) := by
  have h1 : ∑ k ∈ range N, (-1 : ℂ) ^ (k + 1) * g ((((k + 1 : ℕ) : ℝ) * h : ℝ) : ℂ)
      = ∑ k ∈ range N, (-1 : ℂ) ^ k * g (((k : ℝ) * h : ℝ) : ℂ) := by
    refine sum_shift N (fun k => (-1 : ℂ) ^ k * g (((k : ℝ) * h : ℝ) : ℂ)) ?_
    show (-1 : ℂ) ^ N * g (((N : ℝ) * h : ℝ) : ℂ)
      = (-1 : ℂ) ^ 0 * g ((((0 : ℕ) : ℝ) * h : ℝ) : ℂ)
    have h0 := hper 0
    rw [zero_add] at h0
    rw [hN.neg_one_pow, h0]
    simp
  have h2 : altSum h N (fd h g) = -2 * altSum h N g := by
    unfold altSum
    have h3 : ∀ k ∈ range N, (-1 : ℂ) ^ k * fd h g (((k : ℝ) * h : ℝ) : ℂ)
        = -((-1 : ℂ) ^ (k + 1) * g ((((k + 1 : ℕ) : ℝ) * h : ℝ) : ℂ))
          - (-1 : ℂ) ^ k * g (((k : ℝ) * h : ℝ) : ℂ) := by
      intro k _
      unfold fd
      have e : (((k : ℝ) * h : ℝ) : ℂ) + (h : ℂ) = ((((k + 1 : ℕ) : ℝ) * h : ℝ) : ℂ) := by
        push_cast; ring
      rw [e, pow_succ]; ring
    rw [Finset.sum_congr rfl h3, Finset.sum_sub_distrib, Finset.sum_neg_distrib, h1]
    ring
  rw [h2]; ring

theorem fd_per {h : ℝ} {T : ℂ} {g : ℂ → ℂ} (hper : ∀ z, g (z + T) = g z) :
    ∀ z, fd h g (z + T) = fd h g z := by
  intro z
  unfold fd
  have e : z + T + (h : ℂ) = (z + h) + T := by ring
  rw [e, hper, hper]

theorem iter_per {h : ℝ} {T : ℂ} (n : ℕ) : ∀ {g : ℂ → ℂ}, (∀ z, g (z + T) = g z) →
    ∀ z, ((fd h)^[n] g) (z + T) = ((fd h)^[n] g) z := by
  induction n with
  | zero => intro g hg z; simpa using hg z
  | succ n ih => intro g hg z; rw [Function.iterate_succ_apply]; exact ih (fd_per hg) z

theorem altSum_iter {h : ℝ} {N : ℕ} (hN : Even N) (n : ℕ) : ∀ {g : ℂ → ℂ},
    (∀ z, g (z + (((N : ℝ) * h : ℝ) : ℂ)) = g z) →
    altSum h N g = (-(1 / 2)) ^ n * altSum h N ((fd h)^[n] g) := by
  induction n with
  | zero => intro g _; simp
  | succ n ih =>
    intro g hg
    rw [Function.iterate_succ_apply, pow_succ, altSum_fd hN hg, ih (fd_per hg)]
    ring

theorem norm_altSum_le {h : ℝ} {N : ℕ} (hN : Even N) (n : ℕ) {g : ℂ → ℂ}
    (hper : ∀ z, g (z + (((N : ℝ) * h : ℝ) : ℂ)) = g z) :
    ‖altSum h N g‖ ≤ (1 / 2) ^ n * ∑ k ∈ range N, ‖((fd h)^[n] g) (((k : ℝ) * h : ℝ) : ℂ)‖ := by
  rw [altSum_iter hN n hper, norm_mul, norm_pow]
  have e : ‖(-(1 / 2) : ℂ)‖ = 1 / 2 := by
    rw [norm_neg]; norm_num
  rw [e]
  refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  unfold altSum
  refine (norm_sum_le _ _).trans (le_of_eq ?_)
  apply Finset.sum_congr rfl
  intro k _
  simp

/-- **Alternating sum of a function which is analytic near the real axis, on a scale `ν`.**
`ν` is a size function on the real line: 1-Lipschitz and at least the step `h`.  If `g` is
differentiable and bounded by `B ν(t)` on the disc of radius `c ν(t)` around every real `t`,
then the alternating sum over one period is controlled by the ninth differences. -/
theorem alt_sum_bound {h c B : ℝ} (hh : 0 < h) (hc : 0 < c) (hB : 0 ≤ B) {N : ℕ} (hN : Even N)
    {g : ℂ → ℂ} {ν : ℝ → ℝ}
    (hper : ∀ z, g (z + (((N : ℝ) * h : ℝ) : ℂ)) = g z)
    (hlip : ∀ t s, |ν t - ν s| ≤ |t - s|) (hlow : ∀ t, h ≤ ν t)
    (hg : ∀ (t : ℝ) (z : ℂ), ‖z - t‖ < c * ν t → DifferentiableAt ℂ g z ∧ ‖g z‖ ≤ B * ν t) :
    ‖altSum h N g‖ ≤ (1 / 2) ^ 9 * ∑ k ∈ range N,
      10 * B * ν ((k : ℝ) * h) * (100 * h / (c * ν ((k : ℝ) * h))) ^ 9 := by
  refine (norm_altSum_le hN 9 hper).trans ?_
  refine mul_le_mul_of_nonneg_left ?_ (by positivity)
  apply Finset.sum_le_sum
  intro k _
  have hνa : h ≤ ν ((k : ℝ) * h) := hlow _
  have hνpos : 0 < ν ((k : ℝ) * h) := lt_of_lt_of_le hh hνa
  have hgood : Good ((k : ℝ) * h) ((k : ℝ) * h + ((9 : ℕ) : ℝ) * h) (c * ν ((k : ℝ) * h) / 10)
      (10 * B * ν ((k : ℝ) * h)) g := by
    intro t hat htb z hz
    have h1 : |ν t - ν ((k : ℝ) * h)| ≤ |t - (k : ℝ) * h| := hlip t _
    have h2 : |t - (k : ℝ) * h| ≤ 9 * h := by
      push_cast at htb
      rw [abs_le]; constructor <;> linarith
    have h3 := abs_le.mp (h1.trans h2)
    have hνt1 : ν ((k : ℝ) * h) / 10 ≤ ν t := by
      have h5 := hlow t
      rcases le_or_gt (10 * h) (ν ((k : ℝ) * h)) with h4 | h4
      · linarith [h3.1]
      · linarith
    have hνt2 : ν t ≤ 10 * ν ((k : ℝ) * h) := by linarith [h3.2]
    have hz' : ‖z - t‖ < c * ν t := by
      refine lt_of_lt_of_le hz ?_
      have := mul_le_mul_of_nonneg_left hνt1 hc.le
      linarith
    obtain ⟨hd, hb⟩ := hg t z hz'
    refine ⟨hd, hb.trans ?_⟩
    have := mul_le_mul_of_nonneg_left hνt2 hB
    linarith
  have h6 := fd_iter_bound 9 hh.le (by positivity) hgood
  have e : (((9 : ℕ) : ℝ) + 1) * h / (c * ν ((k : ℝ) * h) / 10)
      = 100 * h / (c * ν ((k : ℝ) * h)) := by
    rw [div_eq_div_iff (by positivity) (by positivity)]
    push_cast; ring
  rw [e] at h6
  exact h6

end YMAlt
