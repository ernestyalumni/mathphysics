import WinState
import Decay0
import ClusterPageCheck
/-!
# YM-R110x: the gap gives the decay of correlations of functions of any number of time slices

* `OnePage.state_pairs`: the expectation (`ClusterPage.state`) of the product of a function of the window `0, …, w₁` and of a
  function of the window of width `w₂` that starts `j` slices later, as a ratio of integrals over the slices.
* `OnePage.decays_all`: on one lattice, a gap `ρ < 1` of the sector `ε = 1` gives `Decays l β y ρ w` for every `w`.
* `OnePage.gapClusters : GapClusters`.
* `OnePage.theorem2_of_theorem1 : Theorem1 → Theorem2`: the small-torus theorem with the decay of the correlations in the time,
  with the rate `exp (-1.3 / l)` for a step and the constant 1, has the same status as `Theorem1`.
-/
set_option autoImplicit false
set_option maxHeartbeats 1600000
noncomputable section
namespace YMR110x.Win
open MeasureTheory Filter Topology

theorem pairs_int {Ω : Type} [MeasurableSpace Ω] {μ : Measure Ω} [IsProbabilityMeasure μ] {K k : Ω → Ω → ℝ} {C : ℝ}
    {τ φ : Ω → Ω} (h : GoodKernel μ K C) {w₁ w₂ : ℕ} {a₁ a₂ : ℝ} {S₁ S₂ : (Ω → ℝ) → Ω → ℝ}
    (h₁ : Insertion μ k τ w₁ a₁ S₁) (h₂ : Insertion μ k τ w₂ a₂ S₂) (hφ : Measurable φ) (j n₀ : ℕ) :
    Integrable (fun u => S₁ ((op μ K)^[j] (S₂ ((op μ K)^[n₀] fun v => K v (φ u)))) u) μ := by
  have hm : Measurable fun p : Ω × Ω => (p.2, φ p.1) := measurable_snd.prodMk (hφ.comp measurable_fst)
  obtain ⟨m1, b1⟩ := h.iter_param n₀ (fun u v => K v (φ u)) C (h.meas.comp_measurable hm) (fun u v => h.bound _ _)
  obtain ⟨m2, c2, b2⟩ := h₂.par _ _ m1 b1
  obtain ⟨m3, b3⟩ := h.iter_param j _ c2 m2 b2
  obtain ⟨m4, c4, b4⟩ := h₁.par _ _ m3 b3
  exact prob_integrable (m4.comp_measurable (measurable_id.prodMk measurable_id)) fun u => b4 u u
end YMR110x.Win

namespace OnePage
open MeasureTheory Filter Topology
open YMR110x (Space Tim spm tmm ker ker0 loop op BM flip)
open YMR110x.Win

variable {y l : ℕ}

theorem unroll_meas {x : ℕ} : Measurable (unroll (x := x) (y := y) (l := l)) :=
  measurable_pi_lambda _ fun _ => measurable_pi_apply _

theorem shift_meas (t : ℕ) : Measurable (shift (y := y) (l := l) t) := measurable_pi_lambda _ fun _ => measurable_pi_apply _

section State
variable [NeZero y] [NeZero l] {β : ℝ}

/-- The operator that a function of the window of the slices `0, …, w` inserts. -/
abbrev winOp (β : ℝ) (F : StripField y l → ℝ) (w : ℕ) : (Space ![y, l, l] → ℝ) → Space ![y, l, l] → ℝ :=
  insA (spm ![y, l, l]) (tmm ![y, l, l]) (stepw β) (fun V => F (strip V)) w

theorem winOp_ins (hβ : 0 ≤ β) {F : StripField y l → ℝ} {a : ℝ} {w : ℕ} (hFm : Measurable F) (ha : ∀ U, |F U| ≤ a)
    (hFw : OnlyOn F (window y l w)) : Insertion (spm ![y, l, l]) (ker0 y l β) flip w a (winOp β F w) :=
  insA_insertion (stepw_good hβ) kr_stepw (YMR110x.ker_good (M := ![y, l, l]) hβ) YMR110x.flip_mp YMR110x.flip_flip
    YMR110x.ker_flip stepw_flip ⟨(hFm.comp strip_meas).stronglyMeasurable, a, fun _ => ha _⟩ (fun _ => ha _)
    ((abs_nonneg _).trans (ha fun _ => 1)) (strip_flip hFw) w

/-- The expectation of the product of two functions of windows as a ratio of integrals over the slices. -/
theorem state_pairs (hβ : 0 ≤ β) {F₁ F₂ : StripField y l → ℝ} {a₁ a₂ : ℝ} {w₁ w₂ : ℕ} (m₁ : Measurable F₁)
    (m₂ : Measurable F₂) (b₁ : ∀ U, |F₁ U| ≤ a₁) (b₂ : ∀ U, |F₂ U| ≤ a₂) (d₁ : OnlyOn F₁ (window y l w₁))
    (d₂ : OnlyOn F₂ (window y l w₂)) (j n : ℕ) {m : ℕ} (hm : m = n + (w₁ + (j + w₂))) :
    state l β (m+2) y (fun U => F₁ (unroll U) * F₂ (shift (j + w₁) (unroll U))) =
      (∫ u, winOp β F₁ w₁ ((op (spm ![y, l, l]) (ker0 y l β))^[j] (winOp β F₂ w₂
        ((op (spm ![y, l, l]) (ker0 y l β))^[n+1] fun v => ker0 y l β v u))) u ∂spm ![y, l, l]) /
        loop (spm ![y, l, l]) (ker0 y l β) m := by
  have hN : m + 1 = (n+1) + w₂ + j + w₁ := by omega
  have i₁ := winOp_ins hβ m₁ b₁ d₁
  have i₂ := winOp_ins hβ m₂ b₂ d₂
  have hA₁ : BM fun V : ℕ → Space ![y, l, l] × Tim ![y, l, l] => F₁ (strip V) :=
    ⟨(m₁.comp strip_meas).stronglyMeasurable, a₁, fun _ => b₁ _⟩
  have hA₂ : BM fun V : ℕ → Space ![y, l, l] × Tim ![y, l, l] => F₂ (strip V) :=
    ⟨(m₂.comp strip_meas).stronglyMeasurable, a₂, fun _ => b₂ _⟩
  let Φ : Field (bx (m+2) y l) → ℝ := fun U => F₁ (unroll U) * F₂ (shift (j + w₁) (unroll U))
  have hΦm : Measurable Φ := (m₁.comp unroll_meas).mul (m₂.comp ((shift_meas (j + w₁)).comp unroll_meas))
  have hΦ : ∀ ω : ZMod (m+1+1) → Space ![y, l, l] × Tim ![y, l, l], Φ (glueP (n := m+1+1) (M := ![y, l, l]) ω) =
      F₁ (strip (extF (m := m+1) ω)) * F₂ (strip fun i => extF (m := m+1) ω (i + j + w₁)) := by
    intro ω
    have e1 := strip_unroll (w := w₁) (N := m+1) (t := 0) (by omega) d₁ ω
    rw [shift_zero] at e1
    have e2 := strip_unroll (w := w₂) (N := m+1) (t := j + w₁) (by omega) d₂ ω
    have e3 : (fun i => extF (m := m+1) ω (i + (j + w₁))) = fun i => extF (m := m+1) ω (i + j + w₁) :=
      funext fun i => by rw [Nat.add_assoc]
    rw [e3] at e2
    exact congrArg₂ (fun p q : ℝ => p * q) e1 e2
  -- the two classes
  have num : ∀ b : Bool, ∫ U : Field (bx (m+2) y l), Φ U * Real.exp (-β * action b U) ∂(Measure.pi fun _ => haar) =
      ∫ u, winOp β F₁ w₁ ((op (spm ![y, l, l]) (ker β))^[j] (winOp β F₂ w₂ ((op (spm ![y, l, l]) (ker β))^[n+1]
        fun v => ker β v (if b = true then flip u else u)))) u ∂spm ![y, l, l] := fun b =>
    num_pairs (M := ![y, l, l]) hβ b hA₁ hA₂ (strip_dep d₁) (strip_dep d₂) j (n+1) hN hΦm hΦ
  have hK := YMR110x.ker_good (M := ![y, l, l]) hβ
  have iX := pairs_int hK i₁ i₂ (φ := fun u => u) measurable_id j (n+1)
  have iY := pairs_int hK i₁ i₂ (φ := flip) YMR110x.flip_mp.measurable j (n+1)
  have n0 := num false
  have n1 := num true
  simp only [Bool.false_eq_true, if_false] at n0
  simp only [if_true] at n1
  have hn : (∫ U : Field (bx (m+2) y l), Φ U * Real.exp (-β * action false U) ∂(Measure.pi fun _ => haar)) +
      (∫ U : Field (bx (m+2) y l), Φ U * Real.exp (-β * action true U) ∂(Measure.pi fun _ => haar)) =
      2 * ∫ u, winOp β F₁ w₁ ((op (spm ![y, l, l]) (ker0 y l β))^[j] (winOp β F₂ w₂
        ((op (spm ![y, l, l]) (ker0 y l β))^[n+1] fun v => ker0 y l β v u))) u ∂spm ![y, l, l] := by
    rw [n0, n1, ← integral_add iX iY, ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun u => ?_)
    exact class_sum2 hK YMR110x.flip_mp YMR110x.flip_flip YMR110x.ker_flip i₁ i₂ j (n+1) u
  have hd := YMR110x.den_ker0 (y := y) (l := l) hβ m
  have hpos : 0 < YMR110x.Z (YMR110x.sd (m+2) ![y, l, l]) false β + YMR110x.Z (YMR110x.sd (m+2) ![y, l, l]) true β :=
    add_pos (YMR110x.Z_pos _ _) (YMR110x.Z_pos _ _)
  have hl0 : loop (spm ![y, l, l]) (ker0 y l β) m ≠ 0 := by
    intro h0; rw [h0] at hd; linarith
  unfold state
  rw [dif_pos ⟨Nat.succ_ne_zero _, NeZero.ne y, NeZero.ne l⟩]
  refine Eq.trans (congrArg₂ (fun p q : ℝ => p / q) hn hd) ?_
  field_simp
end State

/-- **The gap gives the decay of correlations of functions of any number of time slices.** -/
theorem decays_all (l y : ℕ) (β ρ : ℝ) (hl : l ≠ 0) (hy : y ≠ 0) (hβ : 0 ≤ β) (hρ0 : 0 ≤ ρ) (hρ1 : ρ < 1)
    (hgap : ∀ (ι : Type) (lam : ι → ℝ) (top : ι), Reads (Abox l 1 β) y lam top → ∀ j, j ≠ top → lam j ≤ ρ * lam top)
    (w : ℕ) : Decays l β y ρ w := by
  haveI : NeZero y := ⟨hy⟩
  haveI : NeZero l := ⟨hl⟩
  intro F G a b hFm hGm ha hb hFw hGw
  have hk := YMR110x.ker0_good (y := y) (l := l) hβ
  have hK0 : ∀ u v : Space ![y, l, l], 0 ≤ ker β u v := fun u v =>
    mul_nonneg (mul_nonneg (YMR110x.wt_pos u).le (YMR110x.wt_pos v).le) (integral_nonneg fun _ => (Real.exp_pos _).le)
  have h0 : ∀ u v, 0 ≤ ker0 y l β u v := fun u v => by
    change 0 ≤ (ker β u v + 1 * ker β u (flip v)) / 2
    have h1 := hK0 u v
    have h2 := hK0 u (flip v)
    linarith
  have hkτ : ∀ u v, ker0 y l β (flip u) v = ker0 y l β u v := by
    intro u v
    have hK' : ker β (flip u) v = ker β u (flip v) := by rw [← YMR110x.ker_flip u (flip v), YMR110x.flip_flip]
    change (ker β (flip u) v + 1 * ker β (flip u) (flip v)) / 2 = (ker β u v + 1 * ker β u (flip v)) / 2
    rw [hK', YMR110x.ker_flip]; ring
  -- the closed chains are not zero
  have hne : loop (spm ![y, l, l]) (ker0 y l β) 0 ≠ 0 := by
    have hd := YMR110x.den_ker0 (y := y) (l := l) hβ 0
    have hpos : 0 < YMR110x.Z (YMR110x.sd (0+2) ![y, l, l]) false β + YMR110x.Z (YMR110x.sd (0+2) ![y, l, l]) true β :=
      add_pos (YMR110x.Z_pos _ _) (YMR110x.Z_pos _ _)
    intro h0; rw [h0] at hd; linarith
  -- the gap, for the families of the abstract theorem
  have hgap' : ∀ (ι : Type) (lam : ι → ℝ) (top : ι), YMR110x.Spectrum lam top →
      (∀ n : ℕ, loop (spm ![y, l, l]) (ker0 y l β) n = ∑' j, lam j ^ (n+2)) → ∀ j, j ≠ top → lam j ≤ ρ * lam top := by
    intro ι lam top hsp htr
    refine hgap ι lam top ⟨⟨hsp.top_pos, hsp.nonneg, hsp.le_top, hsp.summable⟩, fun x hx => ?_⟩
    obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hx
    have hd : Z (bx (m+2) y l) false β + Z (bx (m+2) y l) true β = 2 * loop (spm ![y, l, l]) (ker0 y l β) m :=
      YMR110x.den_ker0 (y := y) (l := l) hβ m
    unfold Abox
    rw [dif_pos ⟨Nat.succ_ne_zero _, hy, hl⟩, ← htr m]
    linarith
  obtain ⟨f, g, cc, t1, t2, t3, t4⟩ := window_gap hk h0 hkτ hρ0 hρ1 hne hgap' (winOp_ins hβ hFm ha hFw)
    (winOp_ins hβ hGm hb hGw)
  -- the constant function 1 inserts the identity
  have one : ∀ φ : Space ![y, l, l] → ℝ, winOp β (fun _ : StripField y l => (1:ℝ)) 0 φ = φ := fun φ => insA_one φ
  have o1 : OnlyOn (fun _ : StripField y l => (1:ℝ)) (window y l 0) := fun _ _ _ => rfl
  have b1 : ∀ U : StripField y l, |(fun _ : StripField y l => (1:ℝ)) U| ≤ 1 := fun _ => by simp
  refine ⟨f, g, fun t => cc (t - w), ?_, fun t => ?_, fun t ht => ?_⟩
  · -- the expectation of F
    have key : ∀ n, state l β (n + (w + 2)) y (fun U => F (unroll U)) =
        (∫ u, winOp β F w ((op (spm ![y, l, l]) (ker0 y l β))^[n+1] fun v => ker0 y l β v u) u ∂spm ![y, l, l]) /
          loop (spm ![y, l, l]) (ker0 y l β) (n + w) := by
      intro n
      have h := state_pairs hβ hFm measurable_const ha b1 hFw o1 0 n (m := n + w) (by omega)
      simp only [mul_one, one] at h
      exact h
    exact (tendsto_add_atTop_iff_nat (w + 2)).1 (t1.congr fun n => (key n).symm)
  · -- the expectation of G at any time
    have key : ∀ n, state l β (n + (t + w + 2)) y (fun U => G (shift t (unroll U))) =
        (∫ u, (op (spm ![y, l, l]) (ker0 y l β))^[t] (winOp β G w ((op (spm ![y, l, l]) (ker0 y l β))^[n+1]
          fun v => ker0 y l β v u)) u ∂spm ![y, l, l]) / loop (spm ![y, l, l]) (ker0 y l β) (n + (t + w)) := by
      intro n
      have h := state_pairs hβ measurable_const hGm b1 hb o1 hGw t n (m := n + (t + w)) (by omega)
      simp only [one_mul, one] at h
      exact h
    exact (tendsto_add_atTop_iff_nat (t + w + 2)).1 ((t2 t).congr fun n => (key n).symm)
  · -- the product
    obtain ⟨j, rfl⟩ := Nat.exists_eq_add_of_le' ht
    have e : j + w - w = j := Nat.add_sub_cancel j w
    simp only [e]
    refine ⟨?_, t4 j⟩
    have key : ∀ n, state l β (n + (w + (j + w) + 2)) y (fun U => F (unroll U) * G (shift (j + w) (unroll U))) =
        (∫ u, winOp β F w ((op (spm ![y, l, l]) (ker0 y l β))^[j] (winOp β G w ((op (spm ![y, l, l]) (ker0 y l β))^[n+1]
          fun v => ker0 y l β v u))) u ∂spm ![y, l, l]) / loop (spm ![y, l, l]) (ker0 y l β) (n + (w + (j + w))) :=
      fun n => state_pairs hβ hFm hGm ha hb hFw hGw j n rfl
    exact (tendsto_add_atTop_iff_nat (w + (j + w) + 2)).1 ((t3 j).congr fun n => (key n).symm)

/-- **From the gap to the decay of correlations**, the statement of the page. -/
theorem gapClusters : GapClusters := fun l y β ρ hl hy hβ hρ0 hρ1 hgap w =>
  decays_all l y β ρ hl hy hβ hρ0 hρ1 hgap w

/-- **The small-torus theorem gives the small-torus theorem with the decay of correlations.** -/
theorem theorem2_of_theorem1 (h : Theorem1) : Theorem2 := theorem2_of h gapClusters

theorem theorem2_iff : Theorem2 ↔ Theorem1 := ⟨theorem1_of_theorem2, theorem2_of_theorem1⟩

end OnePage
#print axioms OnePage.state_pairs
#print axioms OnePage.decays_all
#print axioms OnePage.gapClusters
#print axioms OnePage.theorem2_of_theorem1
