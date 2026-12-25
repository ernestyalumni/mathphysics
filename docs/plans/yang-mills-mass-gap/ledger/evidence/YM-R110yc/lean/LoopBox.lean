import LoopKernel
import WinMain
/-!
# YM-R110yc: loops and pairs of static charges on a finite box, for a slice with any sides

* `half_tau`, **`box_form`**: an insertion of `w` steps on a box with `2 n + w + 2` steps, by its quadratic form;
* `pl`, `wind`, `ln`: places and lines in a slice;  `wind_flip`: a line that winds around the slice is odd, `ln_flip`: a line that does not
  is even;
* **`loop_gen`**: the numerator of the expectation of a loop is at most `q ^ R` times a trace, if `q` bounds the traces of the even part of
  the kernel with charges;
* **`trace_gen`**: these traces are integrals of the product of two lines that wind around the time direction;
* **`pair_gen`**: the integral of the product of an odd function of one slice and of the same function of the slice `T` steps later is at
  most `λ ^ T` times a trace, if `λ` bounds the traces of the odd part of the kernel.

`LoopTurn.lean` puts the three together: the integral of `trace_gen` is the one of `pair_gen`, read in the other long direction.
-/
set_option autoImplicit false
set_option maxHeartbeats 1600000
noncomputable section
namespace YMR110x.Loop
open MeasureTheory Filter Topology Set YMR110x YMR110x.Win
open scoped BigOperators

theorem half_tau {Ω : Type} {K : Ω → Ω → ℝ} {τ : Ω → Ω} (h2 : ∀ u, τ (τ u) = u) (hK : ∀ u v, K (τ u) (τ v) = K u v) (u v : Ω) :
    half K τ 1 (τ u) v = half K τ 1 u v := by
  have h1 : K (τ u) v = K u (τ v) := by rw [← hK u (τ v), h2]
  unfold half
  rw [h1, hK]; ring

section Box
variable {M : Fin 3 → ℕ} [∀ i, NeZero (M i)] {β : ℝ}

/-- **An insertion of `w` steps on a box with `2 n + w + 2` steps.** -/
theorem box_form (hβ : 0 ≤ β) {A : (ℕ → Space M × Tim M) → ℝ} (hA : BM A) {a : ℝ} (ha : ∀ V, |A V| ≤ a) {w : ℕ} (hd : Dep w A)
    (hAτ : ∀ V, A (fun i => (flip (V i).1, (V i).2)) = A V) {c : ℝ}
    (hc : ∀ φ : Space M → ℝ, BM φ → (∀ u, φ (flip u) = φ u) →
      |∫ u, φ u * insA (spm M) (tmm M) (stepw β) A w φ u ∂spm M| ≤ c * ∫ u, φ u ^ 2 ∂spm M)
    (n : ℕ) {N : ℕ} (hN : N = n + w + (n+1) + 0) {Φ : Field (sd (N+1) M) → ℝ} (hΦm : Measurable Φ)
    (hΦ : ∀ ω : ZMod (N+1) → Space M × Tim M, Φ (glueP ω) = A fun i => extF (m := N) ω (i + (n+1))) :
    |(∫ U, Φ U * Real.exp (-β * action false U) ∂links (sd (N+1) M)) +
        ∫ U, Φ U * Real.exp (-β * action true U) ∂links (sd (N+1) M)| ≤
      2 * (c * loop (spm M) (half (ker β) flip 1) (2*n)) := by
  have hK := ker_good (M := M) hβ
  have h1 : BM fun _ : ℕ → Space M × Tim M => (1:ℝ) := ⟨stronglyMeasurable_const, 1, fun _ => by norm_num⟩
  have i₁ : Insertion (spm M) (half (ker β) flip 1) flip 0 1 (insA (spm M) (tmm M) (stepw β) (fun _ => 1) 0) :=
    insA_insertion (stepw_good hβ) kr_stepw hK flip_mp flip_flip ker_flip stepw_flip h1 (fun _ => by norm_num) zero_le_one
      (fun _ => rfl) 0
  have i₂ : Insertion (spm M) (half (ker β) flip 1) flip w a (insA (spm M) (tmm M) (stepw β) A w) :=
    insA_insertion (stepw_good hβ) kr_stepw hK flip_mp flip_flip ker_flip stepw_flip hA ha
      ((abs_nonneg _).trans (ha fun _ => (1, 1))) hAτ w
  have num : ∀ b : Bool, ∫ U, Φ U * Real.exp (-β * action b U) ∂links (sd (N+1) M) =
      ∫ u, insA (spm M) (tmm M) (stepw β) (fun _ => 1) 0 ((op (spm M) (ker β))^[n+1] (insA (spm M) (tmm M) (stepw β) A w
        ((op (spm M) (ker β))^[n] fun v => ker β v (if b = true then flip u else u)))) u ∂spm M := fun b =>
    num_pairs hβ b h1 hA (fun _ _ _ _ => rfl) hd (n+1) n hN hΦm fun ω => by rw [hΦ ω, one_mul]; rfl
  have iX := pairs_int hK i₁ i₂ (φ := fun u => u) measurable_id (n+1) n
  have iY := pairs_int hK i₁ i₂ (φ := flip) flip_mp.measurable (n+1) n
  have n0 := num false
  have n1 := num true
  simp only [Bool.false_eq_true, if_false] at n0
  simp only [if_true] at n1
  have e : (∫ U, Φ U * Real.exp (-β * action false U) ∂links (sd (N+1) M)) +
      ∫ U, Φ U * Real.exp (-β * action true U) ∂links (sd (N+1) M) =
      2 * ∫ u, (op (spm M) (half (ker β) flip 1))^[n+1] (insA (spm M) (tmm M) (stepw β) A w
        ((op (spm M) (half (ker β) flip 1))^[n] fun v => half (ker β) flip 1 v u)) u ∂spm M := by
    rw [n0, n1, ← integral_add iX iY, ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun u => ?_)
    refine (class_sum2 hK flip_mp flip_flip ker_flip i₁ i₂ (n+1) n u).trans ?_
    rw [insA_one]
  rw [e, abs_mul, abs_of_pos (two_pos : (0:ℝ) < 2)]
  exact mul_le_mul_of_nonneg_left (two_class (half_good hK flip_mp flip_flip ker_flip (Or.inl rfl))
    (half_tau flip_flip ker_flip) i₂ hc n) two_pos.le

/-- The place of a slice with given integer coordinates. -/
def pl (z : Fin 3 → ℤ) : Slice M := fun i => ((z i : ℤ) : ZMod (M i))

theorem cast_neg_one {x : ℕ} {t : ℕ} (ht : t < x) : (((t : ℕ) : ℤ) : ZMod x) = -1 ↔ t + 1 = x := by
  have h1 : (((t : ℕ) : ℤ) : ZMod x) = -1 ↔ (((t:ℤ) + 1 : ℤ) : ZMod x) = 0 := by
    rw [Int.cast_add, Int.cast_one]
    exact ⟨fun h => by rw [h]; ring, fun h => by linear_combination h⟩
  rw [h1, ZMod.intCast_zmod_eq_zero_iff_dvd]
  constructor
  · intro h
    have h2 := Int.le_of_dvd (by omega) h
    omega
  · intro h
    exact ⟨1, by omega⟩

omit [∀ i, NeZero (M i)] in
/-- The center symmetry does not change a link that does not leave the layer `x₁ = -1`. -/
theorem flip_away {z : Fin 3 → ℤ} {t : ℕ} (h0 : z 0 = (t : ℤ)) (ht : t + 1 < M 0) (W : Space M) : flip W (pl z, 0) = W (pl z, 0) := by
  change cf M (pl z, 0) * W (pl z, 0) = W (pl z, 0)
  unfold cf
  rw [if_neg, one_mul]
  rintro ⟨-, h⟩
  change ((z 0 : ℤ) : ZMod (M 0)) = -1 at h
  rw [h0, cast_neg_one (by omega)] at h
  omega

/-- The line that winds around the first direction of the slice. -/
def wind (b c : ℤ) (W : Space M) : ℝ := a0 (hol (M 0) fun t => W (pl ![(t : ℤ), b, c], 0))

theorem hol_neg (k : ℕ) (h : ℕ → SU2) : hol (k+1) (fun t => (if t = k then neg else 1) * h t) = neg * hol (k+1) h := by
  rw [hol_succ, hol_succ, if_pos rfl, hol_congr k (h := fun t => (if t = k then neg else 1) * h t) (h' := h) fun i hi => by
    rw [if_neg (by omega), one_mul], ← mul_assoc, ← neg_comm, mul_assoc]

theorem wind_flip (b c : ℤ) (W : Space M) : wind b c (flip W) = -wind b c W := by
  have hM : M 0 ≠ 0 := NeZero.ne _
  obtain ⟨k, hk⟩ : ∃ k, M 0 = k + 1 := ⟨M 0 - 1, by omega⟩
  unfold wind
  rw [← a0_neg, hk, ← hol_neg]
  refine congrArg a0 (hol_congr _ fun t ht => ?_)
  change cf M (pl ![(t : ℤ), b, c], 0) * W (pl ![(t : ℤ), b, c], 0) = _
  refine congrArg (fun u => u * W (pl ![(t : ℤ), b, c], 0)) ?_
  unfold cf
  have h1 : ((0 : Fin 3) = 0 ∧ (pl ![(t : ℤ), b, c] : Slice M) 0 = -1) ↔ t = k := by
    change ((0 : Fin 3) = 0 ∧ (((t : ℕ) : ℤ) : ZMod (M 0)) = -1) ↔ t = k
    rw [cast_neg_one (by omega)]
    omega
  exact if_congr h1 rfl rfl

omit [∀ i, NeZero (M i)] in
theorem wind_BM (b c : ℤ) : BM (wind (M := M) b c) :=
  ⟨continuous_a0.stronglyMeasurable.comp_measurable (hol_meas _ fun _ => measurable_pi_apply _), 1, fun _ => abs_a0_le _⟩

omit [∀ i, NeZero (M i)] in
theorem wind_le (b c : ℤ) (W : Space M) : |wind b c W| ≤ 1 := abs_a0_le _

/-- The line of `T` links in the first direction of the slice. -/
def ln (a : ℕ) (b c : ℤ) (T : ℕ) (W : Space M) : SU2 := hol T fun j => W (pl ![((a + j : ℕ) : ℤ), b, c], 0)

omit [∀ i, NeZero (M i)] in
theorem ln_meas (a : ℕ) (b c : ℤ) (T : ℕ) : Measurable (ln (M := M) a b c T) := hol_meas _ fun _ => measurable_pi_apply _

omit [∀ i, NeZero (M i)] in
theorem ln_flip {a T : ℕ} (h : a + T < M 0) (b c : ℤ) (W : Space M) : ln a b c T (flip W) = ln a b c T W :=
  hol_congr _ fun j hj => flip_away (t := a + j) rfl (by omega) W

/-- The kernel with charges at the places `(a, b, c)` and `(a', b, c)`. -/
abbrev qp (β : ℝ) (a a' : ℕ) (b c : ℤ) : Space M × Idx → Space M × Idx → ℝ :=
  qk β (pl ![((a : ℕ) : ℤ), b, c]) (pl ![((a' : ℕ) : ℤ), b, c])

/-- **The numerator of a loop** of `R` steps in the time and `T` links in the first direction of the slice. -/
theorem loop_gen (hβ : 0 ≤ β) {a T : ℕ} (ha : a + T < M 0) (b c : ℤ) (R n : ℕ) {q : ℝ} (hq : 0 ≤ q)
    (hT : TraceLe ((spm M).prod un) (half (qp (M := M) β a (a+T) b c) fl2 1) q) {N : ℕ} (hN : N = n + R + (n+1) + 0)
    {Φ : Field (sd (N+1) M) → ℝ} (hΦm : Measurable Φ) (hΦ : ∀ ω : ZMod (N+1) → Space M × Tim M, Φ (glueP ω) =
      lp (fun g : Tim M => g (pl ![((a : ℕ) : ℤ), b, c])) (fun g : Tim M => g (pl ![((a + T : ℕ) : ℤ), b, c])) (ln a b c T) R
        fun i => extF (m := N) ω (i + (n+1))) :
    |(∫ U, Φ U * Real.exp (-β * action false U) ∂links (sd (N+1) M)) +
        ∫ U, Φ U * Real.exp (-β * action true U) ∂links (sd (N+1) M)| ≤
      2 * (q^R * loop (spm M) (half (ker β) flip 1) (2*n)) := by
  have m₀ : Measurable fun g : Tim M => g (pl ![((a : ℕ) : ℤ), b, c]) := measurable_pi_apply _
  have m₁ : Measurable fun g : Tim M => g (pl ![((a + T : ℕ) : ℤ), b, c]) := measurable_pi_apply _
  have mB := ln_meas (M := M) a b c T
  have hB : ∀ W : Space M, ln a b c T (flip W) = ln a b c T W := ln_flip ha b c
  refine box_form hβ (lp_BM (Ω := Space M) (Γ := Tim M) m₀ m₁ mB R) (a := 1) (fun _ => abs_a0_le _) (lp_dep R) (fun V => ?_)
    (fun φ hφ he => ?_) n hN hΦm hΦ
  · change a0 (hol R (fun t => (V t).2 _) * ln a b c T (flip (V R).1) * (hol R fun t => (V t).2 _)⁻¹ * (ln a b c T (flip (V 0).1))⁻¹) = _
    rw [hB, hB]; rfl
  · refine form_lp_le (stepw_good hβ) m₀ m₁ mB (qk_good hβ) fl2_mp fl2_fl2 qk_flip hq hT hφ (fun p => ?_) R
    change co (ln a b c T (flip p.1)) p.2 * φ (flip p.1) = _
    rw [hB, he]; rfl

/-- An integral over a box as an integral over the slices and the links between them. -/
theorem int_glue (b : Bool) {N : ℕ} {Φ : Field (sd (N+1) M) → ℝ} (hΦm : Measurable Φ) :
    ∫ U, Φ U * Real.exp (-β * action b U) ∂links (sd (N+1) M) =
      ∫ ω : Fin (N+1) → Space M × Tim M, (∏ s : Fin N, stepw β (ω s.castSucc) (ω s.succ).1) *
        (stepw β (ω (Fin.last N)) (if b = true then flip (ω 0).1 else (ω 0).1) * Φ (glueP (n := N+1) ω))
        ∂(Measure.pi fun _ => (spm M).prod (tmm M)) := by
  have hcont : Continuous fun U : Field (sd (N+1) M) => Real.exp (-β * action b U) :=
    Real.continuous_exp.comp (continuous_const.mul (continuous_action b))
  have hm : StronglyMeasurable fun U : Field (sd (N+1) M) => Φ U * Real.exp (-β * action b U) :=
    hΦm.stronglyMeasurable.mul hcont.stronglyMeasurable
  rw [← (glueP_mp (n := N+1) (M := M)).map_eq, integral_map glueP_cont.measurable.aemeasurable hm.aestronglyMeasurable]
  refine integral_congr_ae (Eventually.of_forall fun ω => ?_)
  change Φ (glueP ω) * Real.exp (-β * action b (glueP ω)) = _
  rw [weight_split, prod_split]
  ring

/-- **The traces of the even part of the kernel with charges**: two lines that wind around the time direction. -/
theorem trace_gen (hβ : 0 ≤ β) (s₀ s₁ : Slice M) (m : ℕ) {Φ : Field (sd (m+1+1) M) → ℝ} (hΦm : Measurable Φ)
    (hΦ : ∀ ω : ZMod (m+1+1) → Space M × Tim M, Φ (glueP ω) =
      clo (fun g : Tim M => g s₀) (fun g : Tim M => g s₁) (m+2) (extF (m := m+1) ω)) :
    loop ((spm M).prod un) (half (qk β s₀ s₁) fl2 1) m =
      4 * ((∫ U, Φ U * Real.exp (-β * action false U) ∂links (sd (m+1+1) M)) +
        ∫ U, Φ U * Real.exp (-β * action true U) ∂links (sd (m+1+1) M)) := by
  have key : ∀ b : Bool, ∫ r, (op ((spm M).prod un) (qk β s₀ s₁))^[m+1]
      (fun p => qk β s₀ s₁ p ((if b = true then flip r.1 else r.1), r.2)) r ∂((spm M).prod un) =
        8 * ∫ U, Φ U * Real.exp (-β * action b U) ∂links (sd (m+1+1) M) := by
    intro b
    have hfm : Measurable fun u : Space M => if b = true then flip u else u := by
      cases b
      · exact measurable_id
      · exact flip_mp.measurable
    refine (closed_charge (μ := spm M) (γ := tmm M) (e₀ := fun g : Tim M => g s₀) (e₁ := fun g : Tim M => g s₁) (stepw_good hβ)
      (measurable_pi_apply s₀) (measurable_pi_apply s₁) hfm m).trans ?_
    rw [int_glue b hΦm, ← integral_const_mul]
    refine integral_congr_ae (Eventually.of_forall fun ω => ?_)
    change _ = 8 * ((∏ s : Fin (m+1), stepw β (ω s.castSucc) (ω s.succ).1) * (_ * Φ (glueP (n := m+1+1) ω)))
    rw [hΦ ω]
    ring
  have k0 := key false
  have k1 := key true
  simp only [Bool.false_eq_true, if_false] at k0
  simp only [if_true] at k1
  have h0 : loop ((spm M).prod un) (qk β s₀ s₁) m = _ := k0
  have h1 : ∫ r, (op ((spm M).prod un) (qk β s₀ s₁))^[m+1] (fun p => qk β s₀ s₁ p (fl2 r)) r ∂((spm M).prod un) = _ := k1
  rw [loop_half (qk_good hβ) fl2_mp fl2_fl2 qk_flip (Or.inl rfl) m, h0, h1]
  ring

/-- **A pair of odd functions.** -/
theorem pair_gen (hβ : 0 ≤ β) {q : ℝ} (hq : 0 ≤ q) (hT : TraceLe (spm M) (half (ker β) flip (-1)) q) (b c : ℤ) (T n : ℕ) {N : ℕ}
    (hN : N = n + T + (n+1) + 0) {Φ : Field (sd (N+1) M) → ℝ} (hΦm : Measurable Φ)
    (hΦ : ∀ ω : ZMod (N+1) → Space M × Tim M, Φ (glueP ω) = pp (wind b c) T fun i => extF (m := N) ω (i + (n+1))) :
    |(∫ U, Φ U * Real.exp (-β * action false U) ∂links (sd (N+1) M)) +
        ∫ U, Φ U * Real.exp (-β * action true U) ∂links (sd (N+1) M)| ≤
      2 * (q^T * loop (spm M) (half (ker β) flip 1) (2*n)) := by
  have hp := wind_BM (M := M) b c
  refine box_form hβ (pp_BM (Ω := Space M) (Γ := Tim M) hp T) (a := 1) (fun V => ?_) (pp_dep T) (fun V => ?_) (fun φ hφ he => ?_) n hN hΦm hΦ
  · change |wind b c (V 0).1 * wind b c (V T).1| ≤ 1
    rw [abs_mul]
    calc _ ≤ 1 * 1 := mul_le_mul (wind_le _ _ _) (wind_le _ _ _) (abs_nonneg _) zero_le_one
      _ = 1 := one_mul 1
  · change wind b c (flip (V 0).1) * wind b c (flip (V T).1) = wind b c (V 0).1 * wind b c (V T).1
    rw [wind_flip, wind_flip]; ring
  · exact form_pp_le (stepw_good hβ) kr_stepw (ker_good hβ) flip_mp flip_flip ker_flip hq hT hp (wind_le b c) (wind_flip b c) hφ he T
end Box
end YMR110x.Loop
#print axioms YMR110x.Loop.loop_gen
#print axioms YMR110x.Loop.trace_gen
#print axioms YMR110x.Loop.pair_gen
