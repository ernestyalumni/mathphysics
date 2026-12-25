import LoopTurn
import InfiniteDecay
import TensionCheck
/-!
# YM-R110yc: the area law for the Wilson loops of the long plane

* `trace_odd`: the traces of the odd sector, by its largest eigenvalue;
* `q_bound`, `ratio_num`: the numbers;
* **`loop_scale`**: at the scale `M = 2 ^ j * (3 l)` the expectation of the loop with `R × T` links on the box `(2 M + R + 2, 2 M + T + 2)` is
  at most `exp (-(σ R T) + R (4 + 2 T) / (2 M))` up to a factor that goes to 1;
* **`area_law`**, `box_loops : BoxLoops`: the limit `j → ∞`.

The argument in words.  `Q` is the transfer matrix on the circle `y` with two static charges at the distance `T`; `q` bounds its even part.  The
loop is a matrix element of `Q ^ R`, so its expectation is at most `(q / a₀(y)) ^ R`, `a₀(y)` the largest eigenvalue without charges.  The trace
of `Q ^ x` is the integral of two lines around the direction 0; read in the direction 1 it has the odd sector on the circle `x` for `T` steps,
so it is at most `8 a₁(x) ^ T` times a partition function.  With `x` of the size of `y` the partition functions cancel up to a constant, and
`q / a₀(y) ≤ exp (-(σ T) + (4 + 2 T) / x)`.
-/
set_option autoImplicit false
set_option maxHeartbeats 1600000
noncomputable section
namespace OnePage
open MeasureTheory Filter Topology
open YMR110x (spm ker ker0 loop half flip exc uu)
open YMR110x.Win YMR110x.Loop

variable {l : ℕ} {β σ : ℝ}

/-- The traces of the odd sector, by its largest eigenvalue. -/
theorem trace_odd [NeZero l] {x : ℕ} [NeZero x] (hβ : 0 ≤ β) {ι : Type} {lam : ι → ℝ} {top : ι}
    (hr : YMR110x.Reads (YMR110x.Abox l (-1) β) x lam top) : TraceLe (spm ![x, l, l]) (half (ker β) flip (-1)) (lam top) := by
  refine Or.inr ⟨1 + exc lam top 2, fun m => ?_⟩
  have h4 : YMR110x.Abox l (-1) β (m+2) x = loop (spm ![x, l, l]) (half (ker β) flip (-1)) m := by
    rw [YMR110x.Abox_eq, YMR110x.loop_half (YMR110x.ker_good (M := ![x, l, l]) hβ) YMR110x.flip_mp YMR110x.flip_flip YMR110x.ker_flip
      (Or.inr rfl) m, YMR110x.Z_sd, YMR110x.Z_sd, YMR110x.Z_slices hβ, YMR110x.Z_slices hβ]; rfl
  rw [← h4, hr.2 (m+2) (by omega), YMR110x.tr_eq hr.1 (by omega), mul_comm]
  have h5 := YMR110x.exc_anti hr.1 (t := 2) (t' := m+2) le_rfl (by omega)
  exact mul_le_mul_of_nonneg_right (by linarith) (pow_pos hr.1.top_pos (m+2)).le

/-! ### The numbers -/

theorem exp_four : (32:ℝ) ≤ Real.exp 4 := by
  have h1 : Real.exp 4 = Real.exp 1 ^ 4 := by rw [← Real.exp_nat_mul]; norm_num
  have h2 : (2.7:ℝ) ≤ Real.exp 1 := by linarith [Real.exp_one_gt_d9]
  rw [h1]
  calc (32:ℝ) ≤ 2.7 ^ 4 := by norm_num
    _ ≤ Real.exp 1 ^ 4 := pow_le_pow_left₀ (by norm_num) h2 4

/-- The bound for `q`: `a`, `a₁` are the largest eigenvalues of the even and of the odd sector on the circle `x`, `κ` the one of the even sector
on the circle `k + T`. -/
theorem q_bound {q κ a a₁ e1 e2 e3 : ℝ} {x T k : ℕ} (hx : 0 < x) (hq : 0 ≤ q) (hκ : 0 < κ) (h0 : 0 < a) (h1 : 0 < a₁) (he0 : 0 ≤ e1)
    (he1 : e1 ≤ 1) (he2 : e2 ≤ 1) (he3 : 0 ≤ e3) (hqx : q^x ≤ 8 * (a₁^T * (a^k * (1 + e1))))
    (hs : κ^x * (1 + e2) = a^(k+T) * (1 + e3)) (hl : σ * x - 11/8 ≤ Real.log (a / a₁)) :
    q ≤ κ * Real.exp ((4 + 2*T) / x - σ*T) := by
  have hx' : (0:ℝ) < x := Nat.cast_pos.2 hx
  have h3 : a₁ ≤ a * Real.exp (11/8 - σ * x) := by
    have h := Real.exp_le_exp.2 hl
    rw [Real.exp_log (div_pos h0 h1), le_div_iff₀ h1] at h
    calc a₁ = Real.exp (σ * x - 11/8) * a₁ * Real.exp (11/8 - σ * x) := by
          rw [mul_comm (Real.exp _) a₁, mul_assoc, ← Real.exp_add, show σ * x - 11/8 + (11/8 - σ * x) = 0 by ring, Real.exp_zero, mul_one]
      _ ≤ a * Real.exp (11/8 - σ * x) := mul_le_mul_of_nonneg_right h (Real.exp_pos _).le
  have h4 : a₁^T ≤ a^T * Real.exp (T * (11/8 - σ * x)) := by
    calc a₁^T ≤ (a * Real.exp (11/8 - σ * x))^T := pow_le_pow_left₀ h1.le h3 T
      _ = _ := by rw [mul_pow, ← Real.exp_nat_mul]
  have pa := pow_pos h0 (k+T)
  have pk := pow_pos hκ x
  have h5 : a^(k+T) ≤ 2 * κ^x := by nlinarith
  have hE := Real.exp_pos (T * (11/8 - σ * x))
  have h6 : q^x ≤ 32 * κ^x * Real.exp (T * (11/8 - σ * x)) := by
    have p1 : a₁^T * (a^k * (1 + e1)) ≤ a^T * Real.exp (T * (11/8 - σ * x)) * (a^k * 2) :=
      mul_le_mul h4 (mul_le_mul_of_nonneg_left (by linarith) (pow_pos h0 k).le) (mul_nonneg (pow_pos h0 k).le (by linarith))
        (mul_nonneg (pow_pos h0 T).le hE.le)
    have p2 : a^T * Real.exp (T * (11/8 - σ * x)) * (a^k * 2) = 2 * Real.exp (T * (11/8 - σ * x)) * a^(k+T) := by rw [pow_add]; ring
    have p3 := mul_le_mul_of_nonneg_left h5 (mul_pos two_pos hE).le
    nlinarith
  have h8 : q^x ≤ (κ * Real.exp ((4 + 2*T) / x - σ*T))^x := by
    rw [mul_pow, ← Real.exp_nat_mul]
    have e1 : (x:ℝ) * ((4 + 2*T) / x - σ*T) = 4 + 2*T - σ * x * T := by field_simp
    have e2 : Real.exp (4 + 2*T - σ * x * T) = Real.exp 4 * Real.exp (5/8 * T) * Real.exp (T * (11/8 - σ * x)) := by
      rw [← Real.exp_add, ← Real.exp_add]; congr 1; ring
    have e3 : (1:ℝ) ≤ Real.exp (5/8 * T) := Real.one_le_exp (by positivity)
    have e4 : (32:ℝ) ≤ Real.exp 4 * Real.exp (5/8 * T) := by nlinarith [exp_four, Real.exp_pos 4]
    rw [e1, e2]
    calc q^x ≤ κ^x * (32 * Real.exp (T * (11/8 - σ * x))) := by linarith
      _ ≤ κ^x * (Real.exp 4 * Real.exp (5/8 * T) * Real.exp (T * (11/8 - σ * x))) :=
        mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right e4 hE.le) pk.le
  exact (pow_le_pow_iff_left₀ hq (mul_nonneg hκ.le (Real.exp_pos _).le) hx.ne').1 h8

theorem ratio_num {q κ t f1 f2 : ℝ} (hq : 0 ≤ q) (hκ : 0 < κ) (h : q ≤ κ * Real.exp t) (hf1 : 0 ≤ f1) (hf2 : 0 ≤ f2) (k R : ℕ) :
    q^R * (κ^k * (1 + f1)) / (κ^(k+R) * (1 + f2)) ≤ Real.exp (R * t) * (1 + f1) := by
  have h1 : 0 < κ^(k+R) * (1 + f2) := mul_pos (pow_pos hκ _) (by linarith)
  have h2 : 0 ≤ κ^k * (1 + f1) := mul_nonneg (pow_pos hκ _).le (by linarith)
  have h3 : 0 ≤ Real.exp (R * t) * (1 + f1) := mul_nonneg (Real.exp_pos _).le (by linarith)
  rw [div_le_iff₀ h1]
  calc q^R * (κ^k * (1 + f1)) ≤ (κ * Real.exp t)^R * (κ^k * (1 + f1)) := mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hq h R) h2
    _ = Real.exp (R * t) * (1 + f1) * (κ^(k+R) * 1) := by rw [mul_pow, ← Real.exp_nat_mul, pow_add]; ring
    _ ≤ Real.exp (R * t) * (1 + f1) * (κ^(k+R) * (1 + f2)) :=
      mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (by linarith) (pow_pos hκ _).le) h3

/-! ### One scale -/

/-- **The loop on a box of the scale `M = 2 ^ j * (3 l)`.** -/
theorem loop_scale (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) (hσ : TensionBox l β σ) (b c : ℤ) (R T : ℕ) {j M : ℕ}
    (hM : M = 2^j * (3*l)) (hj : T + 2 ≤ 2*M) :
    |state l β (2*M+R+2) (2*M+T+2) (fun U => lw 0 b c R T (unwrap U))| ≤
      Real.exp (R * ((4 + 2*T) / ((2*M : ℕ) : ℝ) - σ*T)) * (1 + 11/24 * uu j) := by
  haveI : NeZero l := ⟨hl⟩
  have hl1 : 1 ≤ l := Nat.one_le_iff_ne_zero.2 hl
  have hM3 : 3*l ≤ M := by rw [hM]; exact Nat.le_mul_of_pos_left _ (pow_pos two_pos j)
  obtain ⟨hS, hk⟩ := strip_of_box hl hβ hbox (Or.inl rfl)
  obtain ⟨hS1, -⟩ := strip_of_box hl hβ hbox (Or.inr rfl)
  obtain ⟨m, hm⟩ : ∃ m, 2*M = m+2 := ⟨2*M-2, by omega⟩
  obtain ⟨ι₀, a₀, t₀, r₀⟩ := hS.spec (m+2) (by omega)
  obtain ⟨ι₁, a₁, t₁, r₁⟩ := hS1.spec (m+2) (by omega)
  obtain ⟨κ₀, b₀, u₀, v₀⟩ := hS.spec (2*M+T+2) (by omega)
  -- the small numbers
  have hu : 0 < uu j := YMR110x.uu_pos j
  have hu1 : 11/24 * uu j ≤ 1 := by linarith [YMR110x.uu_le j]
  have x1 : exc a₀ t₀ M ≤ 11/24 * uu j := by
    rw [hM]; exact YMR110x.exc_between hS hl1 hk j (by rw [← hM]; omega) (by rw [← hM]; omega) r₀
  have x2 : exc b₀ u₀ M ≤ 11/24 * uu j := by
    rw [hM]; exact YMR110x.exc_between hS hl1 hk j (by rw [← hM]; omega) (by rw [← hM]; omega) v₀
  have e1 : exc a₀ t₀ (2*M+2) ≤ 11/24 * uu j := (YMR110x.exc_anti r₀.1 (by omega) (by omega)).trans x1
  have e2 : exc b₀ u₀ (m+2) ≤ 11/24 * uu j := (YMR110x.exc_anti v₀.1 (by omega) (by omega)).trans x2
  have f1 : exc b₀ u₀ (2*M+2) ≤ 11/24 * uu j := (YMR110x.exc_anti v₀.1 (by omega) (by omega)).trans x2
  -- the partition functions
  have z1 : loop (spm ![m+2, l, l]) (ker0 (m+2) l β) (2*M) = a₀ t₀ ^ (2*M+2) * (1 + exc a₀ t₀ (2*M+2)) := by
    rw [← box_loop hβ, r₀.2 _ (by omega), YMR110x.tr_eq r₀.1 (by omega)]
  have z2 : b₀ u₀ ^ (m+2) * (1 + exc b₀ u₀ (m+2)) = a₀ t₀ ^ (2*M+2+T) * (1 + exc a₀ t₀ (2*M+T+2)) := by
    rw [show 2*M+2+T = 2*M+T+2 by omega, ← YMR110x.tr_eq v₀.1 (by omega), ← YMR110x.tr_eq r₀.1 (by omega), ← v₀.2 _ (by omega),
      ← r₀.2 _ (by omega)]
    exact hS.symm _ _ (by omega) (by omega)
  have z3 : loop (spm ![2*M+T+2, l, l]) (ker0 (2*M+T+2) l β) (2*M) = b₀ u₀ ^ (2*M+2) * (1 + exc b₀ u₀ (2*M+2)) := by
    rw [← box_loop hβ, v₀.2 _ (by omega), YMR110x.tr_eq v₀.1 (by omega)]
  have z4 : loop (spm ![2*M+T+2, l, l]) (ker0 (2*M+T+2) l β) (2*M+R) = b₀ u₀ ^ (2*M+2+R) * (1 + exc b₀ u₀ (2*M+R+2)) := by
    rw [← box_loop hβ, v₀.2 _ (by omega), YMR110x.tr_eq v₀.1 (by omega), show 2*M+2+R = 2*M+R+2 by omega]
  -- the string tension on the circle `m + 2`
  have hs : σ * ((m+2 : ℕ) : ℝ) - 11/8 ≤ Real.log (a₀ t₀ / a₁ t₁) := by
    have h := (hσ (m+2) (by omega)).2 ι₀ ι₁ a₀ t₀ a₁ t₁ ((reads_iff _ _ _ _).2 r₀) ((reads_iff _ _ _ _).2 r₁)
    have hp : (1:ℝ) ≤ ((m+2 : ℕ) : ℝ) := by exact_mod_cast (by omega : 1 ≤ m+2)
    have h2 : 11/8 * Real.exp (-(((m+2 : ℕ) : ℝ) / l)) / ((m+2 : ℕ) : ℝ) ≤ 11/8 := by
      rw [div_le_iff₀ (by linarith)]
      have h3 : Real.exp (-(((m+2 : ℕ) : ℝ) / l)) ≤ 1 := Real.exp_le_one_iff.2 (neg_nonpos.2 (by positivity))
      nlinarith
    linarith [(abs_le.1 h).1]
  -- the number `q`
  have hB : 0 ≤ 8 * (a₁ t₁ ^ T * loop (spm ![m+2, l, l]) (ker0 (m+2) l β) (2*M)) := by
    rw [z1]
    exact mul_nonneg (by norm_num) (mul_nonneg (pow_pos r₁.1.top_pos T).le
      (mul_nonneg (pow_pos r₀.1.top_pos _).le (by linarith [YMR110x.exc_nonneg r₀.1 (2*M+2)])))
  obtain ⟨q, hq, hqx⟩ : ∃ q : ℝ, 0 ≤ q ∧ q^(m+2) = 8 * (a₁ t₁ ^ T * loop (spm ![m+2, l, l]) (ker0 (m+2) l β) (2*M)) :=
    ⟨_, Real.rpow_nonneg hB _, Real.rpow_inv_natCast_pow hB (Nat.succ_ne_zero (m+1))⟩
  have hT : TraceLe ((spm ![2*M+T+2, l, l]).prod un) (half (qp (M := ![2*M+T+2, l, l]) β (M+1) (M+1+T) b c) fl2 1) q :=
    Or.inl ⟨m, by rw [hqx]; exact trace_le hβ b c m M T rfl r₁.1.top_pos.le (trace_odd hβ r₁)⟩
  have hmain := loop_state (y := 2*M+T+2) hβ (a := M+1) (T := T) (by omega) b c R M hq hT
  rw [z3, z4] at hmain
  have hqb := q_bound (σ := σ) (x := m+2) (T := T) (k := 2*M+2) (by omega) hq v₀.1.top_pos r₀.1.top_pos r₁.1.top_pos
    (YMR110x.exc_nonneg r₀.1 _) (e1.trans hu1) (e2.trans hu1) (YMR110x.exc_nonneg r₀.1 _) (by rw [hqx, z1]) z2 hs
  refine hmain.trans ((ratio_num hq v₀.1.top_pos hqb (YMR110x.exc_nonneg v₀.1 _) (YMR110x.exc_nonneg v₀.1 _) (2*M+2) R).trans ?_)
  have e3 : ((2*M : ℕ) : ℝ) = ((m+2 : ℕ) : ℝ) := by rw [hm]
  rw [e3]
  exact mul_le_mul_of_nonneg_left (by linarith) (Real.exp_pos _).le

/-! ### The limit -/

theorem uu_lim : Tendsto uu atTop (𝓝 0) := by
  have h := (tendsto_pow_atTop_nhds_zero_of_lt_one (r := (1/49 : ℝ)) (by norm_num) (by norm_num)).const_mul (uu 0)
  rw [mul_zero] at h
  refine squeeze_zero (fun j => (YMR110x.uu_pos j).le) (fun j => ?_) h
  have h1 := YMR110x.uu_add 0 j
  rwa [Nat.zero_add] at h1

/-- **The area law for the Wilson loops of the long plane.** -/
theorem area_law (hl : l ≠ 0) (hβ : 0 ≤ β) (hbox : OneBox l β) (hσ : TensionBox l β σ) {μ : Measure ZField} (hμ : PlaneState l β μ) :
    AreaLaw μ σ := by
  intro z R T
  have hl0 : (0:ℝ) < l := Nat.cast_pos.2 (Nat.pos_of_ne_zero hl)
  have hl1 : 1 ≤ l := Nat.one_le_iff_ne_zero.2 hl
  -- the loop at the origin
  have hI : ∫ U, wloop z R T U ∂μ = ∫ U, lw 0 (z 2) (z 3) R T U ∂μ := by
    have h2 := integral_map (μ := μ) (move_meas (z 0) (z 1)).aemeasurable
      (lw_meas 0 (z 2) (z 3) R T).stronglyMeasurable.aestronglyMeasurable
    rw [hμ.inv] at h2
    rw [h2]
    exact integral_congr_ae (Eventually.of_forall fun U => wloop_lw z R T U)
  rw [hI]
  have hon : On R T (lw 0 (z 2) (z 3) R T) := by
    have h := lw_on 0 (z 2) (z 3) R T
    rwa [Nat.zero_add] at h
  -- the bound at the scale `j`
  have hM : ∀ j : ℕ, j ≤ 2^j * (3*l) := fun j =>
    (Nat.lt_two_pow_self (n := j)).le.trans (Nat.le_mul_of_pos_right _ (by omega))
  have hM2 : ∀ j : ℕ, 3*l ≤ 2^j * (3*l) := fun j => Nat.le_mul_of_pos_left _ (pow_pos two_pos j)
  have hb : ∀ᶠ j : ℕ in atTop, |∫ U, lw 0 (z 2) (z 3) R T U ∂μ| ≤
      3 * Real.exp (-(13/40/l * ((2 * (2^j * (3*l)) : ℕ) : ℝ))) +
        Real.exp (R * ((4 + 2*T) / ((2 * (2^j * (3*l)) : ℕ) : ℝ) - σ*T)) * (1 + 11/24 * uu j) := by
    filter_upwards [eventually_ge_atTop (2*R + 2*T + 2)] with j hj
    have j1 := hM j
    have j2 := hM2 j
    have h1 := hμ.limit R T (lw 0 (z 2) (z 3) R T) 1 (lw_meas _ _ _ _ _) (lw_le _ _ _ _ _) hon (2 * (2^j * (3*l)) + R + 2)
      (2 * (2^j * (3*l)) + T + 2) (by omega) (by omega)
    have h2 := loop_scale hl hβ hbox hσ (z 2) (z 3) R T (j := j) rfl (by omega)
    have h3 : 3 * 1 * Real.exp (-(13/40) * ((min (2 * (2^j * (3*l)) + R + 2) (2 * (2^j * (3*l)) + T + 2) : ℕ) : ℝ) / l) ≤
        3 * Real.exp (-(13/40/l * ((2 * (2^j * (3*l)) : ℕ) : ℝ))) := by
      rw [mul_one]
      refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) (by norm_num)
      have h4 : ((2 * (2^j * (3*l)) : ℕ) : ℝ) ≤ ((min (2 * (2^j * (3*l)) + R + 2) (2 * (2^j * (3*l)) + T + 2) : ℕ) : ℝ) :=
        Nat.cast_le.2 (by omega)
      have h5 : (0:ℝ) ≤ 13/40/l := by positivity
      have h6 := mul_le_mul_of_nonneg_left h4 h5
      have h7 : ∀ u : ℝ, -(13/40) * u / l = -(13/40/l * u) := fun u => by ring
      rw [h7]
      linarith
    have h4 := abs_sub_abs_le_abs_sub (∫ U, lw 0 (z 2) (z 3) R T U ∂μ)
      (state l β (2 * (2^j * (3*l)) + R + 2) (2 * (2^j * (3*l)) + T + 2) fun U => lw 0 (z 2) (z 3) R T (unwrap U))
    rw [abs_sub_comm] at h4
    linarith
  -- the limit
  have t0 : Tendsto (fun j : ℕ => ((2 * (2^j * (3*l)) : ℕ) : ℝ)) atTop atTop :=
    tendsto_natCast_atTop_atTop.comp (tendsto_atTop_mono (fun j => (hM j).trans (by omega)) tendsto_id)
  have t1 : Tendsto (fun j : ℕ => Real.exp (-(13/40/l * ((2 * (2^j * (3*l)) : ℕ) : ℝ)))) atTop (𝓝 0) :=
    Real.tendsto_exp_neg_atTop_nhds_zero.comp (t0.const_mul_atTop (by positivity))
  have t2 : Tendsto (fun j : ℕ => (4 + 2*(T:ℝ)) / ((2 * (2^j * (3*l)) : ℕ) : ℝ)) atTop (𝓝 0) := tendsto_const_nhds.div_atTop t0
  have t3 : Tendsto (fun j : ℕ => Real.exp (R * ((4 + 2*(T:ℝ)) / ((2 * (2^j * (3*l)) : ℕ) : ℝ) - σ*T))) atTop
      (𝓝 (Real.exp (R * (0 - σ*T)))) := (Real.continuous_exp.tendsto _).comp ((t2.sub_const _).const_mul _)
  have t4 := (t1.const_mul 3).add (t3.mul ((uu_lim.const_mul (11/24)).const_add 1))
  have e : 3 * 0 + Real.exp (R * (0 - σ*T)) * (1 + 11/24 * 0) = Real.exp (-(σ * (R * T))) := by
    rw [show (R:ℝ) * (0 - σ*T) = -(σ * (R * T)) by ring]; ring
  rw [e] at t4
  exact ge_of_tendsto t4 hb

/-- **From the energy of the electric flux to the Wilson loops**, the statement of the page. -/
theorem box_loops : BoxLoops := fun _ _ _ _ hl hβ hbox hσ hμ => area_law hl hβ hbox hσ hμ
end OnePage
#print axioms OnePage.box_loops
