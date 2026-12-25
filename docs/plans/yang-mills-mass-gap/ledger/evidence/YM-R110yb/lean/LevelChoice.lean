import RareNumbers
import PairCoarse
/-!
# YM-R110yb, part 6: the choice of the level

`x = bar`, `b_m = x + s log d_m` the inverse coupling of level `m`, `n_m = p d_m` the side of its lattice, `mm b = exp ((log log b)²)`.  The
level is the first one with `2 P √b_m ≤ n_m² mm b_m`.

* `mm_mono`, `mm_double`: `mm b' ≤ e² mm b` for `b ≤ b' ≤ 2 b`;  `ev_mm_small`: `mm x ≤ x^(1/8)` for large `x`;
* `level_core`: the numbers.  One step of the first stage multiplies `n²` by `L²` and `mm b` by at most `e²`, so at the first level with the
  inequality one has `n_m² mm b_m ≤ B √b_m` with `B = 2 e² P L²`, and `x^(1/8) ≤ n_m ≤ x^(1/4)`;
* **`level_choice`**: the same for a history whose first stage lasts at least up to the scale `2 log x`; all block factors up to this level are
  `L`, and the step from level `m + 1` to level `m` still belongs to the first stage.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Rare
open Filter
open Real (exp log exp_pos log_nonneg log_le_log)
open YMR110x (mm)

theorem mm_one (b : ℝ) : 1 ≤ mm b := Real.one_le_exp (sq_nonneg _)

theorem one_le_log {a : ℝ} (ha : exp 1 ≤ a) : 1 ≤ log a := by
  rw [← Real.log_exp 1]; exact log_le_log (exp_pos 1) ha

theorem mm_mono {a b : ℝ} (ha : exp 1 ≤ a) (h : a ≤ b) : mm a ≤ mm b := by
  have a0 : 0 < a := (exp_pos 1).trans_le ha
  have t1 := one_le_log ha
  have t2 : log a ≤ log b := log_le_log a0 h
  exact Real.exp_le_exp.2 (pow_le_pow_left₀ (log_nonneg t1) (log_le_log (by linarith) t2) 2)

/-- `mm` grows slowly. -/
theorem mm_double {b b' : ℝ} (hb : exp 1 ≤ b) (h1 : b ≤ b') (h2 : b' ≤ 2 * b) : mm b' ≤ exp 2 * mm b := by
  have b0 : 0 < b := (exp_pos 1).trans_le hb
  obtain ⟨t, ht⟩ : ∃ t : ℝ, t = log b := ⟨_, rfl⟩
  have t1 : 1 ≤ t := by rw [ht]; exact one_le_log hb
  have t0 : 0 < t := by linarith
  have t2 : t ≤ log b' := by rw [ht]; exact log_le_log b0 h1
  have t3 : log b' ≤ t + 7/10 := by
    have a1 := log_le_log (b0.trans_le h1) h2
    rw [Real.log_mul two_ne_zero b0.ne', ← ht] at a1
    have a2 := Real.log_two_lt_d9
    linarith
  obtain ⟨u, hu⟩ : ∃ u : ℝ, u = log t := ⟨_, rfl⟩
  have u0 : 0 ≤ u := by rw [hu]; exact log_nonneg t1
  have u1 : u ≤ t := by rw [hu]; linarith [Real.log_le_sub_one_of_pos t0]
  obtain ⟨r, hr⟩ : ∃ r : ℝ, r = 7/10 / t := ⟨_, rfl⟩
  have r0 : 0 ≤ r := by rw [hr]; positivity
  have r1 : r ≤ 7/10 := by rw [hr]; exact div_le_self (by norm_num) t1
  have r2 : r * t = 7/10 := by rw [hr]; exact div_mul_cancel₀ _ t0.ne'
  have v1 : log (log b') ≤ u + r := by
    have a1 : t + 7/10 = t * (1 + r) := by rw [mul_add, mul_one, mul_comm t r, r2]
    calc log (log b') ≤ log (t * (1 + r)) := log_le_log (by linarith) (by rw [← a1]; exact t3)
      _ = u + log (1 + r) := by rw [Real.log_mul t0.ne' (show (1 + r) ≠ 0 by linarith), ← hu]
      _ ≤ u + r := by linarith [Real.log_le_sub_one_of_pos (show 0 < 1 + r by linarith)]
  have v0 : 0 ≤ log (log b') := log_nonneg (by linarith)
  have v2 : log (log b') ^ 2 ≤ 2 + u ^ 2 := by
    have a1 : log (log b') ^ 2 ≤ (u + r) ^ 2 := pow_le_pow_left₀ v0 v1 2
    have a2 : u * r ≤ 7/10 := by
      calc u * r ≤ t * r := mul_le_mul_of_nonneg_right u1 r0
        _ = 7/10 := by rw [mul_comm, r2]
    have a3 : r * r ≤ 7/10 * (7/10) := mul_le_mul r1 r1 r0 (by norm_num)
    have a4 : (u + r) ^ 2 = u ^ 2 + 2 * (u * r) + r * r := by ring
    linarith
  unfold mm
  rw [← Real.exp_add, ← ht, ← hu]
  exact Real.exp_le_exp.2 v2

theorem ev_mm_small : ∀ᶠ x : ℝ in atTop, mm x ≤ x ^ (1/8 : ℝ) := by
  have h := ((Real.isLittleO_pow_log_id_atTop (n := 2)).comp_tendsto Real.tendsto_log_atTop).def (show (0:ℝ) < 1/8 by norm_num)
  filter_upwards [h, eventually_gt_atTop (1:ℝ)] with x hx h1
  have x0 : 0 < x := by linarith
  have l0 : 0 < log x := Real.log_pos h1
  simp only [Function.comp_apply, id_eq] at hx
  rw [Real.norm_of_nonneg (sq_nonneg _), Real.norm_of_nonneg l0.le] at hx
  rw [Real.rpow_def_of_pos x0]
  unfold mm
  exact Real.exp_le_exp.2 (by linarith)

/-- **The numbers behind the choice of the level.** -/
theorem level_core {s P Lr : ℝ} (Cq : ℝ) (q : ℕ) (hs : 0 ≤ s) (hP : 1 ≤ P) (hL : 1 ≤ Lr) :
    ∃ B x₁ : ℝ, 0 ≤ B ∧ ∀ x : ℝ, x₁ ≤ x → ∀ (p : ℝ) (d b : ℕ → ℝ), 1 ≤ p → p ≤ Cq * log x ^ q → d 0 = 1 → (∀ m, (3:ℝ)^m ≤ d m) →
      (∀ m, b m = x + s * log (d m)) → (∀ m, d m < x → d (m+1) = d m * Lr) →
      ∃ m, d m < x ^ 2 ∧ 2 * P * √(b m) ≤ (p * d m) ^ 2 * mm (b m) ∧ (p * d m) ^ 2 * mm (b m) ≤ B * √(b m) ∧
        x ^ (1/8 : ℝ) ≤ p * d m ∧ p * d m ≤ x ^ (1/4 : ℝ) ∧ (p * d m) ^ 4 ≤ x := by
  obtain ⟨B, hB⟩ : ∃ B : ℝ, B = 2 * P * Lr ^ 2 * exp 2 := ⟨_, rfl⟩
  have B0 : 0 < B := by rw [hB]; positivity
  have ev : ∀ᶠ x : ℝ in atTop, (exp 1 ≤ x ∧ 2 * P * (1 + s) ≤ x ∧ Lr ≤ x ∧ s * log Lr ≤ x) ∧ s * 2 * log x ^ 1 < x ^ (1/8 : ℝ) ∧
      Cq * log x ^ q < x ^ (1/8 : ℝ) ∧ mm x ≤ x ^ (1/8 : ℝ) ∧ 2 * B + 0 * log x + log x ^ 0 ≤ 1 * √(mm x) ∧ exp 2 ≤ x ^ (1/8 : ℝ) :=
    ((eventually_ge_atTop _).and ((eventually_ge_atTop _).and ((eventually_ge_atTop _).and (eventually_ge_atTop _)))).and
      ((ev_power (s * 2) 1).and ((ev_power Cq q).and (ev_mm_small.and ((ev_sqrt_mm (2 * B) 0 1 one_pos 0).and
        ((tendsto_rpow_atTop (show (0:ℝ) < 1/8 by norm_num)).eventually_ge_atTop _)))))
  obtain ⟨x₁, hx₁⟩ := eventually_atTop.1 ev
  refine ⟨B, x₁, B0.le, fun x hx p d b p1 p2 d0 d3 hb hstep => ?_⟩
  obtain ⟨⟨e1, e2, e3, e4⟩, e5, e6, e7, e8, e9⟩ := hx₁ x hx
  have x1 : 1 ≤ x := (Real.one_le_exp zero_le_one).trans e1
  have x0 : 0 < x := by linarith
  have d1 : ∀ m, 1 ≤ d m := fun m => (one_le_pow₀ (by norm_num)).trans (d3 m)
  have dp : ∀ m, 0 < d m := fun m => by linarith [d1 m]
  have dl : ∀ m, 0 ≤ log (d m) := fun m => log_nonneg (d1 m)
  have bx : ∀ m, x ≤ b m := fun m => by rw [hb]; linarith [mul_nonneg hs (dl m)]
  have b1 : ∀ m, 1 ≤ b m := fun m => x1.trans (bx m)
  have rt : ∀ y : ℝ, 1 ≤ y → √y ≤ y := fun y hy => by
    rw [Real.sqrt_le_left (by linarith)]
    nlinarith
  have pd : ∀ m, d m ^ 2 ≤ (p * d m) ^ 2 * mm (b m) := fun m => by
    have a1 : d m ≤ p * d m := le_mul_of_one_le_left (dp m).le p1
    have a2 : d m ^ 2 ≤ (p * d m) ^ 2 := pow_le_pow_left₀ (dp m).le a1 2
    exact a2.trans (le_mul_of_one_le_right (sq_nonneg _) (mm_one _))
  have ld : ∀ m, s * log (d m) ≤ s * d m := fun m =>
    mul_le_mul_of_nonneg_left (by linarith [Real.log_le_sub_one_of_pos (dp m)]) hs
  -- some level has the first inequality
  have hex : ∃ m, 2 * P * √(b m) ≤ (p * d m) ^ 2 * mm (b m) := by
    obtain ⟨m, hm⟩ := pow_unbounded_of_one_lt (2 * P * (x + s)) (show (1:ℝ) < 3 by norm_num)
    refine ⟨m, le_trans ?_ (pd m)⟩
    have a1 : b m ≤ (x + s) * d m := by
      have k3 : x ≤ x * d m := le_mul_of_one_le_right x0.le (d1 m)
      rw [hb, add_mul]
      linarith [ld m]
    calc 2 * P * √(b m) ≤ 2 * P * ((x + s) * d m) := mul_le_mul_of_nonneg_left ((rt _ (b1 m)).trans a1) (by linarith)
      _ = 2 * P * (x + s) * d m := by ring
      _ ≤ d m * d m := mul_le_mul_of_nonneg_right (hm.le.trans (d3 m)) (dp m).le
      _ = d m ^ 2 := (sq _).symm
  classical
  obtain ⟨m, hm, hmin⟩ : ∃ m, 2 * P * √(b m) ≤ (p * d m) ^ 2 * mm (b m) ∧
      ∀ j < m, ¬ (2 * P * √(b j) ≤ (p * d j) ^ 2 * mm (b j)) :=
    ⟨Nat.find hex, Nat.find_spec hex, fun j hj => Nat.find_min hex hj⟩
  have r14 : x ^ (1/8 : ℝ) * x ^ (1/8 : ℝ) = x ^ (1/4 : ℝ) := by rw [← Real.rpow_add x0]; norm_num
  have r12 : x ^ (1/4 : ℝ) * x ^ (1/4 : ℝ) = √x := by rw [← Real.rpow_add x0, Real.sqrt_eq_rpow]; norm_num
  have r8 : 1 ≤ x ^ (1/8 : ℝ) := Real.one_le_rpow x1 (by norm_num)
  have r4 : 1 ≤ x ^ (1/4 : ℝ) := Real.one_le_rpow x1 (by norm_num)
  have s1 : 1 ≤ √x := Real.one_le_sqrt.2 x1
  have m0 : m ≠ 0 := by
    intro h0
    rw [h0, hb, d0, Real.log_one, mul_zero, add_zero, mul_one] at hm
    have a1 : p ≤ x ^ (1/8 : ℝ) := p2.trans e6.le
    have a2 : p ^ 2 ≤ x ^ (1/4 : ℝ) := by
      rw [← r14, sq]; exact mul_le_mul a1 a1 (by linarith) (by linarith)
    have a3 : mm x ≤ x ^ (1/4 : ℝ) := e7.trans (by rw [← r14]; exact le_mul_of_one_le_left (by linarith) r8)
    have a4 : p ^ 2 * mm x ≤ √x := by
      rw [← r12]; exact mul_le_mul a2 a3 (by linarith [mm_one x]) (by linarith)
    have a5 : 1 * √x ≤ P * √x := mul_le_mul_of_nonneg_right hP (by linarith)
    have a6 : 2 * P * √x = 2 * (P * √x) := by ring
    linarith
  obtain ⟨j, rfl⟩ := Nat.exists_eq_succ_of_ne_zero m0
  have hj := not_le.1 (hmin j (Nat.lt_succ_self j))
  have dj : d j < x := by
    by_contra hc
    have hc := not_lt.1 hc
    have a1 : b j ≤ (1 + s) * d j := by
      rw [hb, add_mul, one_mul]
      linarith [ld j]
    have a2 : d j ^ 2 < 2 * P * ((1 + s) * d j) :=
      lt_of_le_of_lt (pd j) (hj.trans_le (mul_le_mul_of_nonneg_left ((rt _ (b1 j)).trans a1) (by linarith)))
    have a3 : d j * d j < 2 * P * (1 + s) * d j := by
      have e : 2 * P * ((1 + s) * d j) = 2 * P * (1 + s) * d j := by ring
      rw [← sq, ← e]; exact a2
    have a4 := lt_of_mul_lt_mul_right a3 (dp j).le
    linarith
  have st := hstep j dj
  have L0 : 0 < Lr := by linarith
  have dm : d (j+1) < x ^ 2 := by
    rw [st, sq]
    calc d j * Lr ≤ d j * x := mul_le_mul_of_nonneg_left e3 (dp j).le
      _ < x * x := mul_lt_mul_of_pos_right dj x0
  have lL : 0 ≤ s * log Lr := mul_nonneg hs (log_nonneg hL)
  have bb : b (j+1) = b j + s * log Lr := by
    rw [hb, hb, st, Real.log_mul (dp j).ne' L0.ne']; ring
  have bl : b j ≤ b (j+1) := by rw [bb]; linarith
  have bu : b (j+1) ≤ 2 * b j := by rw [bb]; linarith [bx j]
  have up : (p * d (j+1)) ^ 2 * mm (b (j+1)) ≤ B * √(b (j+1)) := by
    have k1 : (p * d (j+1)) ^ 2 = Lr ^ 2 * (p * d j) ^ 2 := by rw [st]; ring
    have k2 : √(b j) ≤ √(b (j+1)) := Real.sqrt_le_sqrt bl
    calc (p * d (j+1)) ^ 2 * mm (b (j+1)) ≤ (p * d (j+1)) ^ 2 * (exp 2 * mm (b j)) :=
          mul_le_mul_of_nonneg_left (mm_double (e1.trans (bx j)) bl bu) (sq_nonneg _)
      _ = Lr ^ 2 * exp 2 * ((p * d j) ^ 2 * mm (b j)) := by rw [k1]; ring
      _ ≤ Lr ^ 2 * exp 2 * (2 * P * √(b j)) := mul_le_mul_of_nonneg_left hj.le (by positivity)
      _ = B * √(b j) := by rw [hB]; ring
      _ ≤ B * √(b (j+1)) := mul_le_mul_of_nonneg_left k2 B0.le
  have b2x : b (j+1) ≤ 2 * x := by
    have k1 : log (d (j+1)) ≤ 2 * log x := by
      have := log_le_log (dp (j+1)) dm.le
      rwa [Real.log_pow, Nat.cast_ofNat] at this
    have k2 := mul_le_mul_of_nonneg_left k1 hs
    have k3 : x ^ (1/8 : ℝ) ≤ x := by
      calc x ^ (1/8 : ℝ) ≤ x ^ (1 : ℝ) := Real.rpow_le_rpow_of_exponent_le x1 (by norm_num)
        _ = x := Real.rpow_one x
    rw [pow_one] at e5
    rw [hb]
    linarith
  have mx : mm (b (j+1)) ≤ x ^ (1/4 : ℝ) := by
    calc mm (b (j+1)) ≤ exp 2 * mm x := mm_double e1 (bx _) b2x
      _ ≤ x ^ (1/8 : ℝ) * x ^ (1/8 : ℝ) := mul_le_mul e9 e7 (by linarith [mm_one x]) (by linarith)
      _ = x ^ (1/4 : ℝ) := r14
  have y0 : 0 < p * d (j+1) := mul_pos (by linarith) (dp _)
  have sx : √x ≤ √(b (j+1)) := Real.sqrt_le_sqrt (bx _)
  have s2 : √(b (j+1)) ≤ 2 * √x := by
    rw [Real.sqrt_le_left (by linarith), mul_pow, Real.sq_sqrt x0.le]; linarith
  have u1 : (p * d (j+1)) ^ 2 ≤ √x := by
    have k1 : 2 * B ≤ mm (b (j+1)) := by
      have k2 : 2 * B ≤ √(mm x) := by rw [pow_zero] at e8; linarith
      exact (k2.trans (rt _ (mm_one x))).trans (mm_mono e1 (bx _))
    have k4 : (p * d (j+1)) ^ 2 * (2 * B) ≤ √x * (2 * B) :=
      calc (p * d (j+1)) ^ 2 * (2 * B) ≤ (p * d (j+1)) ^ 2 * mm (b (j+1)) := mul_le_mul_of_nonneg_left k1 (sq_nonneg _)
        _ ≤ B * √(b (j+1)) := up
        _ ≤ B * (2 * √x) := mul_le_mul_of_nonneg_left s2 B0.le
        _ = √x * (2 * B) := by ring
    exact le_of_mul_le_mul_right k4 (by linarith)
  have l1 : x ^ (1/4 : ℝ) ≤ (p * d (j+1)) ^ 2 := by
    have k0 : 1 * √x ≤ P * √(b (j+1)) := mul_le_mul hP sx (by linarith) (by linarith)
    have k1 : 2 * √x ≤ (p * d (j+1)) ^ 2 * x ^ (1/4 : ℝ) :=
      calc 2 * √x ≤ 2 * (P * √(b (j+1))) := by linarith
        _ = 2 * P * √(b (j+1)) := by ring
        _ ≤ (p * d (j+1)) ^ 2 * mm (b (j+1)) := hm
        _ ≤ (p * d (j+1)) ^ 2 * x ^ (1/4 : ℝ) := mul_le_mul_of_nonneg_left mx (sq_nonneg _)
    have k2 : x ^ (1/4 : ℝ) * x ^ (1/4 : ℝ) ≤ (p * d (j+1)) ^ 2 * x ^ (1/4 : ℝ) := by rw [r12]; linarith
    exact le_of_mul_le_mul_right k2 (by linarith)
  refine ⟨j+1, dm, hm, up, ?_, ?_, ?_⟩
  · exact (sq_le_sq₀ (by linarith) y0.le).1 (by rw [sq (x ^ (1/8 : ℝ)), r14]; exact l1)
  · exact (sq_le_sq₀ y0.le (by linarith)).1 (by rw [sq (x ^ (1/4 : ℝ)), r12]; exact u1)
  · calc (p * d (j+1)) ^ 4 = ((p * d (j+1)) ^ 2) ^ 2 := by ring
      _ ≤ √x ^ 2 := pow_le_pow_left₀ (sq_nonneg _) u1 2
      _ = x := Real.sq_sqrt x0.le

open Lattice Wilson RG
open YM.Pairs (First)

/-- What the choice of the level gives.  `first` is the number of the first stage and `L` its block factor. -/
structure LevelAt {G : Gauge} (A : History G) (m first : ℕ) (L : Side) (P B : ℝ) : Prop where
  stage_succ : A.levels.clock.J (m+1) = first
  stage : A.levels.clock.J m = first
  stage_zero : A.levels.clock.J 0 = first
  blocks : ∀ j < m+1, A.S.block j = L
  low : 2 * P * √(A.levels.clock.hatBeta m) ≤ ((A.S.side m 0).val : ℝ) ^ 2 * mm (A.levels.clock.hatBeta m)
  high : ((A.S.side m 0).val : ℝ) ^ 2 * mm (A.levels.clock.hatBeta m) ≤ B * √(A.levels.clock.hatBeta m)
  side_low : A.levels.clock.bar ^ (1/8 : ℝ) ≤ ((A.S.side m 0).val : ℝ)
  side_high : ((A.S.side m 0).val : ℝ) ≤ A.levels.clock.bar ^ (1/4 : ℝ)
  side_four : ((A.S.side m 0).val : ℝ) ^ 4 ≤ A.levels.clock.bar

/-- **The choice of the level.**  `hs`: the first stage lasts at least up to the scale `2 log bar`. -/
theorem level_choice (G : Gauge) (hG : 0 ≤ G.slopeConstant) (Cl : Clip) (σ c θ₀ Cq : ℝ) (q first : ℕ) (L : Side) {P : ℝ} (hP : 1 ≤ P) :
    ∃ B β₁ : ℝ, 0 ≤ B ∧ ∀ A : History G, First A Cl σ c θ₀ Cq q 0 → A.levels.clock.J 0 = first → A.levels.clock.factor first = L →
      (∀ m, first < A.levels.clock.J (m+1) → 2 * Real.log A.levels.clock.bar ≤ A.S.scale m) → β₁ ≤ A.levels.clock.bar →
      ∃ m : ℕ, LevelAt A m first L P B := by
  have hL1 : (1:ℝ) ≤ (L.val : ℝ) := by exact_mod_cast L.pos
  obtain ⟨B, x₁, B0, H⟩ := level_core Cq q hG hP hL1
  refine ⟨B, x₁, B0, fun A F h0 hf hs hb => ?_⟩
  have hbar1 : 1 < A.levels.clock.bar := by rw [← A.hatBeta_zero]; exact A.levels.fits.delayed 0
  have lb : 0 < Real.log A.levels.clock.bar := Real.log_pos hbar1
  have sc : ∀ m, A.S.scale m = Real.log ((A.S.denominator m).val : ℝ) := fun m => by simp [Schedule.scale, Schedule.a]
  have den : ∀ m, (0:ℝ) < ((A.S.denominator m).val : ℝ) := fun m => by exact_mod_cast (A.S.denominator m).pos
  have mono : ∀ {i j : ℕ}, i ≤ j → A.levels.clock.J i ≤ A.levels.clock.J j := fun h => A.levels.fits.mono h
  have stg : ∀ m, ((A.S.denominator m).val : ℝ) < A.levels.clock.bar ^ 2 → A.levels.clock.J (m+1) = first := fun m hm => by
    have k1 : first ≤ A.levels.clock.J (m+1) := by rw [← h0]; exact mono (Nat.zero_le _)
    by_contra k2
    have k3 := hs m (lt_of_le_of_ne k1 (Ne.symm k2))
    rw [sc] at k3
    have k4 := Real.log_lt_log (den m) hm
    rw [Real.log_pow, Nat.cast_ofNat] at k4
    linarith
  have blk : ∀ m, A.levels.clock.J (m+1) = first → A.S.block m = L := fun m hm => by
    have k1 := A.levels.fits.sameFactor m
    rw [hm, hf] at k1
    exact k1.symm
  have side : ∀ m, ((A.S.side m 0).val : ℝ) = ((A.S.period 0).val : ℝ) * ((A.S.denominator m).val : ℝ) := fun m => by simp [Schedule.side]
  obtain ⟨m, c1, c2, c3, c4, c5, c6⟩ := H A.levels.clock.bar hb ((A.S.period 0).val : ℝ) (fun m => ((A.S.denominator m).val : ℝ))
    A.levels.clock.hatBeta (by exact_mod_cast (A.S.period 0).pos) F.period_le (by simp)
    (fun m => by exact_mod_cast YM.Sectors.den_ge A.S m) (fun m => by rw [← sc]; rfl) (fun m hm => by
      have k1 : ((A.S.denominator m).val : ℝ) < A.levels.clock.bar ^ 2 := hm.trans_le (by nlinarith)
      rw [← blk m (stg m k1)]
      simp [Schedule.denominator])
  have j1 := stg m c1
  have j2 : ∀ i ≤ m+1, A.levels.clock.J i = first := fun i hi =>
    le_antisymm ((mono hi).trans_eq j1) (by rw [← h0]; exact mono (Nat.zero_le _))
  rw [← side m] at c2 c3 c4 c5 c6
  exact ⟨m, j1, j2 m (Nat.le_succ m), h0, fun j hj => blk j (j2 (j+1) hj), c2, c3, c4, c5, c6⟩
end YM.Rare
#print axioms YM.Rare.level_core
#print axioms YM.Rare.level_choice
