import YM.OPE.Therm.Rarity
import PairCoarse
import RareNumbers
/-!
# YM-R110yb, part 3 (C3): fields with a large plaquette are rare, at every level of the first stage

`A` is a selected history, `m ≤ N` a level, `n` the side of its lattice, `b = hatBeta m`, `mm b = exp ((log log b)²)`, `ρ_m` the density of
level `m` and `Z` its integral.  The weight of the fields with a plaquette of chord above `√(mm b / b)` is at most `exp (-(s/4) √(mm b)) Z` for
all large `b`, so it is at most `exp (-(log b)^k) Z` for every `k`.  The bound for `b` depends only on the constants of the stage, on a bound `L₀`
for the block factors below `m` and on `k`.

The estimate is `YM.OPE.Therm.away` of the source: by reflection positivity the probability of a plaquette above `t` is at most
`exp (a (treasury + 6) - t √β_m s)`, where `a` is the number of sites of a block that has room for the history of the plaquette, and `s > 0` depends
only on the stage.  The source uses it for a large level, with the bound `treasury_stage` for the treasury.  Here the level is fixed and `b` is
large.

* `need`, `block_level`: there is a level `i ≤ m` with enough room and with at most `(need j₀ * L₀)^4` sites in a block;
* `treasury_le`: the bound of the treasury at one level (the proof is that of `treasury_stage` of the source);
* `face_le`, `face_shift`: the bound for one plaquette, and all places are alike;
* `Large`, `large_ite`, `large_weight`, `large_prob`: the fields with a large plaquette;
* **`rare_strong`**: the weight is at most `exp (-(s/4) √(mm b)) Z`, for a level of a selected history, in terms of `b = hatBeta m`;
* **`rare_level`**: the same with `exp (-(log b)^k)`;
* **`rare_first`**: the same for `First` (YM-R110xz) and a side between `bar^(1/8)` and `bar^(1/4)`;
* **`rest_le`**, **`rare_rest`**: for a function `T` with `0 ≤ T ≤ 1` and `T = 1` on all fields without a large plaquette, the integral of
  `(1 - T) ρ_m` over any set of fields, for instance over a sector.
-/
set_option autoImplicit false
set_option maxHeartbeats 400000
noncomputable section
namespace YM.Rare
open MeasureTheory Set Filter Lattice Wilson RG Push.GridApprox OPE.Therm Next.Rank
open YMR110x (mm)
open YM.Pairs (First)
open scoped BigOperators Topology

variable {G : Gauge}

/-! ### A block with enough room -/

/-- A block whose side is more than `need j₀` sites has room for the whole history of a plaquette in its middle, if the stage is at most `j₀`. -/
def need (j₀ : ℕ) : ℝ := 60 * ((j₀ : ℝ) + 5) + 4

theorem need_ge (j₀ : ℕ) : 1 ≤ need j₀ := by
  have h : (0 : ℝ) ≤ j₀ := Nat.cast_nonneg j₀
  unfold need; linarith

section Block
variable (A : Levels G) {m j₀ L₀ : ℕ} (p : ℕ)

theorem room_of {i : ℕ} (hJ : A.clock.J m ≤ j₀) (h : need j₀ * A.S.a m < A.S.a i) : room A i m 2 := by
  have ha := A.S.a_pos m
  have hj : (A.clock.J m : ℝ) ≤ j₀ := by exact_mod_cast hJ
  have h1 : A.S.a m * (A.clock.J m : ℝ) ≤ A.S.a m * j₀ := mul_le_mul_of_nonneg_left hj ha.le
  unfold need at h
  unfold room tail
  push_cast
  nlinarith

/-- **A block of bounded size with enough room.** -/
theorem block_level (hJ : A.clock.J m ≤ j₀) (hL : ∀ j < m, (A.S.block j).val ≤ L₀) (hd : need j₀ < ((A.S.denominator m).val : ℝ)) :
    ∃ (i : ℕ) (h : i ≤ m), room A i m 2 ∧ ((A.S.toDepth h p).count.val : ℝ) ≤ need j₀ * L₀ := by
  classical
  have hN := need_ge j₀
  have ha := A.S.a_pos m
  let Q : ℕ → Prop := fun i => need j₀ * A.S.a m < A.S.a i
  have hden : (0 : ℝ) < ((A.S.denominator m).val : ℝ) := by exact_mod_cast (A.S.denominator m).pos
  have h0 : Q 0 := by
    change need j₀ * A.S.a m < A.S.a 0
    rw [A.S.a_zero]
    change need j₀ * ((A.S.denominator m).val : ℝ)⁻¹ < 1
    rw [← div_eq_mul_inv, div_lt_one hden]
    exact hd
  obtain ⟨i, hdef⟩ : ∃ i, i = Nat.findGreatest Q m := ⟨_, rfl⟩
  have hi : i ≤ m := by rw [hdef]; exact Nat.findGreatest_le m
  have hQ : Q i := by rw [hdef]; exact Nat.findGreatest_spec (Nat.zero_le m) h0
  have him : i < m := by
    refine lt_of_le_of_ne hi fun e => ?_
    have h1 : need j₀ * A.S.a m < A.S.a i := hQ
    rw [e] at h1
    nlinarith
  have hn : ¬ Q (i + 1) := by
    refine Nat.findGreatest_is_greatest (P := Q) (n := m) ?_ him
    rw [← hdef]; exact Nat.lt_succ_self i
  refine ⟨i, hi, room_of A hJ hQ, ?_⟩
  have h1 : A.S.a (i + 1) ≤ need j₀ * A.S.a m := not_lt.1 hn
  have h3 : A.S.a m * ((A.S.toDepth hi p).count.val : ℝ) = A.S.a i := A.S.embeds_scale (A.S.toDepth hi p)
  have h4 : ((A.S.block i).val : ℝ) ≤ L₀ := by exact_mod_cast hL i him
  have h5 : (0 : ℝ) < ((A.S.block i).val : ℝ) := by exact_mod_cast (A.S.block i).pos
  have h6 : A.S.a i = A.S.a (i + 1) * ((A.S.block i).val : ℝ) := by
    rw [A.S.a_step i, div_mul_cancel₀ _ h5.ne']
  have h7 : A.S.a m * ((A.S.toDepth hi p).count.val : ℝ) ≤ A.S.a m * (need j₀ * L₀) := by
    rw [h3, h6]
    calc A.S.a (i + 1) * ((A.S.block i).val : ℝ) ≤ need j₀ * A.S.a m * L₀ :=
          mul_le_mul h1 h4 h5.le (mul_nonneg (by linarith) ha.le)
      _ = A.S.a m * (need j₀ * L₀) := by ring
  exact le_of_mul_le_mul_left h7 ha
end Block

/-! ### The treasury at one level -/

/-- The bound of `treasury_stage` (source, `YM/Vac/Treasury.lean`) at ONE level, as soon as `hatBeta m` is large.  The proof is that of the
source. -/
theorem treasury_le (A : Levels G) {m : ℕ} (h3 : A.clock.hatBeta m * A.clock.threshold m ^ 3 ≤ 1)
    (h4 : A.clock.hatBeta m * A.clock.threshold m ^ 4 ≤ 1)
    (hF : ∀ v : ℝ, v ≤ 1 → 2 * A.clock.monitor m ^ v * A.clock.threshold m ^ 2 ≤ 1) :
    Vac.treasury A m ≤ Vac.fiat G (A.params m) (A.clock.hatBeta m) := by
  have hs1 : 1 < A.clock.hatBeta m := A.fits.delayed m
  have hs0 : 0 < A.clock.hatBeta m := zero_lt_one.trans hs1
  have hr : 0 < (A.params m).paths := (A.params m).paths_pos
  have hq : √(A.clock.hatBeta m) ^ 2 = A.clock.hatBeta m := Real.sq_sqrt hs0.le
  have hq0 : 0 < √(A.clock.hatBeta m) := Real.sqrt_pos.2 hs0
  have hu : 0 < A.clock.hatCoupling m := inv_pos.2 hq0
  have hu1 : A.clock.hatCoupling m ≤ 1 := inv_le_one_of_one_le₀ (Real.le_sqrt_of_sq_le (by simpa using hs1.le))
  have hu2 : A.clock.hatBeta m * A.clock.hatCoupling m ^ 2 = 1 := by
    change A.clock.hatBeta m * ((√(A.clock.hatBeta m))⁻¹) ^ 2 = 1
    rw [inv_pow, hq]; exact mul_inv_cancel₀ hs0.ne'
  have e1 : A.clock.allowance m ≤ 1 := Real.rpow_le_one hu.le hu1 (by norm_num)
  have e2 : PathData.loopsPrice (A.budget m) (2 * A.clock.hatBeta m) (A.params m).paths (A.clock.loopCap m) ≤ 4 * (A.params m).paths + 1 := by
    have hl : A.clock.loopCap m * A.clock.threshold m ^ 2 ≤ 1 := by
      refine hF _ ((A.fits.thetaRange m).2.trans ?_)
      have hj : (1 : ℝ) ≤ A.clock.J m := by
        have ha := A.clock.adm m
        exact_mod_cast (by omega : 1 ≤ A.clock.J m)
      exact (inv_anti₀ zero_lt_one hj).trans inv_one.le
    unfold PathData.loopsPrice
    change 2 * A.clock.hatBeta m * ((A.params m).paths * A.clock.threshold m ^ 3 + (A.params m).paths * A.clock.threshold m ^ 4) +
      A.clock.loopCap m * A.clock.threshold m ^ 2 ≤ _
    have k3 := mul_le_mul_of_nonneg_left h3 hr.le
    have k4 := mul_le_mul_of_nonneg_left h4 hr.le
    nlinarith
  have e3 : A.clock.forcedAllowance m ≤ 1 :=
    Real.exp_le_one_iff.2 (neg_nonpos.2 (Real.rpow_nonneg (Real.exp_pos _).le _))
  have e4 : 2 * A.clock.hatBeta m * baseBudget (A.params m).clip (A.params m).paths (A.clock.hatCoupling m) =
      (Fintype.card PlaqAxes : ℝ) * ((A.params m).clip.direct + (A.params m).paths ^ 2) := by
    unfold baseBudget
    linear_combination (norm := ring) (Fintype.card PlaqAxes : ℝ) * ((A.params m).clip.direct + (A.params m).paths ^ 2) * hu2
  have e5 : Real.log (16 / A.clock.hatCoupling m) = Real.log 16 + Real.log (A.clock.hatBeta m) / 2 := by
    rw [Real.log_div (by norm_num) hu.ne']
    change Real.log 16 - Real.log (√(A.clock.hatBeta m))⁻¹ = _
    rw [Real.log_inv, Real.log_sqrt hs0.le]; ring
  unfold Vac.treasury Vac.fiat
  dsimp only
  rw [e4, e5]
  linarith

/-! ### One plaquette -/

section Level
variable {A : History G} {m N p : ℕ}

/-- **The bound of the source for one plaquette at the origin.** -/
theorem face_le (hA : A.Selected) {i : ℕ} (h : i ≤ m) (hm : m ≤ N) (z : PlaqAxes) (hroom : room A.levels i m 2)
    (hmon : 2 ≤ A.levels.clock.monitor m) (t : ℝ) :
    (scene A N p m).real (trigger (0, z) t) ≤
      Real.exp (((A.S.toDepth h p).count.val : ℝ) ^ 4 * (Vac.treasury A.levels m + Fintype.card PlaqAxes) -
        t * (√(A.β N p m) * strength (A.levels.params m).clip)) := by
  have hR := hA.represents N p m hm
  have hb : 0 < A.levels.clock.hatBeta m := zero_lt_one.trans (A.levels.fits.delayed m)
  have hβ : A.levels.clock.hatBeta m / 2 ≤ A.β N p m := hR.band.1
  have hβ0 : 0 < A.β N p m := lt_of_lt_of_le (half_pos hb) hβ
  have hs : 0 < √(A.β N p m) := Real.sqrt_pos.2 hβ0
  have hg : 0 < (√(A.β N p m))⁻¹ := inv_pos.2 hs
  have hw : (A.rep N p m).beta * ((√(A.β N p m))⁻¹) ^ 2 = 1 := by
    rw [inv_pow, Real.sq_sqrt hβ0.le]; exact mul_inv_cancel₀ hβ0.ne'
  have hγ : (√(A.β N p m))⁻¹ ≤ (A.rep N p m).p.threshold := by
    rw [hR.vac]
    change _ ≤ (√(A.levels.clock.hatBeta m))⁻¹ * A.levels.clock.monitor m
    have h0 : 0 < √(A.levels.clock.hatBeta m) := Real.sqrt_pos.2 hb
    have h1 : √(A.levels.clock.hatBeta m) ≤ 2 * √(A.β N p m) := by
      have e : (2 : ℝ) * √(A.β N p m) = √(4 * A.β N p m) := by
        rw [Real.sqrt_mul (by norm_num), show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
      rw [e]; exact Real.sqrt_le_sqrt (by linarith)
    have h2 : (√(A.β N p m))⁻¹ ≤ (√(A.levels.clock.hatBeta m))⁻¹ * 2 := by
      rw [inv_mul_eq_div, inv_eq_one_div, div_le_div_iff₀ hs h0]; linarith
    exact h2.trans (mul_le_mul_of_nonneg_left hmon (inv_pos.2 h0).le)
  have h2 := away (N := N) (p := p) (τ := t) (g := (√(A.β N p m))⁻¹) hA h hm z hroom hg hγ hw
  dsimp only at h2
  refine h2.trans (le_of_eq ?_)
  have e : t / ((√(A.β N p m))⁻¹ / strength (A.levels.params m).clip) = t * (√(A.β N p m) * strength (A.levels.params m).clip) := by
    rw [div_div_eq_mul_div, div_inv_eq_mul]; ring
  rw [e]

/-- A plaquette at `x` is a plaquette at the origin of the shifted field. -/
theorem face_pull {n : Side} (x : Site n) (z : PlaqAxes) (U : Config G n) : faceValue (pull 1 x U) (0, z) = faceValue U (x, z) := by
  rw [faceValue, travel_pull, faceValue]; simp [affine]

/-- All places are alike. -/
theorem face_shift (hA : A.Selected) (hm : m ≤ N) (x : Site (A.S.side m p)) (z : PlaqAxes) (t : ℝ) :
    (scene A N p m).real (trigger (x, z) t) = (scene A N p m).real (trigger (0, z) t) := by
  have h := retune (p := p) hA 1 x hm ((trigger (G := G) ((0 : Site (A.S.side m p)), z) t).indicator (fun _ => (1 : ℝ)))
  have e : (fun U : Config G (A.S.side m p) =>
      (trigger (G := G) ((0 : Site (A.S.side m p)), z) t).indicator (fun _ => (1 : ℝ)) (pull 1 x U)) =
      (trigger (x, z) t).indicator (fun _ => (1 : ℝ)) := by
    funext U
    have e2 : pull 1 x U ∈ trigger (G := G) ((0 : Site (A.S.side m p)), z) t ↔ U ∈ trigger (x, z) t := by
      change t < G.chord (faceValue (pull 1 x U) (0, z)) ↔ t < G.chord (faceValue U (x, z))
      rw [face_pull]
    by_cases hU : U ∈ trigger (x, z) t
    · rw [indicator_of_mem (e2.2 hU), indicator_of_mem hU]
    · rw [indicator_of_notMem fun h' => hU (e2.1 h'), indicator_of_notMem hU]
  rw [e, integral_indicator_const _ (fire_meas _ _), integral_indicator_const _ (fire_meas _ _)] at h
  simpa using h

/-! ### The fields with a large plaquette -/

/-- The fields with a plaquette whose chord is above `t`. -/
def Large (G : Gauge) (n : Side) (t : ℝ) : Set (Config G n) := {U | ∃ f : Face (Per n), t < G.chord (faceValue U f)}

theorem large_eq (n : Side) (t : ℝ) : Large G n t = ⋃ f : Face (Per n), trigger f t := by
  ext U; simp [Large, trigger]

theorem large_meas (n : Side) (t : ℝ) : MeasurableSet (Large G n t) := by
  rw [large_eq]; exact MeasurableSet.iUnion fun f => fire_meas f t

open Classical in
/-- The same weight, written with a function that is 1 on the fields with a large plaquette and 0 elsewhere. -/
theorem large_ite (n : Side) (t : ℝ) (F : Config G n → ℝ) :
    ∫ V, (if ∃ f : Face (Per n), t < G.chord (faceValue V f) then 1 else 0) * F V ∂prior G n = ∫ V in Large G n t, F V ∂prior G n := by
  rw [← integral_indicator (large_meas _ _)]
  refine integral_congr_ae (Eventually.of_forall fun V => ?_)
  by_cases hV : V ∈ Large G n t
  · have h : ∃ f : Face (Per n), t < G.chord (faceValue V f) := hV
    simp only [if_pos h, one_mul, indicator_of_mem hV]
  · have h : ¬ ∃ f : Face (Per n), t < G.chord (faceValue V f) := hV
    simp only [if_neg h, zero_mul, indicator_of_notMem hV]

/-- The weight of the fields with a large plaquette is their probability times the partition function. -/
theorem large_weight (hA : A.Selected) (hm : m ≤ N) (t : ℝ) :
    ∫ V in Large G (A.S.side m p) t, (A.rep N p m).eval V ∂prior G (A.S.side m p) =
      (scene A N p m).real (Large G (A.S.side m p) t) * partition G (A.S.side N p) (A.β N p N) := by
  have h := scenery (p := p) hA hm ((Large G (A.S.side m p) t).indicator (fun _ => (1 : ℝ)))
  rw [integral_indicator_const _ (large_meas _ _), eq_div_iff (partition_pos _).ne'] at h
  have e : (fun U => (A.rep N p m).eval U * (Large G (A.S.side m p) t).indicator (fun _ => (1 : ℝ)) U) =
      (Large G (A.S.side m p) t).indicator (A.rep N p m).eval := by
    funext U
    by_cases hU : U ∈ Large G (A.S.side m p) t
    · rw [indicator_of_mem hU, indicator_of_mem hU, mul_one]
    · rw [indicator_of_notMem hU, indicator_of_notMem hU, mul_zero]
  rw [e, integral_indicator (large_meas _ _)] at h
  rw [← h, smul_eq_mul, mul_one]

/-- The union over all plaquettes. -/
theorem large_prob (hA : A.Selected) (hm : m ≤ N) {t B : ℝ} (hB : ∀ z : PlaqAxes, (scene A N p m).real (trigger (0, z) t) ≤ B) :
    (scene A N p m).real (Large G (A.S.side m p) t) ≤ 6 * ((A.S.side m p).val : ℝ) ^ 4 * B := by
  letI := probability (p := p) hA hm
  have hc : (Fintype.card (Face (Per (A.S.side m p))) : ℝ) = 6 * ((A.S.side m p).val : ℝ) ^ 4 := by
    have h1 : Fintype.card (Face (Per (A.S.side m p))) = Fintype.card (Site (A.S.side m p)) * Fintype.card PlaqAxes := Fintype.card_prod _ _
    have h2 : Fintype.card PlaqAxes = 6 := by decide
    rw [h1, h2, site_card]; push_cast; ring
  rw [large_eq]
  calc (scene A N p m).real (⋃ f : Face (Per (A.S.side m p)), trigger f t)
      ≤ ∑ f : Face (Per (A.S.side m p)), (scene A N p m).real (trigger f t) := measureReal_iUnion_fintype_le _
    _ ≤ ∑ _f : Face (Per (A.S.side m p)), B := Finset.sum_le_sum fun f _ => (face_shift hA hm f.1 f.2 t).le.trans (hB f.2)
    _ = 6 * ((A.S.side m p).val : ℝ) ^ 4 * B := by rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul, hc]

/-- **A function `T` that is 1 on all fields without a large plaquette**: the weight of `1 - T` on any set of fields is at most that of the
fields with a large plaquette. -/
theorem rest_le (hA : A.Selected) (hm : m ≤ N) {t : ℝ} (S : Set (Config G (A.S.side m p))) {T : Config G (A.S.side m p) → ℝ}
    (h0 : ∀ V, 0 ≤ T V) (h1 : ∀ V, T V ≤ 1) (hT : ∀ V, (∀ f : Face (Per (A.S.side m p)), G.chord (faceValue V f) ≤ t) → T V = 1) :
    ∫ V in S, (1 - T V) * (A.rep N p m).eval V ∂prior G (A.S.side m p) ≤
      ∫ V in Large G (A.S.side m p) t, (A.rep N p m).eval V ∂prior G (A.S.side m p) := by
  have hi := Sectors.rep_integrable hA (p := p) hm
  have hn := Sectors.rep_nonneg hA (p := p) hm
  have hI := hi.indicator (large_meas (G := G) (A.S.side m p) t)
  have hpt : ∀ V, (1 - T V) * (A.rep N p m).eval V ≤ (Large G (A.S.side m p) t).indicator (A.rep N p m).eval V := by
    intro V
    by_cases hV : V ∈ Large G (A.S.side m p) t
    · rw [indicator_of_mem hV]
      exact mul_le_of_le_one_left (hn V) (by linarith [h0 V])
    · rw [indicator_of_notMem hV, hT V fun f => not_lt.1 fun hf => hV ⟨f, hf⟩, sub_self, zero_mul]
  have hz : ∀ V, 0 ≤ (Large G (A.S.side m p) t).indicator (A.rep N p m).eval V := fun V => indicator_nonneg (fun U _ => hn U) V
  calc ∫ V in S, (1 - T V) * (A.rep N p m).eval V ∂prior G (A.S.side m p)
      ≤ ∫ V in S, (Large G (A.S.side m p) t).indicator (A.rep N p m).eval V ∂prior G (A.S.side m p) :=
        integral_mono_of_nonneg (Eventually.of_forall fun V => mul_nonneg (by linarith [h1 V]) (hn V)) hI.integrableOn (Eventually.of_forall hpt)
    _ ≤ ∫ V, (Large G (A.S.side m p) t).indicator (A.rep N p m).eval V ∂prior G (A.S.side m p) :=
        setIntegral_le_integral hI (Eventually.of_forall hz)
    _ = _ := integral_indicator (large_meas _ _)
end Level

/-! ### The numbers -/

/-- The numbers behind `rare_level`: `a` sites in a block, treasury `X`, inverse coupling `β`, side `n`. -/
theorem num_rare {a R X F0 F1 b β s n lb K : ℝ} (ha : 0 ≤ a) (haR : a ≤ R ^ 4) (hX : X ≤ F0 + F1 * lb) (hF : 0 ≤ F0 + 6 + F1 * lb)
    (hb : 0 < b) (hβ : b / 2 ≤ β) (hs : 0 < s) (hn : 0 < n) (hnb : n ≤ b) (hlb : lb = Real.log b)
    (hK : Real.log 6 + R ^ 4 * (F0 + 6) + (4 + R ^ 4 * F1) * lb + K ≤ s / 2 * √(mm b)) :
    6 * n ^ 4 * Real.exp (a * (X + 6) - √(mm b / b) * (√β * s)) ≤ Real.exp (-K) := by
  have hm0 : 0 ≤ √(mm b) := Real.sqrt_nonneg _
  have hsb : 0 < √b := Real.sqrt_pos.2 hb
  have h1 : a * (X + 6) ≤ R ^ 4 * (F0 + 6 + F1 * lb) :=
    (mul_le_mul_of_nonneg_left (by linarith) ha).trans (mul_le_mul_of_nonneg_right haR hF)
  have h2 : √b ≤ 2 * √β := by
    have e : (2 : ℝ) * √β = √(4 * β) := by
      rw [Real.sqrt_mul (by norm_num), show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    rw [e]; exact Real.sqrt_le_sqrt (by linarith)
  have h3 : s / 2 * √(mm b) ≤ √(mm b / b) * (√β * s) := by
    have e : √(mm b / b) * (√β * s) = √(mm b) * (√β * s) / √b := by rw [Real.sqrt_div' _ hb.le, div_mul_eq_mul_div]
    rw [e, le_div_iff₀ hsb]
    nlinarith [mul_le_mul_of_nonneg_left h2 (mul_nonneg hs.le hm0)]
  have h4 : 6 * n ^ 4 ≤ Real.exp (Real.log 6 + 4 * lb) := by
    rw [Real.exp_add, Real.exp_log (by norm_num), hlb, show (4 : ℝ) * Real.log b = ((4 : ℕ) : ℝ) * Real.log b by norm_num,
      Real.exp_nat_mul, Real.exp_log hb]
    exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hn.le hnb 4) (by norm_num)
  calc 6 * n ^ 4 * Real.exp (a * (X + 6) - √(mm b / b) * (√β * s))
      ≤ Real.exp (Real.log 6 + 4 * lb) * Real.exp (a * (X + 6) - √(mm b / b) * (√β * s)) :=
        mul_le_mul_of_nonneg_right h4 (Real.exp_pos _).le
    _ = Real.exp (Real.log 6 + 4 * lb + (a * (X + 6) - √(mm b / b) * (√β * s))) := (Real.exp_add _ _).symm
    _ ≤ Real.exp (-K) := Real.exp_le_exp.2 (by nlinarith)

/-! ### The theorem -/

/-- **Fields with a large plaquette are rare.**  All constants are those of the stage of level `m`; the bound `b₁` depends only on them and on
a bound `L₀` for the block factors below `m`.  The lattice of level `m` is finer than the coarsest one by a factor above `need j₀`, and its
side is at most `hatBeta m`. -/
theorem rare_strong (G : Gauge) (Cl : Clip) (c : ℝ) (j₀ L₀ : ℕ) : ∃ b₁ : ℝ, ∀ (A : History G) (m N p : ℕ), A.Selected → m ≤ N →
    (A.levels.params m).clip = Cl → (A.levels.params m).paths ≤ c → A.levels.clock.J m ≤ j₀ → (∀ j < m, (A.S.block j).val ≤ L₀) →
    need j₀ < ((A.S.denominator m).val : ℝ) → ((A.S.side m p).val : ℝ) ≤ A.levels.clock.hatBeta m → b₁ ≤ A.levels.clock.hatBeta m →
    ∫ V in Large G (A.S.side m p) (√(mm (A.levels.clock.hatBeta m) / A.levels.clock.hatBeta m)), (A.rep N p m).eval V ∂prior G (A.S.side m p) ≤
      Real.exp (-(strength Cl / 4 * √(mm (A.levels.clock.hatBeta m)))) * partition G (A.S.side N p) (A.β N p N) := by
  obtain ⟨F1, hF1⟩ : ∃ F1 : ℝ, F1 = 2 * Module.finrank ℝ G.Mat := ⟨_, rfl⟩
  obtain ⟨F0, hF0⟩ : ∃ F0 : ℝ, F0 = 2 * (1 + (4 * c + 1)) + 1 + 6 * (Cl.direct + c ^ 2) + 4 * Module.finrank ℝ G.Mat * Real.log 16 := ⟨_, rfl⟩
  obtain ⟨R, hR⟩ : ∃ R : ℝ, R = need j₀ * L₀ := ⟨_, rfl⟩
  have hs : 0 < strength Cl := strength_pos Cl
  have E1 := ev_sqrt_mm (Real.log 6 + R ^ 4 * (F0 + 6)) (4 + R ^ 4 * F1) (strength Cl / 4) (by positivity) 0
  have E2 : ∀ᶠ b : ℝ in atTop, 1 ≤ Real.log (Real.log b) := (Real.tendsto_log_atTop.comp Real.tendsto_log_atTop).eventually_ge_atTop 1
  obtain ⟨b₁, hb₁⟩ := eventually_atTop.1 (E1.and (E2.and Vac.Numbers.uniform_loop))
  refine ⟨b₁, fun A m N p hA hm h1 h2 h3 h4 h5 h6 h7 => ?_⟩
  obtain ⟨g1, g2, -, g3, g4, g5⟩ := hb₁ _ h7
  have hb1 : 1 < A.levels.clock.hatBeta m := A.levels.fits.delayed m
  have hb0 : 0 < A.levels.clock.hatBeta m := zero_lt_one.trans hb1
  have hlb : 0 < Real.log (A.levels.clock.hatBeta m) := Real.log_pos hb1
  have hmon : 2 ≤ A.levels.clock.monitor m := by
    change 2 ≤ Real.exp (Real.log (Real.log (A.levels.clock.hatBeta m)) ^ 2)
    have k1 := Real.add_one_le_exp (Real.log (Real.log (A.levels.clock.hatBeta m)) ^ 2)
    nlinarith
  have hT := treasury_le A.levels (m := m) g3 g4 g5
  obtain ⟨i, hi, hroom, hcount⟩ := block_level A.levels p h3 h4 h5
  have hr0 : 0 < (A.levels.params m).paths := (A.levels.params m).paths_pos
  have hd0 : 0 < Cl.direct := Cl.quadratic_pos
  have hc6 : (Fintype.card PlaqAxes : ℝ) = 6 := by
    have h : Fintype.card PlaqAxes = 6 := by decide
    rw [h]; norm_num
  have hfr : (0 : ℝ) ≤ Module.finrank ℝ G.Mat := Nat.cast_nonneg _
  have h16 : 0 ≤ Real.log 16 := Real.log_nonneg (by norm_num)
  have hX : Vac.treasury A.levels m ≤ F0 + F1 * Real.log (A.levels.clock.hatBeta m) := by
    refine hT.trans ?_
    unfold Vac.fiat
    rw [h1, hc6, hF0, hF1]
    have k2 : (A.levels.params m).paths ^ 2 ≤ c ^ 2 := pow_le_pow_left₀ hr0.le h2 2
    nlinarith
  have hF : 0 ≤ F0 + 6 + F1 * Real.log (A.levels.clock.hatBeta m) := by
    have k0 : 0 ≤ c := hr0.le.trans h2
    have k1 : 0 ≤ F0 := by rw [hF0]; positivity
    have k2 : 0 ≤ F1 := by rw [hF1]; positivity
    positivity
  have hn0 : (0 : ℝ) < ((A.S.side m p).val : ℝ) := by exact_mod_cast (A.S.side m p).pos
  have hcnt : ((A.S.toDepth hi p).count.val : ℝ) ^ 4 ≤ R ^ 4 := by rw [hR]; exact pow_le_pow_left₀ (Nat.cast_nonneg _) hcount 4
  have hface : ∀ z : PlaqAxes, (scene A N p m).real (trigger (0, z) (√(mm (A.levels.clock.hatBeta m) / A.levels.clock.hatBeta m))) ≤
      Real.exp (((A.S.toDepth hi p).count.val : ℝ) ^ 4 * (Vac.treasury A.levels m + 6) -
        √(mm (A.levels.clock.hatBeta m) / A.levels.clock.hatBeta m) * (√(A.β N p m) * strength Cl)) := by
    intro z
    have k := face_le (p := p) hA hi hm z hroom hmon (√(mm (A.levels.clock.hatBeta m) / A.levels.clock.hatBeta m))
    rwa [h1, hc6] at k
  rw [large_weight hA hm]
  refine mul_le_mul_of_nonneg_right ((large_prob hA hm hface).trans ?_) (partition_pos _).le
  rw [pow_zero] at g1
  exact num_rare (by positivity) hcnt hX hF hb0 (hA.represents N p m hm).band.1 hs hn0 h6 rfl (by linarith)

/-- The same with every power of the logarithm. -/
theorem rare_level (G : Gauge) (Cl : Clip) (c : ℝ) (j₀ L₀ k : ℕ) : ∃ b₁ : ℝ, ∀ (A : History G) (m N p : ℕ), A.Selected → m ≤ N →
    (A.levels.params m).clip = Cl → (A.levels.params m).paths ≤ c → A.levels.clock.J m ≤ j₀ → (∀ j < m, (A.S.block j).val ≤ L₀) →
    need j₀ < ((A.S.denominator m).val : ℝ) → ((A.S.side m p).val : ℝ) ≤ A.levels.clock.hatBeta m → b₁ ≤ A.levels.clock.hatBeta m →
    ∫ V in Large G (A.S.side m p) (√(mm (A.levels.clock.hatBeta m) / A.levels.clock.hatBeta m)), (A.rep N p m).eval V ∂prior G (A.S.side m p) ≤
      Real.exp (-(Real.log (A.levels.clock.hatBeta m)) ^ k) * partition G (A.S.side N p) (A.β N p N) := by
  obtain ⟨b₁, H⟩ := rare_strong G Cl c j₀ L₀
  have hs : 0 < strength Cl := strength_pos Cl
  obtain ⟨b₂, hb₂⟩ := eventually_atTop.1 (ev_sqrt_mm 0 0 (strength Cl / 4) (by positivity) k)
  refine ⟨max b₁ b₂, fun A m N p hA hm h1 h2 h3 h4 h5 h6 h7 => (H A m N p hA hm h1 h2 h3 h4 h5 h6 ((le_max_left _ _).trans h7)).trans
    (mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 (neg_le_neg ?_)) (partition_pos _).le)⟩
  have h := hb₂ _ ((le_max_right _ _).trans h7)
  linarith

/-- **The same for the histories of YM-R110xz**, at a level of the first stage whose side lies between `bar^(1/8)` and `bar^(1/4)`. -/
theorem rare_first (G : Gauge) (hG : 0 ≤ G.slopeConstant) (Cl : Clip) (σ c θ₀ Cq : ℝ) (q j₀ L₀ k : ℕ) : ∃ β₁ : ℝ, ∀ (A : History G) (p : ℕ),
    First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar → ∀ m N : ℕ, m ≤ N → A.levels.clock.J m = A.levels.clock.J 0 →
    A.levels.clock.J 0 ≤ j₀ → (∀ j < m, (A.S.block j).val ≤ L₀) → A.levels.clock.bar ^ (1 / 8 : ℝ) ≤ ((A.S.side m p).val : ℝ) →
    ((A.S.side m p).val : ℝ) ≤ A.levels.clock.bar ^ (1 / 4 : ℝ) →
    ∫ V in Large G (A.S.side m p) (√(mm (A.levels.clock.hatBeta m) / A.levels.clock.hatBeta m)), (A.rep N p m).eval V ∂prior G (A.S.side m p) ≤
      Real.exp (-(Real.log A.levels.clock.bar) ^ k) * partition G (A.S.side N p) (A.β N p N) := by
  obtain ⟨b₁, H⟩ := rare_level G Cl c j₀ L₀ k
  obtain ⟨b₂, hb₂⟩ := eventually_atTop.1 (ev_power (need j₀ * Cq) q)
  refine ⟨max b₁ b₂, fun A p F hb m N hm hJ hj hL h8 h4 => ?_⟩
  have hbar1 : 1 < A.levels.clock.bar := by rw [← A.hatBeta_zero]; exact A.levels.fits.delayed 0
  have hbar : A.levels.clock.bar ≤ A.levels.clock.hatBeta m := by
    have hsc : 0 ≤ A.S.scale m := by
      have e : A.S.scale m = Real.log ((A.S.denominator m).val : ℝ) := by simp [Schedule.scale, Schedule.a]
      rw [e]
      exact Real.log_nonneg (by exact_mod_cast (A.S.denominator m).pos)
    unfold Calendar.hatBeta
    exact le_add_of_nonneg_right (mul_nonneg hG hsc)
  have hpar : A.levels.params m = A.levels.params 0 := by
    change A.levels.clock.stage (A.levels.clock.J m) = A.levels.clock.stage (A.levels.clock.J 0)
    rw [hJ]
  have hP : (0 : ℝ) < ((A.S.period p).val : ℝ) := by exact_mod_cast (A.S.period p).pos
  have hside : ((A.S.side m p).val : ℝ) = ((A.S.period p).val : ℝ) * ((A.S.denominator m).val : ℝ) := by
    simp [Schedule.side]
  have hN := need_ge j₀
  have hden : need j₀ < ((A.S.denominator m).val : ℝ) := by
    have k1 := hb₂ _ ((le_max_right _ _).trans hb)
    have k2 : need j₀ * ((A.S.period p).val : ℝ) ≤ need j₀ * Cq * Real.log A.levels.clock.bar ^ q := by
      rw [mul_assoc]; exact mul_le_mul_of_nonneg_left F.period_le (by linarith)
    have k3 : need j₀ * ((A.S.period p).val : ℝ) < ((A.S.denominator m).val : ℝ) * ((A.S.period p).val : ℝ) := by
      calc need j₀ * ((A.S.period p).val : ℝ) ≤ need j₀ * Cq * Real.log A.levels.clock.bar ^ q := k2
        _ < A.levels.clock.bar ^ (1 / 8 : ℝ) := k1
        _ ≤ ((A.S.side m p).val : ℝ) := h8
        _ = ((A.S.denominator m).val : ℝ) * ((A.S.period p).val : ℝ) := by rw [hside, mul_comm]
    exact lt_of_mul_lt_mul_right k3 hP.le
  have hn : ((A.S.side m p).val : ℝ) ≤ A.levels.clock.hatBeta m := by
    refine (h4.trans ?_).trans hbar
    calc A.levels.clock.bar ^ (1 / 4 : ℝ) ≤ A.levels.clock.bar ^ (1 : ℝ) := Real.rpow_le_rpow_of_exponent_le hbar1.le (by norm_num)
      _ = A.levels.clock.bar := Real.rpow_one _
  have h := H A m N p F.selected hm (by rw [hpar]; exact F.clip_eq) (by rw [hpar]; exact F.paths_eq.le) (hJ.le.trans hj) hL hden hn
    (((le_max_left _ _).trans hb).trans hbar)
  refine h.trans (mul_le_mul_of_nonneg_right (Real.exp_le_exp.2 (neg_le_neg ?_)) (partition_pos _).le)
  exact pow_le_pow_left₀ (Real.log_nonneg hbar1.le) (Real.log_le_log (zero_lt_one.trans hbar1) hbar) k

/-- **What the bridge needs**: `(1 - T) ρ_m` over any set of fields, in particular over every sector. -/
theorem rare_rest (G : Gauge) (hG : 0 ≤ G.slopeConstant) (Cl : Clip) (σ c θ₀ Cq : ℝ) (q j₀ L₀ k : ℕ) : ∃ β₁ : ℝ, ∀ (A : History G) (p : ℕ),
    First A Cl σ c θ₀ Cq q p → β₁ ≤ A.levels.clock.bar → ∀ m N : ℕ, m ≤ N → A.levels.clock.J m = A.levels.clock.J 0 →
    A.levels.clock.J 0 ≤ j₀ → (∀ j < m, (A.S.block j).val ≤ L₀) → A.levels.clock.bar ^ (1 / 8 : ℝ) ≤ ((A.S.side m p).val : ℝ) →
    ((A.S.side m p).val : ℝ) ≤ A.levels.clock.bar ^ (1 / 4 : ℝ) → ∀ T : Config G (A.S.side m p) → ℝ, (∀ V, 0 ≤ T V) → (∀ V, T V ≤ 1) →
    (∀ V, (∀ f : Face (Per (A.S.side m p)),
      G.chord (faceValue V f) ≤ √(mm (A.levels.clock.hatBeta m) / A.levels.clock.hatBeta m)) → T V = 1) →
    ∀ S : Set (Config G (A.S.side m p)), ∫ V in S, (1 - T V) * (A.rep N p m).eval V ∂prior G (A.S.side m p) ≤
      Real.exp (-(Real.log A.levels.clock.bar) ^ k) * partition G (A.S.side N p) (A.β N p N) := by
  obtain ⟨β₁, H⟩ := rare_first G hG Cl σ c θ₀ Cq q j₀ L₀ k
  exact ⟨β₁, fun A p F hb m N hm hJ hj hL h8 h4 T h0 h1 hT S =>
    (rest_le F.selected hm S h0 h1 hT).trans (H A p F hb m N hm hJ hj hL h8 h4)⟩
end YM.Rare
#print axioms YM.Rare.block_level
#print axioms YM.Rare.treasury_le
#print axioms YM.Rare.face_le
#print axioms YM.Rare.large_ite
#print axioms YM.Rare.rest_le
#print axioms YM.Rare.rare_strong
#print axioms YM.Rare.rare_level
#print axioms YM.Rare.rare_first
#print axioms YM.Rare.rare_rest
