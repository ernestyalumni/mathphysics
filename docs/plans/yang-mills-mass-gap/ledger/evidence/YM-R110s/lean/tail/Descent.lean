import YM.UVExtension.Orchard.Racks
import Rate
import DescentCore
import ActionBounds
/-!
# YM-R110s: the integral of any density that starts next to a real one

`S : Uses R hG` is the source's package for all real histories.  A pair `x` of regular terms and cluster weights at level `m`, of
norm at most `soft`, together with the coupling and the vacuum energy of the real history gives a density.  It need not be
positive.  The steps of the source take it down to level `0` and do not change its integral.  There the lattice of the cube is
small.  Result (`descent`):

  `∫ (density of x) ≤ exp (startErr + ∑ i < m, stepErr i) * ∫ (real density)`.

`stepErr` and `startErr` contain only the constants of the source.  The induction is `Descent.descend`; the comparison of the
vacuum energies uses `rate_diff` (two pairs at the same coupling) and `blank_step` (the empty pair at two couplings).
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
namespace YM.RGComparison.Core16.Unmarked
open Function Filter Lattice RG Pressure Pressure.Testing Tree Wilson Finset
open Push Push.AbsoluteSums Precision Exterior Next.Fluctuations SectorMeasure Work.E03 Work.F03
open ConnectedActivityE6 Channel Oriented SliceRows Control Window Coat DataKernel Pulse Animals
open PhysicalNext PhysicalNext.Repeat
open Further.PhysicalPeriodLimitF933 Macrame Bloch Laurent Shell Census Raw Footprint Matter Deck Mint Greenbelt
open Poll Pond MeasureTheory ProbabilityTheory Stellar Gas Ursell Trees Blaze March
open AnalyticBridge VerifiedReset Collection Quotes Next.Scheduling Extra.Iteration Song Geo RG.Shoot
open Push.Uniform Brush Blaze.Frond Sienna Fare Lapis Metric Further.LogJets Height Input Org Supply Pane Slide
open Push.PriceCompiler ThroughLaunch Height Opera Boulevard Marlin Lantern Trio Roof Roost
open Progress.DirectedRecipe Time Rain
open UVExtension UVExtension.Guild UVExtension.Concert UVExtension.Spire UVExtension.Dales UVExtension.Camp.Cart
open UVExtension.Oriel
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ContDiff Interval InnerProductSpace

variable {G : Gauge} {X:Metals G} {D:Rolls X.p} {A : Alloy X D} {R:Factor A} {hG:G.Simple}
variable (S:Uses R hG) (N n:ℕ)
local notation "a!" => A.B.a

/-- Number of sites of level `i`. -/
def vol (a : Levels G) (n i : ℕ) : ℝ := (Fintype.card (Site (a.S.side i n)) : ℝ)

theorem vol_pos (a : Levels G) (n i : ℕ) : 0 < vol a n i := by
  unfold vol; exact_mod_cast Fintype.card_pos

/-! ## One density -/
section one
variable {S N n} {i : ℕ}

theorem favored_of {x : Render S i N n} (hx : credit S x ≤ UVExtension.Camp.soft) : Favored x :=
  hx.trans_lt (by norm_num [UVExtension.Camp.soft, UVExtension.Oriel.rim])

theorem lawful (hi : i ≤ N) {x : Render S i N n} (hx : Favored x) (β s : ℝ) :
    (enact x β s).Lawful ((a!).params i).width ((a!).params i).paths ((a!).clock.loopCap i) ((a!).clock.allowance i)
      ((a!).clock.forcedAllowance i) := ⟨A.B.support.cap N i hi, valid hx⟩

theorem enact_scalar (x : Render S i N n) (β s : ℝ) : (enact x β s).scalar = s * vol a! n i := rfl

theorem eval_shift (x : Render S i N n) (β s s' : ℝ) (U : Config G ((a!).S.side i n)) :
    (enact x β s).eval U = Real.exp ((s - s') * vol a! n i) * (enact x β s').eval U := by
  change Real.exp (s * vol a! n i - _ - _) * _ = Real.exp _ * (Real.exp (s' * vol a! n i - _ - _) * _)
  rw [← mul_assoc, ← Real.exp_add]
  congr 2
  change s * vol a! n i - (enact x β s').path.inChannels (enact x β s').clip (enact x β s').p (enact x β s').beta U -
    (enact x β s').activities.additive (enact x β s').p U = (s - s') * vol a! n i + (s' * vol a! n i -
      (enact x β s').path.inChannels (enact x β s').clip (enact x β s').p (enact x β s').beta U -
        (enact x β s').activities.additive (enact x β s').p U)
  ring

theorem integrable_enact (hi : i ≤ N) {x : Render S i N n} (hx : Favored x) (β s : ℝ) :
    Integrable (enact x β s).eval (prior G ((a!).S.side i n)) := ((enact x β s).envelope (lawful hi hx β s)).integrable _

/-- The integral of the density of a pair. -/
def total (x : Render S i N n) (β s : ℝ) : ℝ := ∫ U, (enact x β s).eval U ∂(prior G ((a!).S.side i n))
end one

/-! ## One step -/
section step
variable {S N n} {i : ℕ} (hi : i < N) {x x' : Render S (i+1) N n} {β β' : ℝ}
  (hk : UVExtension.Lamppost.InsideB (hat S (i+1)) β) (hx : Favored x) (hx' : Favored x')
include hi hk hx

theorem run_eval (s : ℝ) : (run hi x β s).eval = ((a!).clock.op i n).push β (enact x β s).eval :=
  (accounted hi x s (favor_box hk hx)).1

theorem run_lawful (s : ℝ) : (run hi x β s).Lawful ((a!).params i).width ((a!).params i).paths ((a!).clock.loopCap i)
    ((a!).clock.allowance i) ((a!).clock.forcedAllowance i) := (accounted hi x s (favor_box hk hx)).2.1

theorem total_run (s : ℝ) : total x β s = total (course hi x β) (β + surge hi x β) (flatRate a! i n (enact x β s)) := by
  have h1 := StepData.push_integral ((a!).transition_mass i n β) _ (integrable_enact (Nat.succ_le_of_lt hi) hx β s)
  rw [← run_eval hi hk hx s] at h1
  exact h1.symm

theorem push_flat (s : ℝ) : ((a!).clock.op i n).push β (enact x β s).eval 1 = Real.exp (run hi x β s).scalar := by
  rw [← run_eval hi hk hx s]; exact SectorNext.Vacuum.flat_density _ (run_lawful hi hk hx s)

theorem push_flat_pos (s : ℝ) : 0 < ((a!).clock.op i n).push β (enact x β s).eval 1 := by
  rw [push_flat hi hk hx s]; exact Real.exp_pos _

omit hi hk hx in
theorem flatRate_log (s : ℝ) : vol a! n i * flatRate a! i n (enact x β s) =
    Real.log (((a!).clock.op i n).push β (enact x β s).eval 1) := by
  have h0 := (vol_pos a! n i).ne'
  change vol a! n i * (Real.log (((a!).clock.op i n).push β (enact x β s).eval 1) / vol a! n i) = _
  field_simp

theorem rate_shift (s s' : ℝ) : vol a! n i * flatRate a! i n (enact x β s) =
    vol a! n i * flatRate a! i n (enact x β s') + (s - s') * vol a! n (i+1) := by
  have h1 : ((a!).clock.op i n).push β (enact x β s).eval 1 =
      Real.exp ((s - s') * vol a! n (i+1)) * ((a!).clock.op i n).push β (enact x β s').eval 1 := by
    unfold StepData.push
    rw [← integral_const_mul]
    refine integral_congr_ae (Filter.Eventually.of_forall fun U => ?_)
    simp only [smul_eq_mul]
    rw [eval_shift x β s s' U]
    ring
  rw [flatRate_log, flatRate_log, h1, Real.log_mul (Real.exp_pos _).ne' (push_flat_pos hi hk hx s').ne', Real.log_exp]
  ring

include hx' in
/-- Two pairs at the same coupling. -/
theorem rate_pair (s : ℝ) : |flatRate a! i n (enact x β s) - flatRate a! i n (enact x' β s)| ≤ 2 * Time.forecastE a! i := by
  let H := (S.fits N n).charts i hi
  exact rate_diff R hi H.atTopH H.W H.k (P₁ := enact x β s) (P₂ := enact x' β s) rfl rfl
    (H.oracle R ((S.fits N n).W (i+1)) (favor_box hk hx) s) (H.oracle R ((S.fits N n).W (i+1)) (favor_box hk hx') s)
    S.grove.pledge H.hr hG rfl rfl
end step

/-! ## The empty pair at two couplings -/
section empty
variable {S N n} {i : ℕ}

theorem credit_zero : credit S (0 : Render S i N n) = 0 := by
  unfold credit; rw [map_zero, norm_zero]

theorem favored_zero : Favored (0 : Render S i N n) :=
  favored_of (by rw [credit_zero]; norm_num [UVExtension.Camp.soft, UVExtension.Oriel.rim])

theorem blank_enact (β s : ℝ) : YM.Sectors.Coupling.Blank (enact (0 : Render S i N n) β s) := ⟨fun _ _ => rfl, fun _ _ => rfl⟩

/-- All terms of the density of level `i` that are not the action near a flat field, per site. -/
def levelCost (a : Levels G) (i : ℕ) : ℝ :=
  a.clock.allowance i + PathData.loopsPrice (a.budget i) (2 * a.clock.hatBeta i) (a.params i).paths (a.clock.loopCap i) +
    a.clock.forcedAllowance i

theorem paths_nonneg {P : PathData G} {σ A' Λ : ℝ} {C : Clip} (h : P.Bounds C σ A' Λ) : 0 ≤ A' ∧ 0 ≤ Λ :=
  ⟨(tsum_nonneg h.three.1).trans h.three.2.2, (tsum_nonneg h.two.1).trans h.two.2.2⟩

theorem loops_mono (p : BudgetPoint) {β β' A' Λ : ℝ} (hA : 0 ≤ A') (h : β ≤ β') :
    PathData.loopsPrice p β A' Λ ≤ PathData.loopsPrice p β' A' Λ := by
  unfold PathData.loopsPrice
  have h3 : 0 ≤ A' * p.threshold^3 + A' * p.threshold^4 := by have := p.threshold_pos; positivity
  linarith [mul_le_mul_of_nonneg_right h h3]

theorem loops_nonneg (p : BudgetPoint) {β A' Λ : ℝ} (hA : 0 ≤ A') (hΛ : 0 ≤ Λ) (h : 0 ≤ β) :
    0 ≤ PathData.loopsPrice p β A' Λ := by
  unfold PathData.loopsPrice; have := p.threshold_pos; positivity

variable (S) in
theorem cost_le (hi : i ≤ N) (x : Render S i N n) {β : ℝ} (h0 : 0 ≤ β) (h1 : β ≤ 2 * (a!).clock.hatBeta i) (s : ℝ) :
    0 ≤ (enact x β s).exCost ((a!).params i).paths ((a!).clock.loopCap i) ((a!).clock.allowance i) ∧
    (enact x β s).exCost ((a!).params i).paths ((a!).clock.loopCap i) ((a!).clock.allowance i) +
      (a!).clock.forcedAllowance i ≤ levelCost a! i := by
  obtain ⟨hA, hΛ⟩ := paths_nonneg (A.B.support.cap N i hi)
  have hf := UVExtension.Dales.fundedP i a!
  have h2 := loops_nonneg ((a!).budget i) hA hΛ h0
  have h3 := loops_mono ((a!).budget i) (Λ := (a!).clock.loopCap i) hA h1
  change 0 ≤ (a!).clock.allowance i + PathData.loopsPrice ((a!).budget i) β _ _ ∧
    (a!).clock.allowance i + PathData.loopsPrice ((a!).budget i) β _ _ + _ ≤ _
  constructor
  · linarith [hf.1]
  · unfold levelCost; linarith

/-- The error of one step from the change `d` of the coupling. -/
def driftErr (a : Levels G) (n : ℕ) (d : ℝ) (i : ℕ) : ℝ :=
  d * (vol a n (i+1) * YM.Sectors.Coupling.slopeBudget (a.params (i+1)).clip (a.params (i+1)).paths (a.budget (i+1)).threshold) +
    d / (a.clock.hatBeta (i+1) / 2) * (YM.Sectors.Coupling.bonds (a.S.side i n) *
      SectorNext.Vacuum.shellBill G (a.clock.op i n) (2 * a.clock.hatBeta (i+1)) + vol a n i * levelCost a i)

variable (hi : i < N) {β β' d : ℝ}

theorem rate_blank (hk : UVExtension.Lamppost.InsideB (hat S (i+1)) β) (hk' : UVExtension.Lamppost.InsideB (hat S (i+1)) β')
    (hd : |β - β'| ≤ d) (hl : UVExtension.Lamppost.InsideB (hat S i) (β' + surge hi (0 : Render S (i+1) N n) β')) (s : ℝ) :
    vol a! n i * flatRate a! i n (enact (0 : Render S (i+1) N n) β s) ≤
      vol a! n i * flatRate a! i n (enact (0 : Render S (i+1) N n) β' s) + driftErr a! n d i := by
  have hY : 1 < hat S (i+1) := (a!).fits.delayed (i+1)
  have hY0 : 1 < hat S i := (a!).fits.delayed i
  have b0 : 0 < β := by linarith [hk.1]
  have b0' : 0 < β' := by linarith [hk'.1]
  have c0 : 0 ≤ β' + surge hi (0 : Render S (i+1) N n) β' := by linarith [hl.1]
  have c1 : β' + surge hi (0 : Render S (i+1) N n) β' ≤ 2 * (a!).clock.hatBeta i := by
    have := hl.2; change _ ≤ 7/4 * (a!).clock.hatBeta i at this; change 1 < (a!).clock.hatBeta i at hY0; linarith
  have z0 : Favored (0 : Render S (i+1) N n) := favored_zero
  obtain ⟨hA, hΛ⟩ := paths_nonneg (A.B.support.cap N (i+1) hi)
  obtain ⟨k1, k2⟩ := cost_le S hi.le (course hi (0 : Render S (i+1) N n) β') c0 c1
    (flatRate a! i n (enact (0 : Render S (i+1) N n) β' s))
  have key := YM.Sectors.Coupling.blank_step ((a!).clock.op i n) ((a!).blocks i n).branches
    (blank_enact (S := S) (N := N) (n := n) (i := i+1) β s) (blank_enact β' s) rfl rfl rfl rfl
    (lawful (Nat.succ_le_of_lt hi) z0 β s) (lawful (Nat.succ_le_of_lt hi) z0 β' s) (run_lawful hi hk' z0 s)
    (UVExtension.Dales.fundedP i a!).2.le b0 b0' c0 k1 (run_eval hi hk' z0 s) (push_flat_pos hi hk z0 s)
    (SectorNext.Vacuum.flat_density _ (run_lawful hi hk' z0 s))
  rw [flatRate_log, flatRate_log]
  have d0 : 0 ≤ d := (abs_nonneg _).trans hd
  have q0 : 0 ≤ YM.Sectors.Coupling.slopeBudget ((a!).params (i+1)).clip ((a!).params (i+1)).paths ((a!).budget (i+1)).threshold := by
    have t0 := ((a!).budget (i+1)).threshold_pos
    have e0 := ((a!).params (i+1)).clip.quadratic_pos
    unfold YM.Sectors.Coupling.slopeBudget baseBudget
    positivity
  have s1 : SectorNext.Vacuum.shellBill G ((a!).clock.op i n) β' ≤
      SectorNext.Vacuum.shellBill G ((a!).clock.op i n) (2 * (a!).clock.hatBeta (i+1)) := by
    unfold SectorNext.Vacuum.shellBill
    have h7 : β' ≤ 2 * (a!).clock.hatBeta (i+1) := by
      have := hk'.2; change β' ≤ 7/4 * (a!).clock.hatBeta (i+1) at this; change 1 < (a!).clock.hatBeta (i+1) at hY; linarith
    rw [abs_of_pos b0', abs_of_nonneg (b0'.le.trans h7)]
    have h8 : Real.log (4*(1+β')) ≤ Real.log (4*(1+2 * (a!).clock.hatBeta (i+1))) :=
      Real.log_le_log (by linarith) (by linarith)
    have h9 : (0:ℝ) ≤ Module.finrank ℝ G.Mat := Nat.cast_nonneg _
    linarith [mul_le_mul_of_nonneg_left h8 h9]
  have h10 : 0 ≤ YM.Sectors.Coupling.bonds ((a!).S.side i n) *
      SectorNext.Vacuum.shellBill G ((a!).clock.op i n) (2 * (a!).clock.hatBeta (i+1)) + vol a! n i * levelCost a! i := by
    have h11 : 0 ≤ SectorNext.Vacuum.shellBill G ((a!).clock.op i n) (2 * (a!).clock.hatBeta (i+1)) := by
      unfold SectorNext.Vacuum.shellBill
      have h12 : 0 ≤ Real.log (4*(1+|2 * (a!).clock.hatBeta (i+1)|)) :=
        Real.log_nonneg (by have := abs_nonneg (2 * (a!).clock.hatBeta (i+1)); linarith)
      have h13 := ((a!).clock.op i n).kernel.penalty_pos
      positivity
    have h14 := (vol_pos a! n i).le
    have h15 : 0 ≤ levelCost a! i := by linarith [(UVExtension.Dales.fundedP i a!).2]
    positivity
  have h16 : |β - β'| / β' ≤ d / ((a!).clock.hatBeta (i+1) / 2) := by
    have := hk'.1; change 5/8 * (a!).clock.hatBeta (i+1) ≤ β' at this; change 1 < (a!).clock.hatBeta (i+1) at hY
    exact div_le_div₀ d0 hd (by linarith) (by linarith)
  have t1 : |β - β'| * (vol a! n (i+1) *
      YM.Sectors.Coupling.slopeBudget ((a!).params (i+1)).clip ((a!).params (i+1)).paths ((a!).budget (i+1)).threshold) ≤
      d * (vol a! n (i+1) *
      YM.Sectors.Coupling.slopeBudget ((a!).params (i+1)).clip ((a!).params (i+1)).paths ((a!).budget (i+1)).threshold) :=
    mul_le_mul_of_nonneg_right hd (mul_nonneg (vol_pos a! n (i+1)).le q0)
  have t2 : |β - β'| / β' * (YM.Sectors.Coupling.bonds ((a!).S.side i n) *
      SectorNext.Vacuum.shellBill G ((a!).clock.op i n) β' + vol a! n i *
        ((enact (course hi (0 : Render S (i+1) N n) β') (β' + surge hi (0 : Render S (i+1) N n) β')
          (flatRate a! i n (enact (0 : Render S (i+1) N n) β' s))).exCost ((a!).params i).paths ((a!).clock.loopCap i)
            ((a!).clock.allowance i) + (a!).clock.forcedAllowance i)) ≤
      d / ((a!).clock.hatBeta (i+1) / 2) * (YM.Sectors.Coupling.bonds ((a!).S.side i n) *
        SectorNext.Vacuum.shellBill G ((a!).clock.op i n) (2 * (a!).clock.hatBeta (i+1)) + vol a! n i * levelCost a! i) := by
    refine mul_le_mul h16 (add_le_add ?_ ?_) ?_ ?_
    · exact mul_le_mul_of_nonneg_left s1 (Nat.cast_nonneg _)
    · exact mul_le_mul_of_nonneg_left k2 (vol_pos a! n i).le
    · have h17 : 0 ≤ SectorNext.Vacuum.shellBill G ((a!).clock.op i n) β' := by
        unfold SectorNext.Vacuum.shellBill
        have h12 : 0 ≤ Real.log (4*(1+|β'|)) := Real.log_nonneg (by have := abs_nonneg β'; linarith)
        have h13 := ((a!).clock.op i n).kernel.penalty_pos
        positivity
      have h18 := (vol_pos a! n i).le
      have h19 := (UVExtension.Dales.fundedP i a!).2.le
      have h20 : (0:ℝ) ≤ YM.Sectors.Coupling.bonds ((a!).S.side i n) := Nat.cast_nonneg _
      exact add_nonneg (mul_nonneg h20 h17) (mul_nonneg h18 (add_nonneg k1 h19))
    · exact div_nonneg d0 (by change 1 < (a!).clock.hatBeta (i+1) at hY; linarith)
  have key' : Real.log (((a!).clock.op i n).push β (enact (0 : Render S (i+1) N n) β s).eval 1) -
      Real.log (((a!).clock.op i n).push β' (enact (0 : Render S (i+1) N n) β' s).eval 1) ≤
      |β - β'| * (vol a! n (i+1) *
        YM.Sectors.Coupling.slopeBudget ((a!).params (i+1)).clip ((a!).params (i+1)).paths ((a!).budget (i+1)).threshold) +
      |β - β'| / β' * (YM.Sectors.Coupling.bonds ((a!).S.side i n) *
        SectorNext.Vacuum.shellBill G ((a!).clock.op i n) β' + vol a! n i *
          ((enact (course hi (0 : Render S (i+1) N n) β') (β' + surge hi (0 : Render S (i+1) N n) β')
            (flatRate a! i n (enact (0 : Render S (i+1) N n) β' s))).exCost ((a!).params i).paths ((a!).clock.loopCap i)
              ((a!).clock.allowance i) + (a!).clock.forcedAllowance i)) := key
  unfold driftErr
  linarith [key', t1, t2]
end empty

/-! ## The real history -/
section real
variable (b : ℝ)

def realX (i : ℕ) : Render S i N n := (S.fits N n).Rest (S.cart N n) S.grove.coins b i
def realB (i : ℕ) : ℝ := (S.fits N n).Third (S.cart N n) S.grove.coins b i
def realS (i : ℕ) : ℝ := (S.fits N n).Sail (S.cart N n) S.grove.coins b i

theorem real_beat (i : ℕ) : S.realBeat b N n i = enact (realX S N n b i) (realB S N n b i) (realS S N n b i) := rfl

variable {b}

theorem real_shot (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) : (S.fits N n).Shot (realX S N n b) (realB S N n b) (realS S N n b) :=
  ((S.fits N n).acts (S.cart N n) (S.token N n) S.grove.coins hb).1

theorem real_credit (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {i : ℕ} (hi : i ≤ N) : credit S (realX S N n b i) ≤ UVExtension.Camp.soft := by
  have h := ((S.fits N n).riversV (S.cart N n) S.grove.coins i hi).2 b hb
  rw [((S.fits N n).really (S.cart N n) (S.token N n) S.grove.coins hb i hi).2] at h
  exact h

theorem real_favored (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {i : ℕ} (hi : i ≤ N) : Favored (realX S N n b i) := favored_of (real_credit S N n hb hi)

theorem real_step (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {i : ℕ} (hi : i < N) : enact (realX S N n b i) (realB S N n b i) (realS S N n b i) =
    run hi (realX S N n b (i+1)) (realB S N n b (i+1)) (realS S N n b (i+1)) := by
  have hs := real_shot S N n hb
  exact (hs.passes i hi).trans (operated hi _ _ (hs.alive (i+1) hi)).symm

theorem real_down (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {i : ℕ} (hi : i < N) : realB S N n b i =
    realB S N n b (i+1) + surge hi (realX S N n b (i+1)) (realB S N n b (i+1)) :=
  congrArg RG.Rep.beta (real_step S N n hb hi)

theorem real_rate (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {i : ℕ} (hi : i < N) : realS S N n b i =
    flatRate a! i n (enact (realX S N n b (i+1)) (realB S N n b (i+1)) (realS S N n b (i+1))) :=
  congrArg RG.Rep.v (real_step S N n hb hi)

/-- The real coupling stays next to the planned one. -/
theorem real_plan (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {i : ℕ} (hi : i ≤ N) : |realB S N n b i - UVExtension.Camp.slope a! (A.B.kin.alpha N) i| ≤
    UVExtension.Camp.pulse a! i * UVExtension.Camp.rad := by
  have hp := UVExtension.Camp.pulse_pos a! i
  have h := ((S.fits N n).really (S.cart N n) (S.token N n) S.grove.coins hb i hi).1
  have h1 : ((realB S N n b i - UVExtension.Camp.slope a! (A.B.kin.alpha N) i : ℝ) : ℂ) = (UVExtension.Camp.pulse a! i : ℂ) *
      UVExtension.Camp.Cart.node N ((S.fits N n).sonnet (S.cart N n) S.grove.coins b) i hi := by
    have h2 : (realB S N n b i : ℂ) = ↑(UVExtension.Camp.slope a! (A.B.kin.alpha N) i) + (UVExtension.Camp.pulse a! i : ℂ) *
      UVExtension.Camp.Cart.node N ((S.fits N n).sonnet (S.cart N n) S.grove.coins b) i hi := h.symm
    rw [Complex.ofReal_sub, h2, add_sub_cancel_left]
  have h3 := congrArg norm h1
  rw [Complex.norm_real, norm_mul, Complex.norm_real, Real.norm_of_nonneg hp.le, Real.norm_eq_abs] at h3
  rw [h3]
  refine mul_le_mul_of_nonneg_left ?_ hp.le
  exact (norm_le_pi_norm _ _).trans (mem_closedBall_zero_iff.mp ((S.fits N n).glint (S.cart N n) S.grove.coins b hb))

/-- Couplings next to the real one are inside the band in which the comparison step holds. -/
theorem near_inside (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {i : ℕ} (hi : i ≤ N) {β d : ℝ} (hd : d ≤ (a!).clock.bar / 32) (h : |β - realB S N n b i| ≤ d) :
    UVExtension.Lamppost.InsideB (hat S i) β := by
  have h1 := real_plan S N n hb hi
  have h2 := UVExtension.Camp.traces a! (RG.Shoot.Drifting.pay A.B.valid) (N := N) (β := UVExtension.Camp.slope a! (A.B.kin.alpha N))
    (δ := 0) (by rw [UVExtension.Camp.first, sub_self, abs_zero]) (fun j hj => by
      have h3 := A.B.support.kinetic N j hj
      rw [show UVExtension.Camp.slope a! (A.B.kin.alpha N) (j+1) - UVExtension.Camp.slope a! (A.B.kin.alpha N) j -
        G.slopeConstant * Real.log ((a!).S.block j).val =
        -(A.B.kin.alpha N j + G.slopeConstant * Real.log ((a!).S.block j).val) by
          linarith only [UVExtension.Camp.plus (α := A.B.kin.alpha N) a! j], abs_neg]
      linarith only [h3]) hi
  have h4 := UVExtension.Camp.pulse_falls a! i
  have h5 := UVExtension.Camp.pulse_pos a! i
  have h6 := mul_nonneg (Gauge.slopeConstant_pos hG).le (RG.Shoot.scale_nn a! i)
  have h7 := (a!).clock.bar_pos
  have e : (a!).clock.hatBeta i = (a!).clock.bar + G.slopeConstant * (a!).S.scale i := rfl
  have h8 : UVExtension.Camp.pulse a! i * UVExtension.Camp.rad ≤ (a!).clock.hatBeta i / 524288 := by
    have h9 : UVExtension.Camp.rad = 1/524288 := by norm_num [UVExtension.Camp.rad, UVExtension.Oriel.rim]
    rw [h9]; linarith
  rw [e] at h8 h2
  have k := abs_le.1 h
  have k1 := abs_le.1 (h1.trans h8)
  have k2 := abs_le.1 h2
  change 5/8 * (a!).clock.hatBeta i ≤ β ∧ β ≤ 7/4 * (a!).clock.hatBeta i
  rw [e]
  constructor <;> linarith [k.1, k.2, k1.1, k1.2, k2.1, k2.2]

theorem real_inside (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {i : ℕ} (hi : i ≤ N) : UVExtension.Lamppost.InsideB (hat S i) (realB S N n b i) :=
  near_inside S N n hb hi (d := 0) (by have := (a!).clock.bar_pos; positivity) (by rw [sub_self, abs_zero])

theorem real_nonneg (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {i : ℕ} (hi : i ≤ N) : ∀ U, 0 ≤ (enact (realX S N n b i) (realB S N n b i) (realS S N n b i)).eval U := by
  induction hi using Nat.decreasingInduction with
  | self =>
    intro U
    have h := (S.ticking N n hb).fromTop.raw
    rw [real_beat] at h
    rw [h]; exact (bare_pos _ U).le
  | of_succ i hi ih =>
    intro U
    rw [real_step S N n hb hi, run_eval hi (real_inside S N n hb hi) (real_favored S N n hb hi)]
    exact integral_nonneg fun V => mul_nonneg (StepData.density_positive ..) (ih V)

theorem real_total (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {i : ℕ} (hi : i ≤ N) : total (realX S N n b i) (realB S N n b i) (realS S N n b i) =
    total (realX S N n b 0) (realB S N n b 0) (realS S N n b 0) := by
  induction i with
  | zero => rfl
  | succ i ih =>
    rw [← ih (by omega), total_run hi (real_inside S N n hb hi) (real_favored S N n hb hi)]
    have h := real_step S N n hb (Nat.lt_of_succ_le hi)
    unfold total
    exact congrArg (fun Q : RG.Rep G ((a!).S.side i n) => ∫ U, Q.eval U ∂(prior G ((a!).S.side i n))) h.symm
end real

/-! ## The induction -/
section main
variable {b : ℝ}

/-- The sum of the errors of the couplings. -/
def driftSum (a : Levels G) (m : ℕ) : ℝ := ∑ k ∈ Finset.range m, 2 * UVExtension.Camp.worth a (k+1)

/-- The error of one step. -/
def stepErr (a : Levels G) (n m i : ℕ) : ℝ := vol a n i * (4 * Time.forecastE a i) + driftErr a n (driftSum a m) i

/-- The error at level `0`, where the integral is estimated directly. -/
def startErr (a : Levels G) (n : ℕ) : ℝ :=
  2 * (vol a n 0 * levelCost a 0) + vol a n 0 * (2 * a.clock.hatBeta 0 *
    baseBudget (a.params 0).clip (a.params 0).paths (a.clock.hatCoupling 0)) +
  YM.Sectors.Coupling.bonds (a.S.side 0 n) * Module.finrank ℝ G.Mat * Real.log (16 / a.clock.hatCoupling 0)

/-- The natural size of the fluctuations is below the threshold of a large plaquette. -/
theorem coupling_small (a : Levels G) (i : ℕ) : 0 < a.clock.hatCoupling i ∧ a.clock.hatCoupling i ≤ (a.budget i).threshold := by
  have h0 : 0 < a.clock.hatCoupling i := by
    unfold Calendar.hatCoupling
    exact inv_pos.2 (Real.sqrt_pos.2 (zero_lt_one.trans (a.fits.delayed i)))
  refine ⟨h0, ?_⟩
  change a.clock.hatCoupling i ≤ a.clock.hatCoupling i * a.clock.monitor i
  exact le_mul_of_one_le_right h0.le (Real.one_le_exp (sq_nonneg _))

/-- The errors of the couplings are positive. -/
theorem worth_nonneg (k : ℕ) : 0 ≤ UVExtension.Camp.worth a! k := (UVExtension.Camp.worth_pos a! k).le

/-- A coupling next to the real one lies in the allowed interval. -/
theorem slack_inside (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {m i : ℕ} (hi : i ≤ N) (hW : driftSum a! m ≤ (a!).clock.bar / 32) {β : ℝ}
    (h : |β - realB S N n b i| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m i) : UVExtension.Lamppost.InsideB (hat S i) β :=
  near_inside S N n hb hi ((YM.Sectors.Descent.room_le (worth_nonneg (A := A)) m i).trans hW) h

/-- One step does not lead out of the room. -/
theorem slack_step (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {m i : ℕ} (hW : driftSum a! m ≤ (a!).clock.bar / 32) (hi : i < N)
    (y : Render S (i+1) N n) (β : ℝ) (hy : credit S y ≤ UVExtension.Camp.soft)
    (hβ : |β - realB S N n b (i+1)| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m (i+1)) :
    |β + surge hi y β - realB S N n b i| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m i := by
  rw [real_down S N n hb hi]
  exact YM.Sectors.Descent.room_step hβ (earns hi y (slack_inside S N n hb (Nat.succ_le_of_lt hi) hW hβ) (favored_of hy)).2
    (earns hi (realX S N n b (i+1)) (real_inside S N n hb hi) (real_favored S N n hb hi)).2

/-- The vacuum energies of one step. -/
theorem vac_step (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {m i : ℕ} (hW : driftSum a! m ≤ (a!).clock.bar / 32) (hi : i < N) (him : i < m)
    (y : Render S (i+1) N n) (β s : ℝ) (hy : credit S y ≤ UVExtension.Camp.soft)
    (hβ : |β - realB S N n b (i+1)| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m (i+1)) :
    vol a! n i * (flatRate a! i n (enact y β s) - realS S N n b i) ≤
      vol a! n (i+1) * (s - realS S N n b (i+1)) + stepErr a! n m i := by
  have q1 := slack_inside S N n hb (Nat.succ_le_of_lt hi) hW hβ
  have q2 := real_inside S N n hb hi
  have f1 := favored_of hy
  have f2 := real_favored S N n hb hi
  have z : Favored (0 : Render S (i+1) N n) := favored_zero
  have p1 := (abs_le.1 (rate_pair hi q1 f1 z (realS S N n b (i+1)))).2
  have p2 := (abs_le.1 (rate_pair hi q2 z f2 (realS S N n b (i+1)))).2
  have h0 : credit S (0 : Render S (i+1) N n) ≤ UVExtension.Camp.soft := by
    rw [credit_zero]; norm_num [UVExtension.Camp.soft, UVExtension.Oriel.rim]
  have h1 : |realB S N n b (i+1) - realB S N n b (i+1)| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m (i+1) := by
    rw [sub_self, abs_zero]; exact YM.Sectors.Descent.room_nonneg (worth_nonneg (A := A)) him
  have l1 := slack_inside S N n hb hi.le hW (slack_step S N n hb hW hi 0 (realB S N n b (i+1)) h0 h1)
  have p3 := rate_blank hi q1 q2 (hβ.trans (YM.Sectors.Descent.room_le (worth_nonneg (A := A)) m (i+1))) l1 (realS S N n b (i+1))
  have p4 := rate_shift hi q1 f1 s (realS S N n b (i+1))
  have v0 := (vol_pos a! n i).le
  have r1 := mul_le_mul_of_nonneg_left p1 v0
  have r2 := mul_le_mul_of_nonneg_left p2 v0
  rw [real_rate S N n hb hi]
  have e : stepErr a! n m i = vol a! n i * (4 * Time.forecastE a! i) +
      driftErr a! n (∑ k ∈ Finset.range m, 2 * UVExtension.Camp.worth a! (k+1)) i := rfl
  rw [e]
  linarith only [r1, r2, p3, p4]

/-- The integral at level `0`. -/
theorem base_step (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {m : ℕ} (hW : driftSum a! m ≤ (a!).clock.bar / 32)
    (y : Render S 0 N n) (β s : ℝ) (hy : credit S y ≤ UVExtension.Camp.soft)
    (hβ : |β - realB S N n b 0| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m 0) :
    total y β s ≤ Real.exp (vol a! n 0 * (s - realS S N n b 0) + startErr a! n) *
      total (realX S N n b 0) (realB S N n b 0) (realS S N n b 0) := by
  have q1 := slack_inside S N n hb (Nat.zero_le N) hW hβ
  have q2 := real_inside S N n hb (Nat.zero_le N)
  have f1 := favored_of hy
  have f2 := real_favored S N n hb (Nat.zero_le N)
  have hY : 1 < (a!).clock.hatBeta 0 := (a!).fits.delayed 0
  have g1 : 0 ≤ β := by have := q1.1; change 5/8 * (a!).clock.hatBeta 0 ≤ β at this; linarith
  have g2 : β ≤ 2 * (a!).clock.hatBeta 0 := by have := q1.2; change β ≤ 7/4 * (a!).clock.hatBeta 0 at this; linarith
  have g3 : 0 ≤ realB S N n b 0 := by have := q2.1; change 5/8 * (a!).clock.hatBeta 0 ≤ _ at this; linarith
  have g4 : realB S N n b 0 ≤ 2 * (a!).clock.hatBeta 0 := by
    have := q2.2; change _ ≤ 7/4 * (a!).clock.hatBeta 0 at this; linarith
  have hf := (UVExtension.Dales.fundedP 0 a!).2.le
  have u1 := YM.Sectors.Coupling.mass_le (lawful (Nat.zero_le N) f1 β s) hf g1
  have u2 := (enact (realX S N n b 0) (realB S N n b 0) (realS S N n b 0)).denominator
    (lawful (Nat.zero_le N) f2 _ _) g3 ((a!).clock.hatCoupling 0) (coupling_small a! 0).1 (coupling_small a! 0).2
    (real_nonneg S N n hb (Nat.zero_le N))
  have c1 := (cost_le S (Nat.zero_le N) y g1 g2 s).2
  have c2 := (cost_le S (Nat.zero_le N) (realX S N n b 0) g3 g4 (realS S N n b 0)).2
  have v0 := (vol_pos a! n 0).le
  have b0 : 0 ≤ baseBudget ((a!).params 0).clip ((a!).params 0).paths ((a!).clock.hatCoupling 0) := by
    have := ((a!).params 0).clip.quadratic_pos; unfold baseBudget; positivity
  refine u1.trans ?_
  refine le_trans ?_ (mul_le_mul_of_nonneg_left u2 (Real.exp_pos _).le)
  rw [← Real.exp_add]
  apply Real.exp_le_exp.2
  rw [enact_scalar, enact_scalar]
  have m1 := mul_le_mul_of_nonneg_left c1 v0
  have m2 := mul_le_mul_of_nonneg_left c2 v0
  have m3 := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right g4 b0) v0
  have m4 := mul_nonneg v0 hf
  change s * vol a! n 0 + vol a! n 0 * _ ≤ vol a! n 0 * (s - _) + startErr a! n + (_ * vol a! n 0 - vol a! n 0 * (_ + realB S N n b 0 *
    baseBudget ((a!).params 0).clip ((a!).params 0).paths ((a!).clock.hatCoupling 0)) -
      (YM.Sectors.Coupling.bonds ((a!).S.side 0 n) : ℝ) * (Module.finrank ℝ G.Mat : ℝ) * Real.log (16 / (a!).clock.hatCoupling 0))
  unfold startErr
  linarith only [m1, m2, m3, m4]

end main
end YM.RGComparison.Core16.Unmarked
#print axioms YM.RGComparison.Core16.Unmarked.vac_step
#print axioms YM.RGComparison.Core16.Unmarked.base_step
