import DescentEnd
import Loud
/-!
# YM-R110s: the bound (M) for one real history, with explicit constants

`loud Q`: the integral of the density `Q` over the fields with a large plaquette, after every cluster weight has been replaced by
its supremum on the eligible fields.  This is `Z Phat` in the notation of the note.

`loud_real`: for a real history at a level `m < N`

  `loud ≤ forcing m / (soft * forcedAllowance m) * exp (startErr + ∑ i < m, stepErr i) * Z`.

`forcing m` is `exp (- g μ ^ 2)` with the threshold parameter `μ` of level `m + 1`, `forcedAllowance m` is `exp (- μ ^ (1/5))`.
The proof puts the majorant with the factor `q = soft * forcedAllowance m / forcing m` into `descent`.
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

section hat
variable {S N n} {i : ℕ}

/-- The pair in which every weight is replaced by `q` times its supremum on the eligible fields. -/
def hatPair (q : ℝ) (hq : 0 ≤ q) (x : Render S i N n) : Render S i N n :=
  ⟨(x.val.1, (YMR110s.majorant (UVExtension.Tabernacle.floor ((a!).budget i) x.val) ((a!).budget i) q).K), by
    obtain ⟨⟨a, w, H⟩, hm⟩ := ((S.fits N n).W i).income ((a!).budget i) x
    refine ⟨⟨a, q * w, YMR110s.majorant_valid hq H⟩, fun s b => ?_⟩
    obtain ⟨F, hF⟩ := hm s b
    exact ⟨YMR110s.majorantMoves q ((a!).budget i) F, hF⟩⟩

theorem hat_activities (q : ℝ) (hq : 0 ≤ q) (x : Render S i N n) (β s : ℝ) :
    (enact (hatPair q hq x) β s).activities = YMR110s.majorant (enact x β s).activities ((a!).budget i) q := rfl

theorem hat_exponent (q : ℝ) (hq : 0 ≤ q) (x : Render S i N n) (β s : ℝ) (U : Config G ((a!).S.side i n)) :
    (enact (hatPair q hq x) β s).exponent U = (enact x β s).exponent U := rfl

theorem credit_hat {q w : ℝ} (hq : 0 ≤ q) {x : Render S i N n} (hx : credit S x ≤ UVExtension.Camp.soft)
    (hw : (UVExtension.Tabernacle.floor ((a!).budget i) x.val).KBound ((a!).budget i) w)
    (h : q * w ≤ UVExtension.Camp.soft * (a!).clock.forcedAllowance i) :
    credit S (hatPair q hq x) ≤ UVExtension.Camp.soft := by
  have H := (costs x UVExtension.Camp.soft).1 hx
  have H' : (UVExtension.Tabernacle.floor ((a!).budget i) x.val).Valid ((a!).budget i)
    (UVExtension.Camp.soft * (a!).clock.allowance i) w := { H with boundK := hw }
  have H'' := YMR110s.majorant_valid hq H'
  obtain ⟨b, hb, hs⟩ := H''.boundK
  exact (costs (hatPair q hq x) UVExtension.Camp.soft).2
    { H'' with boundK := ⟨b, hb, fun y => ⟨(hs y).1, (hs y).2.1, (hs y).2.2.trans h⟩⟩ }

/-- The fields with a large plaquette against the integral of the majorant. -/
theorem loud_le (hi : i ≤ N) {q : ℝ} (hq : 1 ≤ q) {x : Render S i N n} (hx : Favored x)
    (hx' : credit S (hatPair q (zero_le_one.trans hq) x) ≤ UVExtension.Camp.soft) (β s : ℝ) :
    YMR110s.loud (enact x β s) ≤ q⁻¹ * total (hatPair q (zero_le_one.trans hq) x) β s := by
  have q0 : 0 ≤ q := zero_le_one.trans hq
  have hv := valid hx
  unfold YMR110s.loud total
  rw [← integral_const_mul]
  refine integral_mono_of_nonneg (Filter.Eventually.of_forall fun U => ?_)
    ((integrable_enact hi (favored_of hx') β s).const_mul _) (Filter.Eventually.of_forall fun U => ?_)
  · change (0:ℝ) ≤ if _ then _ else _
    split_ifs
    · exact le_rfl
    · exact mul_nonneg (Real.exp_pos _).le (YMR110s.majorant_gas_nonneg zero_le_one U)
  · change (if flags ((a!).budget i).threshold U = ∅ then (0:ℝ) else _) ≤ q⁻¹ * (Real.exp ((enact x β s).exponent U) *
      (YMR110s.majorant (enact x β s).activities ((a!).budget i) q).gas ((a!).budget i) U)
    split_ifs with hU
    · exact mul_nonneg (inv_nonneg.2 q0) (mul_nonneg (Real.exp_pos _).le (YMR110s.majorant_gas_nonneg q0 U))
    · have h1 := YMR110s.majorant_gas_scale (A := (enact x β s).activities) hq hv hU
      have h2 := mul_le_mul_of_nonneg_left h1 (Real.exp_pos ((enact x β s).exponent U)).le
      refine h2.trans (le_of_eq ?_)
      ring
end hat

variable {b : ℝ}

/-- **(M) for one real history.** -/
theorem loud_real (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {m : ℕ} (hm : m < N) (hW : driftSum a! m ≤ (a!).clock.bar / 32)
    (h1 : Return.forcing A.B m ≤ UVExtension.Camp.soft * (a!).clock.forcedAllowance m) :
    YMR110s.loud (S.realBeat b N n m) ≤ Return.forcing A.B m / (UVExtension.Camp.soft * (a!).clock.forcedAllowance m) *
      (Real.exp (startErr a! n + ∑ i ∈ Finset.range m, stepErr a! n m i) *
        ∫ U, (S.realBeat b N n m).eval U ∂(prior G ((a!).S.side m n))) := by
  have f0 : 0 < Return.forcing A.B m := Real.exp_pos _
  have s0 : 0 < UVExtension.Camp.soft * (a!).clock.forcedAllowance m :=
    mul_pos (by norm_num [UVExtension.Camp.soft, UVExtension.Oriel.rim]) (UVExtension.Dales.fundedP m a!).2
  obtain ⟨q, hq⟩ : ∃ q, q = UVExtension.Camp.soft * (a!).clock.forcedAllowance m / Return.forcing A.B m := ⟨_, rfl⟩
  have q1 : 1 ≤ q := by rw [hq, le_div_iff₀ f0, one_mul]; exact h1
  have c1 := real_credit S N n hb hm.le
  have k : (UVExtension.Tabernacle.floor ((a!).budget m) (realX S N n b m).val).KBound ((a!).budget m) (Return.forcing A.B m) := by
    have k0 : (enact (realX S N n b m) (realB S N n b m) (realS S N n b m)).activities.KBound ((a!).budget m)
        (Return.forcing A.B m) := by
      rw [real_step S N n hb hm]
      exact (accounted hm (realX S N n b (m+1)) _ (favor_box (real_inside S N n hb hm) (real_favored S N n hb hm))).2.2
    exact k0
  have c2 := credit_hat (zero_le_one.trans q1) c1 k (le_of_eq (by rw [hq, div_mul_cancel₀ _ f0.ne']))
  have e1 := loud_le hm.le q1 (real_favored S N n hb hm.le) c2 (realB S N n b m) (realS S N n b m)
  have e2 := descent S N n hb hm.le hW _ c2
  have e3 : q⁻¹ = Return.forcing A.B m / (UVExtension.Camp.soft * (a!).clock.forcedAllowance m) := by rw [hq, inv_div]
  rw [← e3]
  exact e1.trans (mul_le_mul_of_nonneg_left e2 (inv_nonneg.2 (zero_le_one.trans q1)))

end YM.RGComparison.Core16.Unmarked
#print axioms YM.RGComparison.Core16.Unmarked.loud_real
