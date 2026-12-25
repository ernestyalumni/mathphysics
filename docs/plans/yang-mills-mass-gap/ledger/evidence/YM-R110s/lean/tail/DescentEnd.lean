import Descent
/-!
# YM-R110s: the integral of any density that starts next to a real one, the end of the proof

`descent`: the induction `YM.Sectors.Descent.descend` with the lemmas `slack_step`, `vac_step` and `base_step` of `Descent.lean`.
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


/-- The induction, for the real history written as a triple. -/
theorem descent_total {b : ℝ} (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {m : ℕ} (hm : m ≤ N) (hW : driftSum a! m ≤ (a!).clock.bar / 32)
    (x : Render S m N n) (hx : credit S x ≤ UVExtension.Camp.soft) :
    total x (realB S N n b m) (realS S N n b m) ≤
      Real.exp (startErr a! n + ∑ i ∈ Finset.range m, stepErr a! n m i) * total (realX S N n b m) (realB S N n b m) (realS S N n b m) := by
  have hZ : 0 ≤ total (realX S N n b 0) (realB S N n b 0) (realS S N n b 0) := integral_nonneg fun U => real_nonneg S N n hb (Nat.zero_le N) U
  have h0 : |realB S N n b m - realB S N n b m| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m m := by
    rw [sub_self, abs_zero, YM.Sectors.Descent.room_top]
  have g1 : ∀ i (h : i < m) (y : Render S (i+1) N n) (β : ℝ), credit S y ≤ UVExtension.Camp.soft →
      |β - realB S N n b (i+1)| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m (i+1) →
      |β + surge (h.trans_le hm) y β - realB S N n b i| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m i :=
    fun i h y β hy hβ => slack_step S N n hb hW (h.trans_le hm) y β hy hβ
  have g2 : ∀ i (h : i < m) (y : Render S (i+1) N n) (β : ℝ), credit S y ≤ UVExtension.Camp.soft →
      |β - realB S N n b (i+1)| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m (i+1) →
      credit S (course (h.trans_le hm) y β) ≤ UVExtension.Camp.soft :=
    fun i h y β hy hβ => (earns (h.trans_le hm) y (slack_inside S N n hb (Nat.succ_le_of_lt (h.trans_le hm)) hW hβ) (favored_of hy)).1
  have g3 : ∀ i (h : i < m) (y : Render S (i+1) N n) (β s : ℝ), credit S y ≤ UVExtension.Camp.soft →
      |β - realB S N n b (i+1)| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m (i+1) →
      total y β s = total (course (h.trans_le hm) y β) (β + surge (h.trans_le hm) y β) (flatRate a! i n (enact y β s)) :=
    fun i h y β s hy hβ => total_run (h.trans_le hm) (slack_inside S N n hb (Nat.succ_le_of_lt (h.trans_le hm)) hW hβ) (favored_of hy) s
  have g4 : ∀ i (h : i < m) (y : Render S (i+1) N n) (β s : ℝ), credit S y ≤ UVExtension.Camp.soft →
      |β - realB S N n b (i+1)| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m (i+1) →
      vol a! n i * (flatRate a! i n (enact y β s) - realS S N n b i) ≤ vol a! n (i+1) * (s - realS S N n b (i+1)) + stepErr a! n m i :=
    fun i h y β s hy hβ => vac_step S N n hb hW (h.trans_le hm) h y β s hy hβ
  have g5 : ∀ (y : Render S 0 N n) (β s : ℝ), credit S y ≤ UVExtension.Camp.soft →
      |β - realB S N n b 0| ≤ YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m 0 →
      total y β s ≤ Real.exp (vol a! n 0 * (s - realS S N n b 0) + startErr a! n) * total (realX S N n b 0) (realB S N n b 0) (realS S N n b 0) :=
    fun y β s hy hβ => base_step S N n hb hW y β s hy hβ
  have key := YM.Sectors.Descent.descend (m := m) (X := fun i => Render S i N n) (fun i y => credit S y ≤ UVExtension.Camp.soft)
    (fun i y β s => total y β s) (fun i h y β => course (h.trans_le hm) y β) (fun i h y β => surge (h.trans_le hm) y β)
    (fun i _ y β s => flatRate a! i n (enact y β s)) (vol a! n) (realB S N n b) (realS S N n b)
    (YM.Sectors.Descent.room (UVExtension.Camp.worth a!) m) (stepErr a! n m) (total (realX S N n b 0) (realB S N n b 0) (realS S N n b 0)) (startErr a! n)
    g1 g2 g3 g4 hZ g5 m le_rfl x (realB S N n b m) (realS S N n b m) hx h0
  rw [real_total S N n hb hm]
  have e : vol a! n m * (realS S N n b m - realS S N n b m) + startErr a! n + ∑ j ∈ Finset.range m, stepErr a! n m j =
      startErr a! n + ∑ i ∈ Finset.range m, stepErr a! n m i := by rw [sub_self, mul_zero, zero_add]
  rw [← e]
  exact key

/-- **The integral of any density that starts next to a real one.** -/
theorem descent {b : ℝ} (hb : (b:ℂ) ∈ UVExtension.Camp.Broad A.B.a) {m : ℕ} (hm : m ≤ N) (hW : driftSum a! m ≤ (a!).clock.bar / 32)
    (x : Render S m N n) (hx : credit S x ≤ UVExtension.Camp.soft) :
    total x (realB S N n b m) (realS S N n b m) ≤
      Real.exp (startErr a! n + ∑ i ∈ Finset.range m, stepErr a! n m i) * ∫ U, (S.realBeat b N n m).eval U ∂(prior G ((a!).S.side m n)) := by
  rw [real_beat]
  exact descent_total S N n hb hm hW x hx
end YM.RGComparison.Core16.Unmarked
#print axioms YM.RGComparison.Core16.Unmarked.descent
