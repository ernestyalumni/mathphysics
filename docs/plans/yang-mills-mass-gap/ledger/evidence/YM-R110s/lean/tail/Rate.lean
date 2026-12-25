import YM.RGComparison.Core16.Unmarked.Pressure
/-!
# YM-R110s, part (a) of (C5): two pairs at the same coupling

One block step changes the vacuum energy per site to `flatRate`, the logarithm of the pushed density at the flat field divided by
the number of sites.  In the source it is `vac = weighty - barony - (sum of the regular terms at the flat field) / sites`
(`rate_eq`, read off the proof of `transits`).

* `weighty` depends on the coupling and the vacuum energy of the incoming density only (`weighty_eq`);
* `barony` at the flat field is equal to the same quantity in a reference volume that is fixed by the coupling (`barony_eq`);
* the last term is at most `forecastE` in absolute value (`read_sum`).

So for two densities with the same coupling and the same vacuum energy the new vacuum energies differ by at most `2 forecastE`
(`rate_diff`).
-/
set_option autoImplicit false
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
open UVExtension UVExtension.Guild UVExtension.Concert UVExtension.Camp.Cart
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ContDiff Interval InnerProductSpace

variable {G : Gauge} {X:Metals G} {D:Rolls X.p} {A : Alloy X D} (R:Factor A)
   {N m n : ℕ} (hm:m<N) {ε:ℝ}
open SectorNext.Vacuum
variable {P P₁ P₂:(RG.Rep G (A.B.a.S.side (m+1) n))} (H:Guide A.B R.shape N m n P) (W: Zeal R.target R.shape A N m) (k:ℕ)
variable (h:P₁.p=(A.B.a.budget (m+1))) (h':P₂.p=(A.B.a.budget (m+1)))
variable (J:Item R (P:=P) (N:=N) P₁) (J':Item R (P:=P) (N:=N) P₂)
variable (T:Crest R ε)(he:Wheeled R H W (ε:=ε) k) (hG:G.Simple)
local notation "Q#" => (Fintype.card (Site (A.B.a.S.side m n)):ℝ)
local notation "α" => A.B.kin.alpha N m

/-- The flat field has no large plaquette. -/
theorem flat_ok (p : BudgetPoint) (c : Side) : RG.flags p.threshold (1:Config G c) = ∅ :=
  smoky (P:=p) (by intro i; simpa [Gauge.chord,faceValue,square,travel,Lattice.Step.read, posDir, negDir] using p.threshold_pos)

include hm h he T hG in
set_option maxHeartbeats 800000 in
/-- The new vacuum energy in the terms of the source. -/
theorem rate_eq (O: Return.Wood A.B m n) :
    flatRate A.B.a m n P₁ = Collection.vac (Item.song R H W k J) (τ R k J O) := by
  let a:= A.B.a; let B:= a.budget m; let V:=Item.song R H W k J; let X:= Market R H; let D:=A.B.kin.path N m
  let p:= (a.params m).clip; let F:= J.links R H
  let σ:= J.first R H W k
  let P':= Progress.DirectedRecipe.finish D p B (shelves X D B) (branch X D p B V α) σ
  let hS:= (a.clock.op m n).push P₁.beta P₁.eval
  have hp:= standing R hm H W k J.atH F rfl J.related J.price J.aisle h T he hG
  have hl v : (P' v).Lawful (a.params m).width (a.params m).paths (a.clock.loopCap m) (a.clock.allowance m) (a.clock.forcedAllowance m):= ⟨A.B.support.cap N m hm.le,hp.2.1⟩
  let v:= Collection.vac V (τ R k J O)
  have hv := ready R hm H W k J.atH F rfl J.related J.price J.aisle h T he
  have hh: (P' v).eval = hS := by
     refine Eq.trans (funext (fun i=>?_)) (early R hm H W k h J he O).symm
     exact (hp.1.unshifted D p σ v i).trans (hv.raw_evaluator hG (A.B.support.cap N m hm.le) (Guild.hp_width R hm P).1 (Guild.hp_width R hm P).2 α (Return.enough_room ..) P₁.beta (τ R k J O) i)
  have hd : hS 1=Real.exp (v * Q#):= (congr_fun hh 1).symm.trans (flat_density (P' v) (hl v))
  change Real.log (hS 1) / Q# = v
  rw [hd,Real.log_exp,mul_div_cancel_right₀ _ (show Q#≠0 from (site_pos _).ne')]

include hm h he T in
/-- The regular terms at the flat field. -/
theorem read_sum : |∑' i, (Item.song R H W k J).logRead i 1| ≤ Q# * Time.forecastE A.B.a m := by
  obtain ⟨u, hu, hs⟩ := (ready R hm H W k J.atH (J.links R H) rfl J.related J.price J.aisle h T he).cheap
  have hb := planetary hs (fun i => (hu i).1)
  have ht : ∀ i, ‖(Item.song R H W k J).logRead i 1‖ ≤ u i := fun i => by
    have hz := (hu i).2 1 (by simp [Healthy, flat_ok]) [] (Nat.zero_le _) (by simp)
    exact hz
  exact (tsum_of_norm_bounded hb.2.1.hasSum ht).trans hb.2.2

include hm h H in
set_option maxHeartbeats 800000 in
/-- The kinetic part at the flat field does not depend on the pair. -/
theorem barony_eq (i : Stars) : Meadow.barony (W.tiers i ⟨P₁.beta,J.aisle⟩) Chi.canonical k α 0 1 =
    Meadow.barony J.atH Chi.canonical k α 0 1 := by
  let Z:=A.B.a; let V:=A.B.a.S.oneStep m n; let x:=(A.B.a.clock.hatBeta m); let t:= R.pledging
  let F := J.links R H; let i0:=step_paid Z m; let s:=R.inn; let w0: lands A m := ⟨P₁.beta,J.aisle⟩
  let hD:= (Guild.hp_width R hm P₁).1; let hi:=t.agenda _ _ i0|>.1; let hz:=t.conducts.full
  have hA:= Boulevard.lays R.shape A V.exact_size F s.chip hm t.jewels hz hi hD J.price (Classical.choice (Tree.select _ (Z.clock.op m n).patch.odd_side))|>.1
  have hY:= Roof.volumic (n:=n) (m:=m) A s.terms|>.2
  let hM:= Match.same_area (H:=H) (J:=J.atH) J.related.path J.related.reg J.related.forced
  let hπ:P₁.path=A.B.kin.path N (m+1):= J.atH.laws.intake.received.1
  have key := Trio.caged (n := k) R.shape A (A.B.a.S.oneStep m n).exact_size (fun i=>Rain.panes R.target A m i) F (fun i=>W.tiers i w0) J.aisle hπ h s.chip t.conducts.income.grow.1 hm t.jewels hz hi hD hY (fun i=> (Trio.highChair (Rain.lint R.target A m) (radiusB x) i).1) hA J.related.path hM rfl
  exact key.forks i 0 0 1 1 (flat_ok _ _) (flat_ok _ _) (fun _ _ _=>rfl)

/-- The Gaussian factor depends on the coupling and the vacuum energy only. -/
theorem weighty_eq (hβ : P₁.beta = P₂.beta) (hv : P₁.v = P₂.v) (O: Return.Wood A.B m n) :
    Song.weighty J.atH Chi.canonical O = Song.weighty J'.atH Chi.canonical O := by
  unfold Song.weighty Song.token
  rw [hβ, hv]

include hm h h' he T hG J J' in
/-- **Two pairs at the same coupling.** -/
theorem rate_diff (hβ : P₁.beta = P₂.beta) (hv : P₁.v = P₂.v) :
    |flatRate A.B.a m n P₁ - flatRate A.B.a m n P₂| ≤ 2 * Time.forecastE A.B.a m := by
  let O : Return.Wood A.B m n := Classical.choice (Tree.select (A.B.a.clock.op m n).ratio (A.B.a.clock.op m n).patch.odd_side)
  have e1 := rate_eq R hm H W k h J T he hG O
  have e2 := rate_eq R hm H W k h' J' T he hG O
  have b1 := read_sum R hm H W k h J T he
  have b2 := read_sum R hm H W k h' J' T he
  have q0 : 0 < Q# := site_pos _
  have k1 : Meadow.barony J.atH Chi.canonical k α 0 1 = Meadow.barony J'.atH Chi.canonical k α 0 1 := by
    rw [← barony_eq R hm H W k h J 0, ← barony_eq R hm H W k h' J' 0]
    exact congrArg (fun w : lands A m => Meadow.barony (W.tiers 0 w) Chi.canonical k α 0 1) (Subtype.ext hβ)
  have k2 : τ R k J O = τ R k J' O := by
    unfold τ
    rw [weighty_eq R J J' hβ hv O, k1]
  rw [e1, e2, Collection.vac, Collection.vac, k2]
  obtain ⟨a, ha⟩ : ∃ a, a = ∑' i, (Item.song R H W k J).logRead i 1 := ⟨_, rfl⟩
  obtain ⟨b, hb⟩ : ∃ b, b = ∑' i, (Item.song R H W k J').logRead i 1 := ⟨_, rfl⟩
  rw [← ha] at b1 ⊢
  rw [← hb] at b2 ⊢
  have e3 : τ R k J' O - a / Q# - (τ R k J' O - b / Q#) = (b - a) / Q# := by ring
  change |τ R k J' O - a / Q# - (τ R k J' O - b / Q#)| ≤ _
  rw [e3, abs_div, abs_of_pos q0, div_le_iff₀ q0]
  have h1 := abs_le.1 b1
  have h2 := abs_le.1 b2
  rw [abs_le]
  constructor <;> linarith [h1.1, h1.2, h2.1, h2.2]

end YM.RGComparison.Core16.Unmarked
#print axioms YM.RGComparison.Core16.Unmarked.rate_diff
