import YM.MergeProof.North.Bardo
import ShortPeriod
/-!
# YM-R110x: histories with a short period

The statement that the note YM-R110x calls (S), for the source with changes A and B of `patch_source.py`:
for every kernel with its two uniqueness properties there are constants, fixed before the bar, such that
for arbitrarily large bars there is a selected history whose first period is at most a constant times a power
of the logarithm of the bar, and whose periods are all multiples of 4 from the first one on.  The proof follows `noel` (`YM/MergeProof/Noel.lean`) and uses `himalayas`.

`short_history_levels` says one thing more: the first stage lasts as long as one wants.  For a function `e` that is
fixed before the bar, all steps up to the logarithmic scale `e bar` belong to the first stage.  With `e x = 2 log x`
the constants of the density are the same on all levels `m` with `d_m < bar^2`.  Theorem 1 does not need this.
-/
set_option autoImplicit false
noncomputable section
namespace YM.PhysicalNext.Repeat.Legato
open Function Filter Set Lattice RG RG.Shoot Wilson Precision RG.Supply Input Org Extra.Histories Source
open JointLoad JointLoad.Heir JointLoad.Heir.Suite JointLoad.Psalm Clockwork
open AnalyticBridge VerifiedReset Collection Quotes Next.Scheduling Extra.Iteration Song Geo
open ThroughLaunch Roof Push.PriceCompiler Further.StrongStartup SectorNext
open WilsonStartup Progress.DirectedRecipe Time Next.Foundations UVNext.CouplingReset
open Cub Circlet Graces Roost Planned.GuardedAtom Bandage
open InteractingRank Next.Rank Next.Rank.Tapes RankCovariance PhysicalNext.InteractingRank.Soft
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ContDiff Interval InnerProductSpace
variable {G:Gauge}
open Next.Extract Dash
open YM.MergeProof MergeProof.Accent
open YM.MergeProof.East

/-- A kernel with a given penalty and with small cuts.  The proof is that of `Axial.viable`. -/
lemma small_kernel (G : Gauge) (κ : ℝ) (hn : 0 < κ) : ∃ C : RG.KernelChoices, C.penalty = κ ∧
    C.frame_cut ≤ 1/5 ∧ C.predictor_cut ≤ 1 ∧ ∀ P : RG.Patch, P.Branches C G := by
  obtain ⟨δ,h,H⟩ := RG.frame_unique G
  obtain ⟨ε,w,W⟩ := RG.predictor_unique G
  have h' : 0 < min δ (1/5) := lt_min h (by norm_num)
  have w' : 0 < min ε 1 := lt_min w one_pos
  refine ⟨⟨κ,min δ (1/5),min ε 1,16,hn,h',w',by norm_num⟩,rfl,min_le_right ..,min_le_right ..,
    fun P => ⟨H _ (min_le_left ..) _, W _ (min_le_left ..) _, fun U => ?_⟩⟩
  obtain ⟨x,hx⟩ := Axial.eligible P U ⟨κ,min δ (1/5),min ε 1,16,hn,h',w',by norm_num⟩ le_rfl 1
  exact ⟨_,hx⟩

theorem short_history_levels (hG : G.Simple) {K : KernelChoices} (hp : ∀ p : Patch, p.Branches K G) (e : ℝ → ℝ) :
    ∃ (stage : ℕ → Stage) (first : ℕ) (θ : ℕ → ℝ) (factor : ℕ → Side) (C : ℝ) (q : ℕ), 0 ≤ C ∧
      ∀ β₀ : ℝ, ∃ A : History G, A.Selected ∧
        A.levels.clock.kernel = K ∧ A.levels.clock.stage = stage ∧
        A.levels.clock.J 0 = first ∧ A.levels.clock.J 1 = first ∧
        A.levels.clock.theta = θ ∧ A.levels.clock.factor = factor ∧
        β₀ ≤ A.levels.clock.bar ∧
        (∀ k, (A.S.period k).val = (A.S.period 0).val + 4*k) ∧
        ((A.S.period 0).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q ∧
        ∀ m, first < A.levels.clock.J (m+1) → e A.levels.clock.bar ≤ A.S.scale m := by
  let v: Orders:= ⟨4,fun i=>6+i,fun i=>2+i,fun i=>100+i⟩
  have hE (i:ℕ): 100 ≤ v.supportExp i:= by change (100:ℝ) ≤ 100+i; simp
  have he : Draft v:= by
    refine ⟨le_rfl,fun i j hij=> Nat.add_le_add_left hij 6,fun i j hij=> Nat.add_le_add_left hij 2,fun i j hij=>?_,fun i=> lt_of_lt_of_le (by norm_num) (hE i),fun i=>by change _ ≤6+i; omega,fun i=>by change _≤2+i; omega⟩
    change (100:ℝ)+i≤100+j; gcongr
  obtain ⟨s,T,Y,K',hX,H,l,hL,hK⟩:= himalayas hG hp he (fun _=>1) (fun _ _ _=>le_rfl) (fun _=>le_rfl) hE
  let M:=ThroughLaunch.currency s T l
  obtain ⟨⟨P⟩,H⟩:= hK l le_rfl
  let Q (i j:ℕ): JointLoad.Clockwork.Menu:= ⟨Push.SectorMeasure.Chi.canonical,1,0,0,0,0,0,0,one_pos,le_rfl⟩
  let J₀ (i j:ℕ):JointLoad.Folio.Aux:=⟨40,1,1,le_rfl⟩
  let E : Next.Scheduling.Exchange:=⟨0,0,1,1,1,0,0,by norm_num⟩
  obtain ⟨w,h⟩:= H P
  obtain ⟨F,hF⟩:= h w le_rfl (fun _ _=> ⟨1,1,1,1,le_rfl,zero_lt_one,zero_lt_one⟩) (fun _ _=> E)
  obtain ⟨θ,-,hH⟩:= hF _ (fun _=>one_pos)
  let U: Delays θ:=⟨fun _=>0,fun _ x=>e x,fun _=>1,fun _=>1⟩; obtain ⟨V,h₁,hK⟩:= hH Q J₀ U
  -- everything up to here is fixed before the bar
  have hsl := (Gauge.slopeConstant_pos hG).le
  have hr : 0 ≤ Real.log ((P.L M.p.first).val:ℝ) :=
    Real.log_nonneg (by exact_mod_cast (show 1 ≤ (P.L M.p.first).val from (P.L M.p.first).property))
  have hC : 0 ≤ shortConst V := YMR110x.billConst_nonneg _ _ _ hsl hr
  refine ⟨M.p.profile,M.p.first,θ.theta,P.L,4*(shortConst V+2),2*V.growth M.p.first+2,by positivity,fun β₀=>?_⟩
  obtain ⟨D,hD⟩:= Bar.exists_above V (max β₀ (Real.exp 1)); let I:Wait D:= ⟨fun _=>0,fun _ _=>0,fun _=>by simp,0,rfl⟩
  obtain ⟨Y,-,H⟩:= hK V (DelayLe.refl _) D I
  have hY : Real.exp 1 ≤ D.value := (le_max_right ..).trans hD
  obtain ⟨a,ha,hp,hk,hs⟩:= Wait.engine_short Y hG hY
  obtain ⟨X,B,hB,R,W,c,T,t,S,D',hT,hq,hu⟩:= H Y le_rfl le_rfl le_rfl a ha hp
  obtain ⟨hc,hF,-⟩:=hT.reception
  subst hB
  refine ⟨Issue.trail T,hF.wilson,B.valid.kernel.trans hX,B.valid.stage,B.valid.firstZero,B.valid.firstOne,
    B.valid.theta,B.valid.lengths,?_,?_,?_,?_⟩
  · exact ((le_max_left ..).trans hD).trans B.valid.bar.ge
  · exact hk
  swap
  · intro m hm
    have hb : (Issue.trail T).levels.clock.bar = D.value := B.valid.bar
    rw [hb]
    exact (h₁.scale _ _).trans (B.valid.paysHigher m hm)
  have hb : (Issue.trail T).levels.clock.bar = D.value := B.valid.bar
  rw [hb]
  have hL : 1 ≤ Real.log D.value := by
    have := Real.log_le_log (Real.exp_pos 1) hY; rwa [Real.log_exp] at this
  have hLp : (1:ℝ) ≤ Real.log D.value ^ (2*V.growth M.p.first+2) := one_le_pow₀ hL
  have h0 : (Y.minLength : ℝ) = 0 := by exact_mod_cast Y.short
  change ((B.a.S.period 0).val : ℝ) ≤ _
  refine hs.trans ?_
  rw [h0]
  nlinarith

theorem short_history (hG : G.Simple) {K : KernelChoices} (hp : ∀ p : Patch, p.Branches K G) :
    ∃ (stage : ℕ → Stage) (first : ℕ) (θ : ℕ → ℝ) (factor : ℕ → Side) (C : ℝ) (q : ℕ), 0 ≤ C ∧
      ∀ β₀ : ℝ, ∃ A : History G, A.Selected ∧
        A.levels.clock.kernel = K ∧ A.levels.clock.stage = stage ∧
        A.levels.clock.J 0 = first ∧ A.levels.clock.J 1 = first ∧
        A.levels.clock.theta = θ ∧ A.levels.clock.factor = factor ∧
        β₀ ≤ A.levels.clock.bar ∧
        (∀ k, (A.S.period k).val = (A.S.period 0).val + 4*k) ∧
        ((A.S.period 0).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q := by
  obtain ⟨stage,first,θ,factor,C,q,hC,H⟩ := short_history_levels hG hp (fun _ => 0)
  refine ⟨stage,first,θ,factor,C,q,hC,fun β₀ => ?_⟩
  obtain ⟨A,h1,h2,h3,h4,h5,h6,h7,h8,h9,h10,-⟩ := H β₀
  exact ⟨A,h1,h2,h3,h4,h5,h6,h7,h8,h9,h10⟩

end YM.PhysicalNext.Repeat.Legato
#print axioms YM.PhysicalNext.Repeat.Legato.small_kernel
#print axioms YM.PhysicalNext.Repeat.Legato.short_history_levels
#print axioms YM.PhysicalNext.Repeat.Legato.short_history
