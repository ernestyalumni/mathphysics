import YM.UVExtension.Upland.Bardo
import ShortHistory
import TailFinal
/-!
# YM-R110s: the bound (M) for the histories of the small-torus theorem

`short_history_loud`: the statement of `short_history_levels` (`ShortHistory.lean`) with two more clauses about the same history.

* The extra tests of the cluster weights depend only on the sites of the large plaquettes.  So the majorant of the factor `gas` depends only
  on them (`YMR110s.majorant_gas_congr`).
* **(M)**: at every level `m < N` of the first stage, on every cube whose period is at most `C (log bar) ^ q` and that has at most `bar` sites,
  the fields with a large plaquette have an integral of at most `exp (- (g/2) * monitor (m+1) ^ 2) * Z`, if every cluster weight is replaced
  by its supremum.  The constant `g > 0` is chosen before the bar; the bound is uniform in the cutoff `N`.

The proof is that of `short_history_levels` with `uv_himalayas` in place of `himalayas`; the source has both.  `uv_himalayas` says in addition
that the history is the trajectory `realBeat 0` for which `TailFinal.loud_small` is proved.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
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

/-- The extra tests of the address book of the source depend only on the flagged sites. -/
theorem addr_flags {n : Side} (P : BudgetPoint) (i : ℕ) {U V : Config G n} (h : flags P.threshold U = flags P.threshold V) :
    (Ovens.Pipes.addr (folio G n) P i).extraTest U ↔ (Ovens.Pipes.addr (folio G n) P i).extraTest V := by
  change (∀ j ∈ _, ((drawer G n).kernel j).eligible P.threshold U) ↔ ∀ j ∈ _, ((drawer G n).kernel j).eligible P.threshold V
  have key : ∀ j, ((drawer G n).kernel j).eligible P.threshold U ↔ ((drawer G n).kernel j).eligible P.threshold V := by
    intro j
    unfold ForcedAddress.eligible
    rw [h]
    exact Iff.rfl
  exact forall₂_congr fun j _ => key j

/-- What the detector needs from a history. -/
structure LoudClause (A : History G) (C g : ℝ) (q first : ℕ) : Prop where
  tests (N p m i : ℕ) {U V : Config G (A.S.side m p)} (h : flags (A.rep N p m).p.threshold U = flags (A.rep N p m).p.threshold V) :
    ((A.rep N p m).activities.forced i).extraTest U ↔ ((A.rep N p m).activities.forced i).extraTest V
  loud (N p m : ℕ) (hm : m < N) (hJ : A.levels.clock.J (m+1) = first) (hP : ((A.S.period p).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q)
    (hV : ((A.S.side m p).val : ℝ) ^ 4 ≤ A.levels.clock.bar) :
    YMR110s.loud (A.rep N p m) ≤ Real.exp (-(g/2) * A.levels.clock.monitor (m+1) ^ 2) * ∫ U, (A.rep N p m).eval U ∂prior G (A.S.side m p)

theorem short_history_loud (hG : G.Simple) {K : KernelChoices} (hp : ∀ p : Patch, p.Branches K G) (e : ℝ → ℝ) :
    ∃ (stage : ℕ → Stage) (first : ℕ) (θ : ℕ → ℝ) (factor : ℕ → Side) (C : ℝ) (q : ℕ) (g : ℝ), 0 ≤ C ∧ 0 < g ∧
      ∀ β₀ : ℝ, ∃ A : History G, A.Selected ∧
        A.levels.clock.kernel = K ∧ A.levels.clock.stage = stage ∧
        A.levels.clock.J 0 = first ∧ A.levels.clock.J 1 = first ∧
        A.levels.clock.theta = θ ∧ A.levels.clock.factor = factor ∧
        β₀ ≤ A.levels.clock.bar ∧
        (∀ k, (A.S.period k).val = (A.S.period 0).val + 4*k) ∧
        ((A.S.period 0).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q ∧
        (∀ m, first < A.levels.clock.J (m+1) → e A.levels.clock.bar ≤ A.S.scale m) ∧ LoudClause A C g q first := by
  let v: Orders:= ⟨4,fun i=>6+i,fun i=>2+i,fun i=>100+i⟩
  have hE (i:ℕ): 100 ≤ v.supportExp i:= by change (100:ℝ) ≤ 100+i; simp
  have he : Draft v:= by
    refine ⟨le_rfl,fun i j hij=> Nat.add_le_add_left hij 6,fun i j hij=> Nat.add_le_add_left hij 2,fun i j hij=>?_,fun i=> lt_of_lt_of_le (by norm_num) (hE i),fun i=>by change _ ≤6+i; omega,fun i=>by change _≤2+i; omega⟩
    change (100:ℝ)+i≤100+j; gcongr
  obtain ⟨s,T,Y,K',hX,H,l,hL,hK⟩:= uv_himalayas hG hp he (fun _=>1) (fun _ _ _=>le_rfl) (fun _=>le_rfl) hE
  let M:=UVExtension.Case.provider s T l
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
  obtain ⟨C₁,hC₁⟩ : ∃ C₁, C₁ = 4*(shortConst V+2) := ⟨_, rfl⟩
  obtain ⟨q₁,hq₁⟩ : ∃ q₁, q₁ = 2*V.growth M.p.first+2 := ⟨_, rfl⟩
  have hC₁0 : 0 ≤ C₁ := by rw [hC₁]; positivity
  obtain ⟨St,hSt⟩ : ∃ St : Stage, St = M.p.profile M.p.first := ⟨_, rfl⟩
  have pA : 0 ≤ St.paths := St.paths_pos.le
  have k2 : 0 ≤ YM.RGComparison.Core16.Unmarked.const2 St := by
    unfold YM.RGComparison.Core16.Unmarked.const2; have := St.clip.quadratic_pos; positivity
  have k3 : 0 ≤ YM.RGComparison.Core16.Unmarked.const3 G K.penalty := by
    unfold YM.RGComparison.Core16.Unmarked.const3; have := K.penalty_pos; positivity
  obtain ⟨y₀,hy₀⟩ := Filter.eventually_atTop.1 (YM.RGComparison.Core16.Unmarked.largeBar G.slopeConstant St.paths
    (YM.RGComparison.Core16.Unmarked.const1 G St) (YM.RGComparison.Core16.Unmarked.const2 St)
    (YM.RGComparison.Core16.Unmarked.const3 G K.penalty) (C₁^4) (F.posG M.p.first) pA k2 k3 (4*q₁))
  refine ⟨M.p.profile,M.p.first,θ.theta,P.L,C₁,q₁,F.g M.p.first,hC₁0,F.posG _,fun β₀=>?_⟩
  obtain ⟨D,hD⟩:= Bar.exists_above V (max (max β₀ y₀) (Real.exp 1)); let I:Wait D:= ⟨fun _=>0,fun _ _=>0,fun _=>by simp,0,rfl⟩
  obtain ⟨Y,-,H⟩:= hK V (DelayLe.refl _) D I
  have hY : Real.exp 1 ≤ D.value := (le_max_right ..).trans hD
  have hYy : y₀ ≤ D.value := ((le_max_right ..).trans (le_max_left ..)).trans hD
  obtain ⟨a,ha,hp,hk,hs⟩:= Wait.engine_short Y hG hY
  obtain ⟨X,B,hB,R,W,c,T,t,S,D',hT,hq,⟨Us,hUs,-⟩,hu⟩:= H Y le_rfl le_rfl le_rfl a ha hp
  obtain ⟨hc,hF',-⟩:=hT.reception
  subst hB
  have hb : (Issue.trail T).levels.clock.bar = D.value := B.valid.bar
  have hL : 1 ≤ Real.log D.value := by
    have := Real.log_le_log (Real.exp_pos 1) hY; rwa [Real.log_exp] at this
  have rp : ∀ N p m, (Issue.trail T).rep N p m = Us.realBeat 0 N p m := by
    intro N p m
    change T.history N p m = _
    rw [hUs]
  refine ⟨Issue.trail T,hF'.wilson,B.valid.kernel.trans hX,B.valid.stage,B.valid.firstZero,B.valid.firstOne,
    B.valid.theta,B.valid.lengths,?_,?_,?_,?_,?_⟩
  · exact (((le_max_left ..).trans (le_max_left ..)).trans hD).trans B.valid.bar.ge
  · exact hk
  · rw [hb]
    have hLp : (1:ℝ) ≤ Real.log D.value ^ (2*V.growth M.p.first+2) := one_le_pow₀ hL
    have h0 : (Y.minLength : ℝ) = 0 := by exact_mod_cast Y.short
    change ((B.a.S.period 0).val : ℝ) ≤ _
    refine hs.trans ?_
    rw [h0, hC₁, hq₁]
    nlinarith
  · intro m hm
    rw [hb]
    exact (h₁.scale _ _).trans (B.valid.paysHigher m hm)
  · refine ⟨fun N p m i U' V' h => ?_, fun N p m hm hJ hP hV => ?_⟩
    · rw [rp] at h ⊢
      exact addr_flags _ i h
    · rw [rp]
      have stage' : ∀ i, i ≤ m → B.a.params i = St := by
        intro i hi
        have j0 : B.a.clock.J 0 = M.p.first := B.valid.firstZero
        have j1 : B.a.clock.J i = M.p.first := by
          refine le_antisymm ?_ (j0 ▸ B.a.fits.mono (Nat.zero_le i))
          rw [← hJ]; exact B.a.fits.mono (by omega)
        change B.a.clock.stage (B.a.clock.J i) = St
        rw [j1, hSt]
        exact congrFun B.valid.stage _
      have hbar : B.a.clock.bar = D.value := B.valid.bar
      rw [hb] at hP hV
      have v0 : YM.RGComparison.Core16.Unmarked.vol B.a p 0 ≤ C₁^4 * (1 + Real.log D.value) ^ (4*q₁) := by
        rw [YM.RGComparison.Core16.Unmarked.vol_eq]
        have s0 : (B.a.S.side 0 p).val = (B.a.S.period p).val := by simp [Schedule.side, Schedule.denominator]
        rw [s0]
        have h1 : ((B.a.S.period p).val : ℝ) ≤ C₁ * (1 + Real.log D.value) ^ q₁ :=
          hP.trans (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by linarith) (by linarith) _) hC₁0)
        calc ((B.a.S.period p).val : ℝ)^4 ≤ (C₁ * (1 + Real.log D.value) ^ q₁)^4 := pow_le_pow_left₀ (Nat.cast_nonneg _) h1 4
          _ = _ := by rw [mul_pow, ← pow_mul, mul_comm q₁ 4]
      have v1 : YM.RGComparison.Core16.Unmarked.vol B.a p m ≤ D.value := by
        rw [YM.RGComparison.Core16.Unmarked.vol_eq]; exact hV
      have zero_in : ((0:ℝ):ℂ) ∈ UVExtension.Camp.Broad B.a := by
        rw [Complex.ofReal_zero]; exact Metric.mem_ball_self (UVExtension.Camp.flat_pos _)
      have key := YM.RGComparison.Core16.Unmarked.loud_small Us N p zero_in hm (F.posG M.p.first) (by positivity) hbar stage'
        (show B.a.clock.kernel.penalty = K.penalty by rw [B.valid.kernel.trans hX]) (congrArg F.g hJ) v0 v1 (hy₀ _ hYy)
      exact key
end YM.PhysicalNext.Repeat.Legato
#print axioms YM.PhysicalNext.Repeat.Legato.addr_flags
#print axioms YM.PhysicalNext.Repeat.Legato.short_history_loud
