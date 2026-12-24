import ShortHistory
import TubeGroup
import SheetSimple
import Clauses
/-!
# YM-R110u: hypothesis (S+)

NOT COMPILED (it needs the changed source up to its last module, like `ShortHistory.lean` and
`HypothesisS.lean` of YM-R110x).  Brought in line with `ShortHistory.lean` at `64ab62e7` on December 24, 2026:
the clause on the periods `P + 4k`, and the five parts of `Wait.engine_short`.

Hypothesis (S) of YM-R110x returns a selected history with a short first period.  The theorem
`himalayas` (`YM/MergeProof/North/Bardo.lean`), from which `short_history` is proved, says more
about the same history: it comes with a family of tokens, and for this family

* `Makes`: in particular every token has exact transfer data (`TransferData.Based`,
  `YM/Source/Insertion.lean`), which give its conditional expectation given a block field;
* `Extraction.Wcmain` (`YM/Extraction/Center.lean`): the chessboard norm of every token of degree
  `d` at a level `m` is at most `A * a m ^ (-d - ε)`, for all large cutoffs and all periods;
* `MergeProof.East.CompleteWeak` (`YM/MergeProof/East/Gran.lean`): at radii that tend to zero the
  lattice moments of tokens are close to the moments of the free field.

`short_history_tokens` is `short_history` with these three statements kept.  The proof is the
proof of `short_history`; the only changes are the last `obtain` on `hT.reception` (as in
`YM/MergeProof/Noel.lean`), the `change` on `hu`, and the final `refine`.

Order of the choices, as in `HypothesisS`: first the kernel, the stages, the first stage, the
exponents, the block factors, `C` and `q`; then an arbitrary lower bound `β₀` for the bar; then
the history, the reference levels `t` and the transfer data `Y`.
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

/-- The family of tokens that belongs to a history, reference levels and transfer data. -/
abbrev tokenFamily (A : History G) (t : ℕ → ℕ)
    (Y : ∀ d N p, TransferData ((Labels.frames G).level d) A N p) : Family G :=
  Family.mk A (hol G) (Labels.frames G) (localSection G) t Y

theorem short_history_tokens (hG : G.Simple) {K : KernelChoices} (hp : ∀ p : Patch, p.Branches K G) :
    ∃ (stage : ℕ → Stage) (first : ℕ) (θ : ℕ → ℝ) (factor : ℕ → Side) (C : ℝ) (q : ℕ), 0 ≤ C ∧
      ∀ β₀ : ℝ, ∃ (A : History G) (t : ℕ → ℕ)
          (Y : ∀ d N p, TransferData ((Labels.frames G).level d) A N p),
        A.Selected ∧
        A.levels.clock.kernel = K ∧ A.levels.clock.stage = stage ∧
        A.levels.clock.J 0 = first ∧ A.levels.clock.J 1 = first ∧
        A.levels.clock.theta = θ ∧ A.levels.clock.factor = factor ∧
        β₀ ≤ A.levels.clock.bar ∧
        (∀ k, (A.S.period k).val = (A.S.period 0).val + 4*k) ∧
        ((A.S.period 0).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q ∧
        (tokenFamily A t Y).Makes ∧
        Extraction.Wcmain (tokenFamily A t Y) ∧
        ∀ f : Extraction.Order, MergeProof.East.CompleteWeak (tokenFamily A t Y) f := by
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
  let U: Delays θ:=⟨fun _=>0,fun _ _=>0,fun _=>1,fun _=>1⟩; obtain ⟨V,h₁,hK⟩:= hH Q J₀ U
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
  -- the two statements of `himalayas` about the family, as in `noel`
  change Velour (Family.mk (Issue.trail T) (hol G) (Labels.frames G) (localSection G) t S) (renal B.a) _ D' ∧
    (∀ f:Extraction.Order,MergeProof.East.CompleteWeak
      (Family.mk (Issue.trail T) (hol G) (Labels.frames G) (localSection G) t S) f) at hu
  -- `reception`: calibrated, `Makes`, paid, scrim, `Wcmain`, and the tables of limits
  obtain ⟨hc,hF,-,-,hW,-⟩:=hT.reception
  subst hB
  refine ⟨Issue.trail T,t,S,hF.wilson,B.valid.kernel.trans hX,B.valid.stage,B.valid.firstZero,B.valid.firstOne,
    B.valid.theta,B.valid.lengths,?_,?_,?_,hF,hW,hu.2⟩
  · exact ((le_max_left ..).trans hD).trans B.valid.bar.ge
  · exact hk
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

/-- Hypothesis (S+): hypothesis (S) of YM-R110x for a group `G`, together with the tokens of the
history, the uniform bound for them, and the comparison with the free field. -/
def HypothesisSplus (G : Gauge) : Prop :=
  ∃ K : KernelChoices, K.penalty = 3 ∧ K.frame_cut ≤ 1/5 ∧ K.predictor_cut ≤ 1 ∧
    ∃ (stage : ℕ → Stage) (first : ℕ) (θ : ℕ → ℝ) (factor : ℕ → Side) (C : ℝ) (q : ℕ), 0 ≤ C ∧
      ∀ β₀ : ℝ, ∃ (A : History G) (t : ℕ → ℕ)
          (Y : ∀ d N p, TransferData ((Labels.frames G).level d) A N p),
        A.Selected ∧
        A.levels.clock.kernel = K ∧ A.levels.clock.stage = stage ∧
        A.levels.clock.J 0 = first ∧ A.levels.clock.J 1 = first ∧
        A.levels.clock.theta = θ ∧ A.levels.clock.factor = factor ∧
        β₀ ≤ A.levels.clock.bar ∧
        (∀ k, (A.S.period k).val = (A.S.period 0).val + 4*k) ∧
        ((A.S.period 0).val : ℝ) ≤ C * Real.log A.levels.clock.bar ^ q ∧
        (tokenFamily A t Y).Makes ∧
        Extraction.Wcmain (tokenFamily A t Y) ∧
        ∀ f : Extraction.Order, MergeProof.East.CompleteWeak (tokenFamily A t Y) f

theorem hypothesisSplus {G : Gauge} (hG : G.Simple) : HypothesisSplus G := by
  obtain ⟨K, h1, h2, h3, h4⟩ := small_kernel G 3 (by norm_num)
  exact ⟨K, h1, h2, h3, short_history_tokens hG h4⟩

/-- Hypothesis (S+) contains hypothesis (S). -/
theorem HypothesisSplus.toS {G : Gauge} (h : HypothesisSplus G) : HypothesisS G := by
  obtain ⟨K, h1, h2, h3, stage, first, θ, factor, C, q, hC, H⟩ := h
  refine ⟨K, h1, h2, h3, stage, first, θ, factor, C, q, hC, fun β₀ => ?_⟩
  obtain ⟨A, t, Y, hA, e0, e1, e2, e3, e4, e5, hb, hk, hP, -⟩ := H β₀
  exact ⟨A, hA, e0, e1, e2, e3, e4, e5, hb, hk, hP⟩

theorem sheet_history_tokens : HypothesisSplus YM.Sheets.sheetGroup := hypothesisSplus YM.Sheets.sheetGroup_simple

theorem tube_history_tokens : HypothesisSplus Gauge.tubeGroup := hypothesisSplus Gauge.tubeGroup_simple

theorem seed_history_tokens : HypothesisSplus Gauge.seedGroup := hypothesisSplus Gauge.seedGroup_simple

end YM.PhysicalNext.Repeat.Legato
#print axioms YM.PhysicalNext.Repeat.Legato.short_history_tokens
#print axioms YM.PhysicalNext.Repeat.Legato.sheet_history_tokens
#print axioms YM.PhysicalNext.Repeat.Legato.tube_history_tokens
#print axioms YM.PhysicalNext.Repeat.Legato.seed_history_tokens
