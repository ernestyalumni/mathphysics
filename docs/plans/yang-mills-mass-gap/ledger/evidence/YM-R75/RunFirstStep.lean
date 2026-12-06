import YM.TraceExtension.Foundation.Dilate
import YM.TraceExtension.Margin.Pillar
import YM.FullVolume.Mark.Sanctum
import YM.FullVolume.Panel.Port
import YM.FullVolume.Panel.Beam

/-! The bodies of `ActionScalar.lean` and `RunHeading.lean` (this directory) without their import
lines, followed by `boutique_two_periods`. -/

/-! Lines 2-49 of `Integration/WilsonMeasuredPublicEntranceActionInvariant.lean` and lines 3-59 of
`Integration/WilsonMeasuredPublicEntranceActionPremium.lean` (November source at c1bb5a5, SHA-256
811fc9a9...86e6 and 84deb6bb...f52f) are copied verbatim below, because these two modules are not
in the compiled replay. Their imports are the first two lines above. -/

set_option autoImplicit false
noncomputable section
open scoped BigOperators Classical
namespace YM.Integration.WilsonMeasuredPublicEntranceActionInvariant
open Labels StressFlux Trace Maxwell Tensor
variable {G:Gauge}

theorem raw (simple:G.Simple) (v:Label G 4)
    (real:realBar v=v) (turn:∀ s:Signed,tensor s.ortho v=v) :
    ∃ u a:ℝ,v=u • unit G 4+a • square4 G:=by
  let D (i j:Axis) : Label G 4:=if i=j then v else 0
  have admitted:D ∈ RawTwo G:=by
    refine ⟨fun i j=>by simp [D,eq_comm],fun i j=>?_,fun s i j=>?_⟩
    · by_cases h:i=j <;> simp [D,h,conjR,real]
    · by_cases h:i=j
      · subst j
        simpa only [D,if_pos rfl,spinR,LinearMap.restrictScalars_apply,
          ←sq,sign_sq,one_smul] using turn s
      · simp [D,h,s.perm.injective.eq_iff]
  obtain ⟨t,src⟩:=labelStress_onto simple (⟨D,admitted⟩:RawTwo G)
  have diag (i:Axis):stress G t i i=v:=
    (congrArg (fun T:RawTwo G=>T.val i i) src).trans (if_pos rfl)
  have trace:=Finset.sum_congr (s₁:=Finset.univ) rfl (fun i _=>diag i)
  simp only [stress_of,if_true,Finset.sum_add_distrib,Finset.sum_const,
    ←Finset.smul_sum,Finset.card_univ,Fintype.card_fin] at trace
  refine ⟨t 0,t 1+4*t 2,?_⟩
  unfold square4
  linear_combination (norm := module) (-1/4:ℝ) • trace

theorem coordinates (simple:G.Simple) (F:Frame G 4) (y:F.Coeff)
    (real:∀ i,star (y i)=y i) (turn:∀ s:Signed,F.act s.ortho y=y) :
    ∃ u a:ℝ,y=u • F.e0+a • F.coords (square4 G):=by
  have bar:realBar (F.coords.symm y)=F.coords.symm y:=by
    apply F.coords.injective
    ext i
    rw [F.conj_basis,F.coords.apply_symm_apply,real]
  have spin (s:Signed) : tensor s.ortho (F.coords.symm y)=F.coords.symm y:=by
    apply F.coords.injective
    rw [←F.act_coords,F.coords.apply_symm_apply,turn]
  obtain ⟨u,a,h⟩:=raw simple _ bar spin
  use u,a
  simpa only [LinearEquiv.restrictScalars_apply,LinearEquiv.apply_symm_apply,
    map_add,F.coords_unit] using congrArg (F.coords.restrictScalars ℝ) h |>.trans
      (show (F.coords.restrictScalars ℝ) (u • unit G 4+a • square4 G)=_ from by
        rw [map_add,map_smul,map_smul]; change u • F.coords (unit G 4)+a • F.coords (square4 G)=_; rw [F.coords_unit])

end YM.Integration.WilsonMeasuredPublicEntranceActionInvariant

/-! The positive size, reality and signed symmetries of the original quadratic action
in every raw grade-four frame, before any physical station is selected. -/
set_option autoImplicit false
noncomputable section
namespace YM.Integration.WilsonMeasuredPublicEntranceActionPremium
open Lattice Labels StressFlux Trace
open scoped Classical BigOperators
variable {G:Gauge}

theorem grade : square4 G ∈ Grade (4,2) := by
  let L:Submodule ℝ (Label G 4):=(Grade (4,2)).restrictScalars ℝ
  change (1/4:ℝ) • (∑ i:Axis,∑ j:Axis,pair G i j i j)∈L
  apply L.smul_mem
  apply L.sum_mem
  intro i _
  apply L.sum_mem
  intro j _
  exact productPol_grade _ _

theorem positive (simple:G.Simple)(F:Frame G 4):
    0<F.coeffSize (F.core (F.coords (square4 G))) := by
  let y:=F.coords (square4 G)
  have empty:y 0=0:=F.power_coefficient 0 (F.zero_degree ▸ by decide : (4,2)≠F.grades 0) grade
  have center:F.core y=y:=by ext i;by_cases hi:i=0 <;> simp [Frame.core,hi,empty]
  rw [show F.core (F.coords (square4 G))=y from center]
  by_contra! h
  have none:y=0:=by
    funext i
    apply norm_eq_zero.mp
    exact le_antisymm ((Finset.single_le_sum (f:=fun j=>‖y j‖) (fun j _=>norm_nonneg _) (Finset.mem_univ i)).trans h) (norm_nonneg _)
  exact Margin.square_alive simple (F.coords.injective (none.trans (map_zero F.coords).symm))

theorem symmetries (F:Frame G 4):let y:=F.coords (square4 G)
    star y=y ∧ ∀s:Signed,F.act s.ortho y=y:=by
  let v:Fin 3→ℝ:=![0,1,0]
  let w:=Fin.cons (α:=fun _=>ℝ) 0 v
  have diag (i:Axis):stress G w i i=(4:ℝ) • square4 G:=by
    simpa [w,v] using Margin.quart (G:=G) v rfl rfl i i
  have origin:=((labelStress (G:=G) w).property.2.1 (0:Axis) 0)
  change conjR (stress G w 0 0)=stress G w 0 0 at origin
  rw [diag,map_smul] at origin
  have bar:realBar (square4 G)=square4 G:=by
    exact (smul_right_injective _ (by norm_num:(4:ℝ)≠0)) origin
  constructor
  · funext i
    change star (F.coords (square4 G) i)=_
    rw [←F.conj_basis,F.coords.symm_apply_apply,bar]
  · intro s
    have rot:=((labelStress (G:=G) w).property.2.2 s (0:Axis) 0)
    change spinR s (stress G w 0 0)=_ • stress G w _ _ at rot
    rw [diag,diag,←sq,sign_sq,one_smul,map_smul] at rot
    have native:tensor s.ortho (square4 G)=square4 G:=
      (smul_right_injective _ (by norm_num:(4:ℝ)≠0)) rot
    exact (F.act_coords ..).trans (congrArg F.coords native)
end YM.Integration.WilsonMeasuredPublicEntranceActionPremium
end

/-! ## YM-R75 corollaries

The leading map of one native column step acts on the quadratic action label by a real
scalar, and the coordinate output of a `Tool` on that label stays within `barunit` of it.
For two periods whose tools carry the same `Heading`, the two action scalars differ by at
most `2 * barunit (H.S.block m)`. -/
namespace YM.R75
open Finset Function Filter Set MeasureTheory Lattice Wilson RG Source Labels Extra.Histories Bid
open Planned.GuardedAtom Push Local Guard Motion PhysicalNext.Repeat Lotus
open YM.MergeProof YM.MergeProof.Matric Trace
open scoped BigOperators

variable {G : Gauge}

theorem act_zero (F : Frame G 4) : F.coords (square4 G) 0 = 0 :=
  F.power_coefficient 0 (F.zero_degree ▸ by decide : (4,2) ≠ F.grades 0)
    YM.Integration.WilsonMeasuredPublicEntranceActionPremium.grade

theorem core_act (F : Frame G 4) : F.core (F.coords (square4 G)) = F.coords (square4 G) := by
  ext i; by_cases hi : i = 0 <;> simp [Frame.core, hi, act_zero]

theorem vowel_act (F : Frame G 4) (L : Side) :
    vowel F L (F.coords (square4 G)) = F.coords (square4 G) := by
  funext i
  unfold vowel
  by_cases hg : F.grades i = (4,2)
  · rw [hg]; simp
  · rw [F.power_coefficient i (fun h => hg h.symm)
      YM.Integration.WilsonMeasuredPublicEntranceActionPremium.grade]
    simp

theorem act_ne (simple : G.Simple) (F : Frame G 4) : F.coords (square4 G) ≠ 0 := by
  intro h
  have hp := YM.Integration.WilsonMeasuredPublicEntranceActionPremium.positive simple F
  rw [h, map_zero] at hp
  simp [Frame.coeffSize] at hp

/-- Real invariant coordinate vectors lie in the plane of the unit and the action label,
with complex scalars written as real casts. -/
theorem plane (simple : G.Simple) (F : Frame G 4) (y : F.Coeff)
    (real : ∀ i, star (y i) = y i) (turn : ∀ s : Signed, F.act s.ortho y = y) :
    ∃ c r : ℝ, y = (c:ℂ) • F.e0 + (r:ℂ) • F.coords (square4 G) := by
  obtain ⟨c, r, h⟩ :=
    YM.Integration.WilsonMeasuredPublicEntranceActionInvariant.coordinates simple F y real turn
  refine ⟨c, r, ?_⟩
  rw [h]; funext i
  simp [Pi.add_apply, Pi.smul_apply, Complex.real_smul]

theorem size_plane (F : Frame G 4) (u c : ℂ) :
    F.coeffSize (u • F.e0 + c • F.coords (square4 G)) =
      ‖u‖ + ‖c‖ * F.coeffSize (F.coords (square4 G)) := by
  unfold Frame.coeffSize
  rw [Fin.sum_univ_succ, Fin.sum_univ_succ (f := fun i => ‖F.coords (square4 G) i‖)]
  simp [Frame.e0, act_zero, Fin.succ_ne_zero, Finset.mul_sum]

/-- A `Heading` acts on the quadratic action label by a nonzero real scalar. -/
theorem heading_scalar (simple : G.Simple) {F : Frame G 4} (T : Heading F) :
    ∃ β : ℝ, β ≠ 0 ∧ T.map (F.coords (square4 G)) = (β:ℂ) • F.coords (square4 G) := by
  obtain ⟨bar, turn⟩ := YM.Integration.WilsonMeasuredPublicEntranceActionPremium.symmetries (G := G) F
  have hstar (z : F.Coeff) : Motion.patch F ((1:Signed), true) z = star z := by
    unfold Motion.patch
    simp only [if_true]
    rw [show (1 : Signed).ortho = 1 from map_one Signed.inclusionO, Frame.act_one]
  have hact (s : Signed) (z : F.Coeff) : Motion.patch F (s, false) z = F.act s.ortho z := by
    unfold Motion.patch; simp
  have real : ∀ i, star (T.map (F.coords (square4 G)) i) = T.map (F.coords (square4 G)) i := by
    intro i
    have h1 := T.covariant (F.coords (square4 G)) ((1:Signed), true)
    rw [hstar, hstar, bar] at h1
    exact (congrFun h1 i).symm
  have inv : ∀ s : Signed, F.act s.ortho (T.map (F.coords (square4 G))) = T.map (F.coords (square4 G)) := by
    intro s
    have h2 := T.covariant (F.coords (square4 G)) (s, false)
    rw [hact, hact, turn s] at h2
    exact h2.symm
  obtain ⟨c, b, hcb⟩ := plane simple F _ real inv
  have hcore : F.core (T.map (F.coords (square4 G))) = T.map (F.coords (square4 G)) := by
    rw [← T.core_comm, core_act]
  have h0 : T.map (F.coords (square4 G)) 0 = 0 := by
    rw [← hcore]; simp [Frame.core]
  have hc : c = 0 := by
    have h := congrFun hcb 0
    rw [h0] at h
    simp [Frame.e0, act_zero] at h
    exact_mod_cast h.symm
  have hy : T.map (F.coords (square4 G)) = (b:ℂ) • F.coords (square4 G) := by
    rw [hcb, hc]; simp
  refine ⟨b, ?_, hy⟩
  rintro rfl
  apply act_ne simple F
  apply T.map.injective
  rw [hy, map_zero]; simp

open YM.MergeProof.Matric.Tool in
/-- The Heading-explicit form of `Tool.stained`, from exported lemmas only
(`scout`, `portX`, `pencil_x`, `budgets_orbit`, `Buys.tiny`). -/
theorem pages_lead {d : ℕ} {F : Frame G d} {B : SectionData F} {H : History G} {N p m : ℕ} {Y : Hol G}
    (P : Tool F H N p m) {W : Worth} {u ζ v : ℝ} {D : GaugeDoor (H.rep N p (m+1)) (H.rep N p m)}
    {T : Heading F} {X : Set Wing} (h : P.Cap B Y W D T u ζ v X) {S : Desk G (H.S.side (m+1) p)}
    (hw : Well (H.rep N p (m+1)) S (Real.sqrt (H.levels.clock.forcedAllowance (m+1))))
    (R : F.Index → Coin F Y S)
    (hR : ∀ i, ‖R i‖ ≤ (H.levels.params (m+1)).columns * F.coeffSize (F.core (Size.axis F i)))
    (x : F.Coeff) :
    F.coeffSize ((P.pages R x).x - T.leads (H.S.block m) x) ≤
      barunit (H.S.block m) * F.coeffSize (F.core x) := by
  have he (i : Tally F) := scout P h hw R hR i
  let f : F.Index → F.Coeff := fun i => (P.shot i (Coin.uses (R i))).x
  have hZ : (P.pages R x).x = repaint F f x := by
    unfold pages; rw [pencil_x]
    exact Finset.sum_congr rfl (fun i _ => congr_arg (chips F x i • ·) (portX P h hw R i))
  have hs : (0:ℝ) ≤ (H.levels.params (m+1)).columns :=
    zero_le_one.trans (H.levels.params (m+1)).columns_ge
  rw [hZ]
  refine (budgets_orbit F (H.S.block m) T f x (ζ*(1+(H.levels.params (m+1)).columns))
    (mul_nonneg h.budget.epsilon (add_nonneg zero_le_one hs)) (fun i => (he i).2.1)).trans ?_
  exact mul_le_mul_of_nonneg_right h.budget.tiny (Work.G08.size_nonneg ..)

/-- One period: the action coefficient of the step output is within `barunit` of the
leading scalar of the Heading carried by `Tool.Cap`. -/
theorem step_scalar (simple : G.Simple) {F : Frame G 4} {B : SectionData F} {H : History G}
    {N p m : ℕ} {Y : Hol G} (P : Tool F H N p m) {W : Worth} {u ζ v : ℝ}
    {D : GaugeDoor (H.rep N p (m+1)) (H.rep N p m)} {T : Heading F} {X : Set Wing}
    (h : P.Cap B Y W D T u ζ v X) {S : Desk G (H.S.side (m+1) p)}
    (hw : Well (H.rep N p (m+1)) S (Real.sqrt (H.levels.clock.forcedAllowance (m+1))))
    (R : F.Index → Coin F Y S)
    (hR : ∀ i, ‖R i‖ ≤ (H.levels.params (m+1)).columns * F.coeffSize (F.core (Size.axis F i)))
    (c ρ β : ℝ) (hy : (P.pages R (F.coords (square4 G))).x = (c:ℂ) • F.e0 + (ρ:ℂ) • F.coords (square4 G))
    (hβ : T.map (F.coords (square4 G)) = (β:ℂ) • F.coords (square4 G)) :
    |ρ - β| ≤ barunit (H.S.block m) := by
  have hl := pages_lead P h hw R hR (F.coords (square4 G))
  have hlead : T.leads (H.S.block m) (F.coords (square4 G)) = (β:ℂ) • F.coords (square4 G) := by
    change T.map (vowel F (H.S.block m) (F.coords (square4 G))) = _
    rw [vowel_act, hβ]
  have hdiff : (P.pages R (F.coords (square4 G))).x - T.leads (H.S.block m) (F.coords (square4 G)) =
      (c:ℂ) • F.e0 + (((ρ - β : ℝ)) : ℂ) • F.coords (square4 G) := by
    rw [hy, hlead]; push_cast; rw [sub_smul]; abel
  rw [hdiff, size_plane, core_act] at hl
  have hpos := YM.Integration.WilsonMeasuredPublicEntranceActionPremium.positive simple F
  rw [core_act] at hpos
  have hn : ‖((ρ - β : ℝ) : ℂ)‖ = |ρ - β| := Complex.norm_real _ |>.trans (Real.norm_eq_abs _)
  rw [hn] at hl
  have hb : |ρ - β| * F.coeffSize (F.coords (square4 G)) ≤
      barunit (H.S.block m) * F.coeffSize (F.coords (square4 G)) :=
    le_trans (le_add_of_nonneg_left (norm_nonneg _)) hl
  exact le_of_mul_le_mul_right hb hpos

/-- Two periods at the same cutoff and level whose tools carry the same Heading: the
two action coefficients of the step outputs differ by at most `2 * barunit`. -/
theorem two_periods (simple : G.Simple) {F : Frame G 4} {B : SectionData F} {H : History G}
    {N p q m : ℕ} {Y : Hol G} {T : Heading F}
    (P₁ : Tool F H N p m) {W₁ : Worth} {u₁ ζ₁ v₁ : ℝ} {D₁ : GaugeDoor (H.rep N p (m+1)) (H.rep N p m)}
    {X₁ : Set Wing} (h₁ : P₁.Cap B Y W₁ D₁ T u₁ ζ₁ v₁ X₁) {S₁ : Desk G (H.S.side (m+1) p)}
    (hw₁ : Well (H.rep N p (m+1)) S₁ (Real.sqrt (H.levels.clock.forcedAllowance (m+1))))
    (R₁ : F.Index → Coin F Y S₁)
    (hR₁ : ∀ i, ‖R₁ i‖ ≤ (H.levels.params (m+1)).columns * F.coeffSize (F.core (Size.axis F i)))
    (P₂ : Tool F H N q m) {W₂ : Worth} {u₂ ζ₂ v₂ : ℝ} {D₂ : GaugeDoor (H.rep N q (m+1)) (H.rep N q m)}
    {X₂ : Set Wing} (h₂ : P₂.Cap B Y W₂ D₂ T u₂ ζ₂ v₂ X₂) {S₂ : Desk G (H.S.side (m+1) q)}
    (hw₂ : Well (H.rep N q (m+1)) S₂ (Real.sqrt (H.levels.clock.forcedAllowance (m+1))))
    (R₂ : F.Index → Coin F Y S₂)
    (hR₂ : ∀ i, ‖R₂ i‖ ≤ (H.levels.params (m+1)).columns * F.coeffSize (F.core (Size.axis F i)))
    (c₁ ρ₁ c₂ ρ₂ : ℝ)
    (hy₁ : (P₁.pages R₁ (F.coords (square4 G))).x = (c₁:ℂ) • F.e0 + (ρ₁:ℂ) • F.coords (square4 G))
    (hy₂ : (P₂.pages R₂ (F.coords (square4 G))).x = (c₂:ℂ) • F.e0 + (ρ₂:ℂ) • F.coords (square4 G)) :
    |ρ₁ - ρ₂| ≤ 2 * barunit (H.S.block m) := by
  obtain ⟨β, -, hβ⟩ := heading_scalar simple T
  have e₁ := step_scalar simple P₁ h₁ hw₁ R₁ hR₁ c₁ ρ₁ β hy₁ hβ
  have e₂ := step_scalar simple P₂ h₂ hw₂ R₂ hR₂ c₂ ρ₂ β hy₂ hβ
  calc |ρ₁ - ρ₂| ≤ |ρ₁ - β| + |β - ρ₂| := abs_sub_le _ _ _
    _ = |ρ₁ - β| + |ρ₂ - β| := by rw [abs_sub_comm β ρ₂]
    _ ≤ 2 * barunit (H.S.block m) := by linarith

end YM.R75

#print axioms YM.R75.heading_scalar
#print axioms YM.R75.pages_lead
#print axioms YM.R75.step_scalar
#print axioms YM.R75.two_periods

/-! Lines 19-72 and 85-151 of `FullVolume/Panel/Port.lean` (November source at c1bb5a5), with the
definitions already compiled there omitted, the two private helper lemmas renamed (`seekD`, `dozeD`),
and `ledgerHere` restated as `ledgerHereD`: its conclusion names the Heading that the original proof
constructs, `Seal.donne … (Warehouse.flight (Issue.trail V) N m) …`, instead of an existential. -/

set_option autoImplicit false
noncomputable section
namespace YM.PhysicalNext.Repeat.Cub
open Circlet
open Function Filter Set Lattice RG Pressure Pressure.Tube Tree Wilson Finset MeasureTheory
open ConnectedActivityE6 Shell Coat SliceRows Pulse Mask Raw Matter Pond
open Push Push.AbsoluteSums Gas Ursell Trees Multiple Letter OmitClusters RG Shoot Precision SectorMeasure Oriented Reserves
open AnalyticBridge VerifiedReset Collection Quotes UVNext Next.Scheduling Org
open Extra.Iteration Greenbelt Match Song Refrain
open ConnectedActivityE6.Blaze Blaze.March Captain Silica Height Brim Time Supply Input Testing PriceCompiler Opera
open JointLoad JointLoad.Heir JointLoad.Heir.Suite JointLoad.Psalm Clockwork Roof Daisy Charity Rain Roost Lotus Blush Mallow
open UVNext.CouplingReset Animals Marlin Progress.DirectedRecipe Ovens Ovens.Pipes
open Extra.Histories Extra.Histories.Doors Next.Foundations YM.Planned.GuardedAtom Labels Peak Mercury Graces
open Planned.PrimaryIntegral295 WaterLevels
open scoped Topology InnerProductSpace Matrix.Norms.Frobenius ContDiff BigOperators Classical
variable {G : Gauge}{M : Metals G}{D:Rolls M.p}{A:Alloy M D}{Q:ℕ→ℕ→ Teller G}{C: Programs M.p}
   {r p:ℕ→ℕ} {R:ℕ→ℕ→Record}{B:Factor A}{V:Bolt A}
local notation "cc"=> A.B.a
variable {m N n d:ℕ} (hm:m<N)
local notation "J"=> A.B.a.clock.J (m+1)
local notation "T"=> A.B.a.clock.J m
local notation "B₁"=> A.B.a.budget m
local notation "B₂"=> A.B.a.budget (m+1)
local notation "X"=> A.B.a.clock.op m n
local notation "V0"=> ships A.B N m n
local notation "V1"=> forecast V m N n
local notation "L"=> D.L J
local notation "y"=> A.B.a.clock.hatBeta m
local notation "v"=> R J T
local notation "u"=> C J T
local notation "vT"=> M.p.profile J
local notation "vB"=> M.p.profile T
local notation "r'"=> B.span J T
set_option quotPrecheck false
variable (hP:Circlet.Pitch M.p M.K Q C r) (hp: Pads D R Q M.K C A.delay) (hc: Decked C D R B.span B.shape A.delay) (hb:goodD M.p (A.B.a.clock.J (m+1)) (A.B.a.clock.J m) d)(hV:Nest B V) (hC:Mallow.Arrives B.shape A.delay)
local notation "F"=> (Labels.frames G).level d
local notation "n₀"=> A.B.a.S.side m n
local notation "n₁"=> A.B.a.S.side (m+1) n
variable {K:In A.B.a m n} {meshT:ℕ→∀ p, Trail A.B.a p} {x t:ℝ} (H: Spring B N m n x t K)(z: Icc x t)
local notation "Z"=> houseS H z
set_option quotPrecheck false
open PPX MergeProof Next.Free Bid
variable (he : (A.B.bake.make meshT).rep N n m=H.result z.val) (ht: (A.B.bake.make meshT).rep N n (m+1)=K z.val) (g:G.Simple)
   (hC': Graces.Moms B.prices M.K B.span M.p.floorL)(hw: Graces.Cruise B.prices D B.recordP B.span B.shape A.delay) (hT: Cub.MainTest B.target B.expense B.span D B.shape C R A.delay)
   {E:ℕ→ℝ}(h' : Chop M.p E B.span) {W:Bid.Worth}(hY:Doors.Budget A.B.a E W) (hκ:Comply B.shape A.delay)
local notation "H!"=> A.B.bake.make meshT
local notation "DO"=> duet (A.B.bake.make meshT) N n m he ht (sandboxK H z)
local notation "Rt"=> K z
local notation "ε0"=> Cub.title G vT
local notation "Πt"=> localSection G d
open MergeProof.Matric
variable (choice : (A.B.bake.make meshT).Selected)(hs: HasSlots ((A.B.bake.make meshT).rep N n m).p ((A.B.bake.make meshT).rep N n m).activities)(hr : HasSlots (K z).p (K z).activities)
local notation "sk"=> Guard.Keeper.sufficient hs

private lemma seekD {G':Gauge}{n:Side}(B:BudgetPoint)(X_:Support n)(F_:Config G' n→ℂ)(h:∃ c,B.supBounds 0 X_ F_ c): B.supBounds 0 X_ F_ (sInf {y_| B.supBounds 0 X_ F_ y_}):= ⟨le_csInf h (fun i hi=> hi.1), fun i hi l hl ht=> le_csInf h (fun i' hf=> hf.2 i hi l hl ht)⟩
private lemma dozeD {ι:Type}[Nonempty ι](f:ι→ℂ)(h:∃ y_:ℝ,∀ V,‖f V‖≤y_)(V): ‖f V‖ ≤ sInf {y_|∀ V,‖f V‖≤y_}:= le_csInf h fun u_ hu=> hu V
variable (hsBlend: Push.Local.Readable (hol G) (localSection G d) (K z).p (A.B.a.S.side (m+1) n) (Cub.title G (M.p.profile (A.B.a.clock.J (m+1)))))
local notation "tap"=> Cub.shade H z hs hr hsBlend
local notation "ζ0"=> (2*(Real.exp ((H!).rep N n (m+1)).p.supportExponent*ε0))
include g choice hs hr hP hp hc hb hV hC hC' hw hT he ht h' hY hκ hm
-- choose guard L same. t≈τv. cast valuation map.Record.v
set_option maxHeartbeats 450000 in
lemma ledgerHereD (hd: d+3≤ T):
   ∃ (hj : d ≤ A.B.a.clock.J (m+1)) (hb' : Blend 2 (A.B.a.budget (m+1)).threshold (A.B.a.budget m).threshold),
   ∀ (Xk:Wing→Prop), (∀ (i:Support n₁)(he:0∈i), Xk (.logKey (Blush.found 0 i he))) → MergeProof.Matric.Plate.Prints Πt H! N n m (hol G) tap (Seal.donne (localSection G d) (sound G d) M.p.kernel.penalty_pos (A.B.a.clock.adm m) (Next.Foundations.valuation G d) (Warehouse.flight (Issue.trail V) N m) hj hb') (E J) (Doors.rate ((H!).S.block m)) (2*(Real.exp ((H!).rep N n (m+1)).p.supportExponent* Cub.title G vT)) DO Xk :=by
  -- copy Glass
  let Tx:= A.B.a; let i:= Tx.clock.J m; let j:=Tx.clock.J (m+1); let L':=D.L j; let K₀:= Tx.budget m; let K':= Tx.budget (m+1)
  let R₀:= localSection G d; let H':= (A.B.bake.make meshT); let V₀ :=H'.rep N n m; let V₁:=H'.rep N n (m+1); let a:= K'.threshold; let b:= K₀.threshold
  have hz := step_paid A.B.a m
  have hδ : d+3≤ i:=hd; have hq: d ≤ i:= (Nat.le_add_right d 3).trans hδ
  have hj:d ≤ j:= hq.trans hz.1
  obtain ⟨T'⟩:= hT _ _ (A.B.valid.pays m) i d (first_le A.B.valid m) hz hδ
  let W:= M.p.kernel; have hb' : Blend 2 a b:= T'.scaleP _ _ rfl (Circlet.shifting (A:=A) (m:=m)).1
  have hi:= Tx.clock.adm m; have hj':=Tx.clock.adm (m+1); let P':=Warehouse.flight (Issue.trail V) N m; let k:= Seal.donne R₀ (sound G d) W.penalty_pos hi (Next.Foundations.valuation G d) P' hj hb'
  let uP:= matrix R₀ (sound G d) (Carrier.stored P' W.penalty W.penalty_pos hi) a b
  let cap:= Seal.cap R₀ (sound G d) W.penalty_pos hi (Next.Foundations.valuation G d) hj' hj (one_le_two (α:=ℝ))
  have he':(H!).S.block m=L:=PriceCompiler.block_eq A.B.valid m
  let ν:=(H!).rep N n m
  refine ⟨hj,hb',fun Xk hx=>?_⟩ -- hp with arg ht. apply Volley turnout
  have hβ: (Rt).p= K' := (H.knows _ z.2).1.point
  have hE:Real.exp ((H!).rep N n (m+1)).p.supportExponent=Real.exp (Rt).p.supportExponent:=by rw [ht]
  rw [he',hE]; let ay:= E j; let u0:= Doors.rate L; let t':=2*(Real.exp (Rt).p.supportExponent*ε0)
  let W':= (A.B.bake.make meshT); let K0:= W'.rep N n (m+1)
  apply printsWave Πt H! N n m (hol G) (K z) L tap ht he'; constructor
  case heading=>
     have hσ: Planned.GuardedAtom.Forecast uP cap:= Cub.leading P' R₀ (sound G d) (Next.Foundations.valuation G d) W hi hj hb'
     have hh: Local.triangularPrice F cap ≤ E J:= (h' _ _ hz (first_le A.B.valid m) d hd).2 hj' hi hj
     intro i'; exact hσ.quote hh i'
  case main=>
    intro i' Q' p₁
    change Span Πt H! _ _ _ (hol G) (tell (Cub.border H z hs hr hsBlend i')) _ _ _ _ _ _ _ _ _ _
    unfold Cub.border; split
    next hi' =>
       subst i'; have hp : 0 ≤ t':=mul_nonneg zero_le_two (mul_nonneg (Real.exp_pos _).le (zero_le_one.trans (Cub.title_one ..)))
       have h:=MergeProof.currencyX Πt H! N n m (hol G) (K z) L Xk DO choice hm ht he' ay u0 t' hp k
       change Span _ _ _ _ _ _ _ _ _ (Q' 0) _ _ _ _ _ _ _;rw [show Q' 0=1 from Pi.single_eq_same _ _];
       exact Matric.Span.close sk h choice hm.le
    next hi' =>
       have hwz:Heir.Release.accepts (B.span J T) (M.p.profile j).supportExponent ((M.p.profile i).supportExponent+2) L:= hC' _ _ d hb _ (D.large _).need|>.1
       have h:= jewelJ hm hP hp hc hb hV hC H z hsBlend hr i' g he ht choice hs hd h' hY hκ hi' T' hi hj hb' Xk (hx _ ankle) hwz
       have hQ:= Matric.Span.close sk h choice hm.le
       rw [show Q' 0=0 from Pi.single_eq_of_ne (Ne.symm hi') _]; exact hQ
  case regular=>
    intro i' f x₁ t₁ t₂ hq hp'
    let t:= sInf {b| (K z).p.supBounds 0 (mapSeat i') f b}; have hg: (K z).p.supBounds 0 (mapSeat i') f t:= seekD _ _ f ⟨_,hp'⟩; have ht' : t ≤ x₁:= csInf_le ⟨0,fun _ h=> h.1⟩ hp'
    have hX : (tap).tint i' f=prepare H z hs (float (K z) 0 (mapSeat i') (spot _ _) f t hq.smooth hg hr):= by unfold shade; dsimp only; unfold cologne; rw [dif_pos ⟨hq,x₁,hp'⟩ ]; rfl -- about `spot`
    have hz:= basalJ g hm hs choice hC hC' hw hd hY hκ H z ht he hr (mapSeat i') t f hq hg Xk (hx _ (spot _ _))

    have hZ: (K z).p.mass (mapSeat (n:=n₁) i') t ≤ (Rt).p.mass (mapSeat (n:=n₁) i') x₁:= mul_le_mul_of_nonneg_left ht' (Real.exp_pos _).le
    have hv' := mul_le_mul_of_nonneg_left hZ (Doors.rate_pos L).le
    rw [hX];  exact (Matric.Span.close sk hz choice hm.le).weaken hv' hv' (mul_le_mul_of_nonneg_left hZ zero_le_two)
  case forced=>
    intro i' f c' q' hh hx' hf hg he''
    let t:=sInf {b|∀ V,‖f V‖ ≤ b}; have hz'(p):‖f p‖ ≤ t:=dozeD _ ⟨c',he''⟩ _
    have hp': t ≤ c':=csInf_le ⟨0,fun y' hy=>le_trans (norm_nonneg (f 1)) (hy _)⟩ he''
    have hX:(tap).ink i' f=prepare H z hs (fan (K z) 0 i' f t hz' hf):= by unfold shade; dsimp only; unfold trick; rw [dif_pos ⟨hf,hh,c',he''⟩]; rfl
    let o:= (K z).p.mass ((K z).activities.forced i').support t
    have hS:0≤ Real.sqrt (A.B.a.clock.forcedAllowance (m+1)):= Real.sqrt_nonneg _
    have hV : o≤ (K z).p.mass ((K z).activities.forced i').support c':= mul_le_mul_of_nonneg_left hp' (Real.exp_pos _).le
    have hv:=mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right hV hS) (Doors.rate_pos L).le
    have heK:= heavyJ g hm hs choice hC H z he ht hY hκ hq Xk i' f t hx' hh hf hz'
    rw [hX]; exact (Matric.Span.close sk heK choice hm.le).weaken hv hv (mul_le_mul_of_nonneg_left hV zero_le_two)
  intro i; change Cub.trick H z hs i 0= _; unfold trick; rw [dif_neg (fun ⟨_,r,_⟩=>r rfl)]; rfl
end YM.PhysicalNext.Repeat.Cub

/-! The context of `FullVolume/Panel/Beam.lean` (lines 6–27, 35–41, 44–47 and 50 of the pinned
source; its definitions are compiled and omitted), followed by `ticketsD`, the `Tool.Cap` half of
`Boutique.tickets` (lines 56–62) with `ledgerHereD` in place of `ledgerHere`. -/
set_option autoImplicit false
noncomputable section
namespace YM.PhysicalNext.Repeat.Legato
open Function Filter Set Lattice RG RG.Supply Wilson Precision Supply Input Org Extra.Histories Source
open JointLoad JointLoad.Heir JointLoad.Heir.Suite JointLoad.Psalm Clockwork
open AnalyticBridge VerifiedReset Collection Quotes Next.Scheduling Extra.Iteration Song Geo
open ThroughLaunch Roof Push.PriceCompiler Further.StrongStartup SectorNext
open WilsonStartup Progress.DirectedRecipe Time Next.Foundations UVNext.CouplingReset
open Cub Circlet Graces Roost Planned.GuardedAtom
open Mallow Lotus
open scoped Topology BigOperators Classical Matrix.Norms.Frobenius ContDiff Interval InnerProductSpace
variable {G : Gauge} (hG : G.Simple)
namespace Bandage
variable {M : Metals G} {P:Rolls M.p}{A:Alloy M P}{X:Factor A}{C : ℕ→ℝ}{K:Bid.Worth} (b:Bandage X C K) (Y:Bolt A)
open YM.MergeProof
local notation "H"=> Issue.trail Y
set_option quotPrecheck false
local notation "G'"=> Labels.frames G
open Matric
open Guard
variable {Y}
namespace Boutique
variable {meshT:ℕ→∀ p,RG.Shoot.Trail A.B.a p}{N p m d:ℕ}
local notation "H!"=> A.B.bake.make meshT
local notation "μ"=> (0:ℝ)
variable (U: Boutique X meshT N p m)(choice: (A.B.bake.make meshT).Selected)(hd:d+3 ≤ A.B.a.clock.J m)
local notation "ris"=> (H!).rep N p (m+1)
local notation "R'"=> (H!).rep N p m
local notation "fa"=> (Labels.frames G).level d
local notation "J"=> A.B.a.clock.J (m+1)
local notation "t"=> A.B.a.clock.J m
open Motion
open YM.Planned.PrimaryIntegral295 YM.Planned.PrimaryIntegral295.PPX in
include hG Y in
/-- `Tool.Cap` for the concrete tool `castT` with the named, period-free Heading. -/
lemma ticketsD (hz:Nest X Y) :
    ∃ (hj : d ≤ A.B.a.clock.J (m+1)) (hb' : Blend 2 (A.B.a.budget (m+1)).threshold (A.B.a.budget m).threshold) (V : Set Wing),
      Tool.Cap (U.castT b choice hd) (localSection G d) (hol G) K U.gate
        (Seal.donne (localSection G d) (sound G d) M.p.kernel.penalty_pos (A.B.a.clock.adm m)
          (Next.Foundations.valuation G d) (Warehouse.flight (Issue.trail Y) N m) hj hb')
        (C (A.B.a.clock.J (m+1))) (Doors.rate ((A.B.bake.make meshT).S.block m)) (waybill A.B.a m) V := by
    obtain ⟨hj,hb',hV⟩:= ledgerHereD U.hx b.songs b.PStage b.wait (Graces.feet hd b.clock) hz b.r U.stock center U.taught rfl hG b.tunes b.furthering b.corners b.shape b.clock b.stamp choice U.down U.up (okC b U choice hd) hd
    let Y':= Keeper.sufficient U.up; let n:=A.B.a.S.side (m+1) p; let A₀:=(0:Site n); let X₀ (i:{i: Support n// A₀∈i}): Wing:=.logKey (Blush.found 0 i.val i.property); let Xk(q : StockTag n): Wing:= Wing.gasKey (cart (R:=ris) Y' q);let V' := Set.range X₀ ∪ Set.range Xk; have hf: V'.Finite:= (Set.finite_range X₀).union (Set.finite_range Xk)
    refine ⟨hj,hb',V',⟨choice,U.hx,sound_duet (H!) N p m U.taught _ (sandboxK U.stock center) _ (sounds hG U.hx U.stock center b.r),hf,fun i=> Or.inr ⟨i,rfl⟩,?_ ,b.clock.fits H! rfl m d (by omega),?_,(glyphBound A.B.a (m+1)).2,sound G d⟩⟩
    · unfold waybill; rw [params_eq A.B.valid]
      have h := hV V' (fun i hi=> Or.inl ⟨⟨i,hi⟩,rfl⟩)
      have e : ((H!).rep N p (m+1)).p.supportExponent = (A.B.a.budget (m+1)).supportExponent := by
        rw [(choice.represents N p (m+1) U.hx).vac]; rfl
      rw [e] at h; exact h
    unfold waybill; exact mul_nonneg zero_le_two (mul_nonneg (Real.exp_pos _).le (zero_le_one.trans (Cub.title_one ..)))
end Boutique
end Bandage
end YM.PhysicalNext.Repeat.Legato

/-! ## The concrete tools of two periods

For the construction's tools `castT` at one cutoff and level on two periods, `ticketsD` supplies
`Tool.Cap` with the same named Heading, so `YM.R75.two_periods` applies with no hypothesis on the
Heading. -/
namespace YM.PhysicalNext.Repeat.Legato
open Function Filter Set Lattice RG RG.Supply Wilson Precision Supply Input Org Extra.Histories Source
open Cub Circlet Graces Roost Planned.GuardedAtom
open Mallow Lotus
namespace Bandage
open YM.MergeProof Matric Next.Foundations
namespace Boutique
variable {G : Gauge} {M : Metals G} {P:Rolls M.p}{A:Alloy M P}{X:Factor A}{C : ℕ→ℝ}{K:Bid.Worth}

theorem boutique_two_periods (hG : G.Simple) (b : Bandage X C K) {Y : Bolt A} (hz : Nest X Y)
    {meshT : ℕ→∀ p,RG.Shoot.Trail A.B.a p} {N m p q : ℕ}
    (U₁ : Boutique X meshT N p m) (U₂ : Boutique X meshT N q m)
    (choice : (A.B.bake.make meshT).Selected) (hd : 4+3 ≤ A.B.a.clock.J m)
    {S₁ : Desk G ((A.B.bake.make meshT).S.side (m+1) p)}
    (hw₁ : Well ((A.B.bake.make meshT).rep N p (m+1)) S₁
      (Real.sqrt ((A.B.bake.make meshT).levels.clock.forcedAllowance (m+1))))
    (R₁ : ((Labels.frames G).level 4).Index → YM.MergeProof.Matric.Coin ((Labels.frames G).level 4) (hol G) S₁)
    (hR₁ : ∀ i, ‖R₁ i‖ ≤ ((A.B.bake.make meshT).levels.params (m+1)).columns *
      ((Labels.frames G).level 4).coeffSize (((Labels.frames G).level 4).core (Size.axis _ i)))
    {S₂ : Desk G ((A.B.bake.make meshT).S.side (m+1) q)}
    (hw₂ : Well ((A.B.bake.make meshT).rep N q (m+1)) S₂
      (Real.sqrt ((A.B.bake.make meshT).levels.clock.forcedAllowance (m+1))))
    (R₂ : ((Labels.frames G).level 4).Index → YM.MergeProof.Matric.Coin ((Labels.frames G).level 4) (hol G) S₂)
    (hR₂ : ∀ i, ‖R₂ i‖ ≤ ((A.B.bake.make meshT).levels.params (m+1)).columns *
      ((Labels.frames G).level 4).coeffSize (((Labels.frames G).level 4).core (Size.axis _ i)))
    (c₁ ρ₁ c₂ ρ₂ : ℝ)
    (hy₁ : ((U₁.castT b choice hd).pages R₁ (((Labels.frames G).level 4).coords (Trace.square4 G))).x =
      (c₁:ℂ) • ((Labels.frames G).level 4).e0 + (ρ₁:ℂ) • ((Labels.frames G).level 4).coords (Trace.square4 G))
    (hy₂ : ((U₂.castT b choice hd).pages R₂ (((Labels.frames G).level 4).coords (Trace.square4 G))).x =
      (c₂:ℂ) • ((Labels.frames G).level 4).e0 + (ρ₂:ℂ) • ((Labels.frames G).level 4).coords (Trace.square4 G)) :
    |ρ₁ - ρ₂| ≤ 2 * Bid.barunit ((A.B.bake.make meshT).S.block m) := by
  obtain ⟨hj₁, hb₁, V₁, h₁⟩ := ticketsD hG b U₁ choice hd hz
  obtain ⟨hj₂, hb₂, V₂, h₂⟩ := ticketsD hG b U₂ choice hd hz
  exact YM.R75.two_periods hG (U₁.castT b choice hd) h₁ hw₁ R₁ hR₁ (U₂.castT b choice hd) h₂ hw₂ R₂ hR₂
    c₁ ρ₁ c₂ ρ₂ hy₁ hy₂
end Boutique
end Bandage
end YM.PhysicalNext.Repeat.Legato

#print axioms YM.PhysicalNext.Repeat.Cub.ledgerHereD
#print axioms YM.PhysicalNext.Repeat.Legato.Bandage.Boutique.ticketsD
#print axioms YM.PhysicalNext.Repeat.Legato.Bandage.Boutique.boutique_two_periods
