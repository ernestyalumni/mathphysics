import YM.TraceExtension.Foundation.Dilate
import YM.TraceExtension.Margin.Pillar
import YM.FullVolume.Mark.Sanctum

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
