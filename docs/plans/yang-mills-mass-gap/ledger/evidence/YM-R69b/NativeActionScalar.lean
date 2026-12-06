import YM.FullVolume.Cross
import YM.Integration.WilsonMeasuredPublicEntranceActionPremium
import NativeTerminalTransport

/-! The relative terminal map on the nonunit scalar action channel. -/
set_option autoImplicit false
noncomputable section
namespace YM.R69b.Action
open Labels Source RG
open Integration.WilsonMeasuredPublicEntranceActionPremium
variable {G : Gauge} {F : Frame G 4} {H : History G} {A : Hol G} {C : SectionData F}
variable {r N p q : ℕ} {T : TransferData F H N p} {U : TransferData F H N q}

def relative (T : TransferData F H N p) (U : TransferData F H N q) :=
  T.terminal.symm.trans U.terminal

theorem fixes_unit (B : T.Based A C r) (D : U.Based A C r) :
    relative T U F.e0 = F.e0 := by
  have ht : T.terminal (unitVec F H N) = unitVec F H r :=
    (B.reads _).symm.trans (B.unit_coord r le_rfl B.ref)
  have hu : U.terminal (unitVec F H N) = unitVec F H r :=
    (D.reads _).symm.trans (D.unit_coord r le_rfl D.ref)
  have eq : relative T U (unitVec F H r) = unitVec F H r := by
    change U.terminal (T.terminal.symm (unitVec F H r)) = _
    rw [← ht, T.terminal.symm_apply_apply]
    exact hu.trans ht.symm
  simp only [unitVec, map_smul] at eq
  exact (smul_right_injective _ (pow_ne_zero _ (Complex.ofReal_ne_zero.mpr (H.S.a_pos r).ne'))) eq

private theorem action_line (simple : G.Simple) (M : F.Coeff ≃ₗ[ℂ] F.Coeff)
    (unit_preimage : ∀ c : ℂ, ∃ k : ℂ, M (k • F.e0) = c • F.e0)
    (y : F.Coeff) (hy : 0 < F.coeffSize (F.core y))
    (zreal : star (M y) = M y) (zrot : ∀ s : Signed, F.act s.ortho (M y) = M y)
    (isAction : y = F.coords (Trace.square4 G)) :
    ∃ b a : ℝ, a ≠ 0 ∧ M y = (b:ℂ) • F.e0 + (a:ℂ) • y := by
  subst y
  obtain ⟨b,a,h⟩ := Integration.WilsonMeasuredPublicEntranceActionInvariant.coordinates
    simple F (M (F.coords (Trace.square4 G))) (congrFun zreal) zrot
  have hc : M (F.coords (Trace.square4 G)) = (b:ℂ) • F.e0 + (a:ℂ) • (F.coords (Trace.square4 G)) := by
    simpa [Complex.real_smul] using h
  refine ⟨b,a,?_,hc⟩
  intro ha
  have hu : M (F.coords (Trace.square4 G)) = (b:ℂ) • F.e0 := by simpa [ha] using hc
  obtain ⟨k,hk⟩ := unit_preimage (b:ℂ)
  have hyu : (F.coords (Trace.square4 G)) = k • F.e0 := M.injective (hu.trans hk.symm)
  have null : F.core F.e0 = 0 := by
    funext i
    by_cases hi : i = 0 <;> simp [Frame.core, Frame.e0, hi]
  simp [hyu, null, Frame.coeffSize] at hy

theorem scalar (simple : G.Simple) (B : T.Based A C r) (D : U.Based A C r) :
    let y := F.coords (Trace.square4 G)
    ∃ b a : ℝ, a ≠ 0 ∧ relative T U y = (b:ℂ) • F.e0 + (a:ℂ) • y := by
  intro y
  obtain ⟨hy,hk⟩ := symmetries F
  have hy' : star (T.terminal.symm y) = T.terminal.symm y := by
    apply T.terminal.injective
    rw [T.terminal.apply_symm_apply, B.realForm, T.terminal.apply_symm_apply]
    exact hy
  have hk' (s : Signed) : F.act s.ortho (T.terminal.symm y) = T.terminal.symm y := by
    apply T.terminal.injective
    rw [T.terminal.apply_symm_apply, B.orients, T.terminal.apply_symm_apply]
    exact hk s
  have zreal : star (relative T U y) = relative T U y := by
    change star (U.terminal (T.terminal.symm y)) = U.terminal (T.terminal.symm y)
    rw [← D.realForm, hy']
  have zrot (s : Signed) : F.act s.ortho (relative T U y) = relative T U y := by
    change F.act s.ortho (U.terminal (T.terminal.symm y)) = U.terminal (T.terminal.symm y)
    rw [← D.orients, hk']
  apply action_line simple (relative T U) _ y (positive simple F) zreal zrot rfl
  intro c
  exact ⟨c, by rw [map_smul, fixes_unit B D]⟩

theorem forward_scalar (simple : G.Simple) (B : T.Based A C r) :
    let y := F.coords (Trace.square4 G)
    ∃ b a : ℝ, a ≠ 0 ∧ T.terminal y = (b:ℂ) • F.e0 + (a:ℂ) • y := by
  intro y
  obtain ⟨hy,hk⟩ := symmetries F
  apply action_line simple T.terminal _ y (positive simple F) _ _ rfl
  · intro c
    let ar : ℂ := (H.S.a r : ℂ)^4
    let an : ℂ := (H.S.a N : ℂ)^4
    have hr : ar ≠ 0 := pow_ne_zero _ (Complex.ofReal_ne_zero.mpr (H.S.a_pos r).ne')
    have hu : T.terminal (an • F.e0) = ar • F.e0 :=
      (B.reads _).symm.trans (B.unit_coord r le_rfl B.ref)
    refine ⟨(c/ar)*an, ?_⟩
    rw [mul_smul, map_smul, hu, smul_smul, div_mul_cancel₀ _ hr]
  · rw [← B.realForm, hy]
  · intro s
    rw [← B.orients, hk s]

theorem run_scalar (R : PhysicalNext.Repeat.Legato.Run G) (simple : G.Simple)
    {N p q : ℕ} (hr : R.t 4 ≤ N) :
    let F := (Labels.frames G).level 4
    let y := F.coords (Trace.square4 G)
    ∃ b a : ℝ, a ≠ 0 ∧ (R.stories 4 N q).terminal ((R.stories 4 N p).terminal.symm y) =
      (b:ℂ) • F.e0 + (a:ℂ) • y :=
  scalar simple (R.makes.calibrated 4 N p hr) (R.makes.calibrated 4 N q hr)

abbrev Form (F : Frame G 4) := F.Coeff →ₗ[ℂ] F.Coeff →ₗ[ℂ] ℂ
def centeredForm (K : Form F) := ∀ v, K F.e0 v = 0 ∧ K v F.e0 = 0

private theorem scale (K : Form F) (hK : centeredForm K) (b a : ℂ) (y : F.Coeff) :
    K (b • F.e0 + a • y) (b • F.e0 + a • y) = a^2 * K y y := by
  simp [map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply, smul_eq_mul,
    (hK _).1, (hK _).2, pow_two, mul_assoc]

/-- Clearing the denominator also works when a connected reference moment vanishes. -/
theorem shape (simple : G.Simple) (B : T.Based A C r) (D : U.Based A C r)
    (K L : Form F) (hK : centeredForm K) (hL : centeredForm L) :
    let y := F.coords (Trace.square4 G)
    let z := relative T U y
    K z z * L y y = K y y * L z z := by
  intro y z
  obtain ⟨b,a,_,h⟩ := scalar simple B D
  change K (relative T U y) (relative T U y) * L y y =
    K y y * L (relative T U y) (relative T U y)
  rw [h, scale K hK, scale L hL]
  ring

open Transport

theorem centered_smul (K : Family G) (N p d : ℕ) (v : K.label d) (c : ℂ)
    (o : Lattice.Site (K.side N p)) (U : Wilson.Config G (K.side N p)) :
    centered K N p d (c • v) o U = c * centered K N p d v o U := by
  simp only [centered, (K.linearO N p d o).map_smul, Family.omega, Wilson.moment,
    Pi.smul_apply, smul_eq_mul, MeasureTheory.integral_const_mul]
  ring

def pair (K : Family G) (N q : ℕ) (v : K.label 4) (i j : Lattice.Site (K.side N q)) :=
  K.omega N q (fun U => centered K N q 4 v i U * centered K N q 4 v j U)

/-- Weights may include physical quadrature factors and any separated product test. -/
def smear (K : Family G) (N q : ℕ) (v : K.label 4)
    (test : Lattice.Site (K.side N q) → Lattice.Site (K.side N q) → ℂ) :=
  ∑ i, ∑ j, test i j * pair K N q v i j

private theorem smear_affine (K : Family G) (mk : K.Makes) {N q : ℕ} (hr : K.ref 4 ≤ N)
    (y z : K.label 4) (b a : ℂ) (hz : z = b • (K.labels.level 4).e0 + a • y) :
    ∀ test, smear K N q z test = a^2 * smear K N q y test := by
  let F := K.labels.level 4
  have null : F.core F.e0 = 0 := by
    funext i
    by_cases hi : i = 0 <;> simp [Frame.core, Frame.e0, hi]
  have split : F.core z = a • F.core y := by
    rw [hz, map_add, map_smul, map_smul, null, smul_zero, zero_add]
  have scaleAt (i : Lattice.Site (K.side N q)) (U : Wilson.Config G (K.side N q)) :
      centered K N q 4 z i U = a * centered K N q 4 y i U := by
    rw [congrFun (centered_core K mk hr z i) U]
    change centered K N q 4 (F.core z) i U = _
    rw [split]
    exact (centered_smul K N q 4 (F.core y) a i U).trans
      (congrArg (fun w : ℂ => a * w) (congrFun (centered_core K mk hr y i) U).symm)
  have one (i j : Lattice.Site (K.side N q)) :
      pair K N q z i j = a^2 * pair K N q y i j := by
    unfold pair Family.omega Wilson.moment
    rw [← MeasureTheory.integral_const_mul]
    apply MeasureTheory.integral_congr_ae
    refine Filter.Eventually.of_forall fun U => ?_
    exact (congrArg₂ (· * ·) (scaleAt i U) (scaleAt j U)).trans (by ring)
  intro test
  simp only [smear, one, Finset.mul_sum]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring

theorem smear_scale (R : PhysicalNext.Repeat.Legato.Run G) (simple : G.Simple)
    {N p q : ℕ} (hr : R.t 4 ≤ N) :
    let F := (Labels.frames G).level 4
    let y := F.coords (Trace.square4 G)
    let z := (R.stories 4 N q).terminal ((R.stories 4 N p).terminal.symm y)
    ∃ a : ℝ, a ≠ 0 ∧ ∀ test, smear R.family N q z test =
      (a:ℂ)^2 * smear R.family N q y test := by
  intro F y z
  obtain ⟨b,a,hn,h⟩ := run_scalar R simple (p:=p) (q:=q) hr
  exact ⟨a,hn,smear_affine R.family R.makes hr y z (b:ℂ) (a:ℂ) h⟩

theorem smear_shape (R : PhysicalNext.Repeat.Legato.Run G) (simple : G.Simple)
    {N p q : ℕ} (hr : R.t 4 ≤ N) (test ref : Lattice.Site (R.family.side N q) →
      Lattice.Site (R.family.side N q) → ℂ) :
    let y := ((Labels.frames G).level 4).coords (Trace.square4 G)
    let z := (R.stories 4 N q).terminal ((R.stories 4 N p).terminal.symm y)
    smear R.family N q z test * smear R.family N q y ref =
      smear R.family N q y test * smear R.family N q z ref := by
  intro y z
  obtain ⟨a,_,h⟩ := smear_scale R simple (p:=p) (q:=q) hr
  rw [h test, h ref]
  ring

/-- Uses only the common bare section, clock, lattice and Wilson law. -/
def bareSmear (K : Family G) (N q : ℕ) (y : K.label 4)
    (test : Lattice.Site (K.side N q) → Lattice.Site (K.side N q) → ℂ) :=
  let f := initial (K.localSection 4) K.path N q y
  ∑ i, ∑ j, test i j * K.omega N q (fun U =>
    (f i U - K.omega N q (f i)) * (f j U - K.omega N q (f j)))

/-- Only an explicit, period-independent scalar multiplies the fixed local polynomial. -/
theorem bare_placement (C : SectionData F) (H : History G) (N q : ℕ)
    (o : Lattice.Site (H.S.side N q)) (V : Wilson.Config G (H.S.side N q)) :
    let y := F.coords (Trace.square4 G)
    initial C H N q y o V =
      (((H.S.a N : ℂ)^4)⁻¹ * (((H.levels.clock.threshold N)⁻¹ ^ 2 : ℝ) : ℂ)) *
        C.places y o V := by
  intro y
  unfold initial
  rw [show F.scaled (H.levels.clock.threshold N)⁻¹ y =
    ((((H.levels.clock.threshold N)⁻¹ ^ 2 : ℝ) : ℂ)) • y from
      F.scaled_pure _ (4,2) Integration.WilsonMeasuredPublicEntranceActionPremium.grade]
  rw [Pi.smul_apply, SectionData.places, C.eval_linear.map_smul]
  simp only [Pi.smul_apply, smul_eq_mul, SectionData.places, mul_assoc]

theorem bare_eq (K : Family G) (N q : ℕ) (y : K.label 4) (test) :
    bareSmear K N q y test = smear K N q ((K.factory 4 N q).terminal y) test := by
  simp [bareSmear, smear, pair, centered, Family.O, TransferData.cylinder]

theorem bare_scale (R : PhysicalNext.Repeat.Legato.Run G) (simple : G.Simple)
    {N q : ℕ} (hr : R.t 4 ≤ N) :
    let y := ((Labels.frames G).level 4).coords (Trace.square4 G)
    ∃ a : ℝ, a ≠ 0 ∧ ∀ test, bareSmear R.family N q y test =
      (a:ℂ)^2 * smear R.family N q y test := by
  intro y
  obtain ⟨b,a,hn,h⟩ := forward_scalar simple (R.makes.calibrated 4 N q hr)
  refine ⟨a,hn,fun t => ?_⟩
  rw [bare_eq]
  exact smear_affine R.family R.makes hr y ((R.stories 4 N q).terminal y) (b:ℂ) (a:ℂ) h t

theorem bare_shape (R : PhysicalNext.Repeat.Legato.Run G) (simple : G.Simple)
    {N q : ℕ} (hr : R.t 4 ≤ N) (test ref : Lattice.Site (R.family.side N q) →
      Lattice.Site (R.family.side N q) → ℂ) :
    let y := ((Labels.frames G).level 4).coords (Trace.square4 G)
    bareSmear R.family N q y test * smear R.family N q y ref =
      smear R.family N q y test * bareSmear R.family N q y ref := by
  intro y
  obtain ⟨a,_,h⟩ := bare_scale R simple (q:=q) hr
  rw [h test,h ref]
  ring
end YM.R69b.Action
#print axioms YM.R69b.Action.fixes_unit
#print axioms YM.R69b.Action.scalar
#print axioms YM.R69b.Action.run_scalar
#print axioms YM.R69b.Action.shape
#print axioms YM.R69b.Action.centered_smul
#print axioms YM.R69b.Action.smear_scale
#print axioms YM.R69b.Action.smear_shape
#print axioms YM.R69b.Action.forward_scalar
#print axioms YM.R69b.Action.bare_eq
#print axioms YM.R69b.Action.bare_scale
#print axioms YM.R69b.Action.bare_shape
#print axioms YM.R69b.Action.bare_placement
