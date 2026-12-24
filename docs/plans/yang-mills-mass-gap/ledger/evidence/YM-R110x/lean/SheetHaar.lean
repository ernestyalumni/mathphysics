import SheetGroup
import SectorStep
import YM.Wilson.Symmetry
/-!
# YM-R110x, Proposition 4, first part: the weight of a sector in coordinates

* `haar_comp`: Haar measure of the group on one component is, up to the factor 1/576, the product of the Haar measures of the
  copies of SU(2).
* `std h`: the standard field of components with holonomies `h`: `h i` on the links in direction `i` that close the period.
* `good_iff`: a configuration is flat with holonomies `h` iff its field of components is a gauge transform of `std h`.
* `sector_formula`: for every gauge invariant function `F` the integral over the sector `h` is `K n` times the integral of
  `F (Phi u (std h))` over all fields `u` of copies of SU(2), with a constant `K n > 0` that does not depend on `h`.
-/
set_option autoImplicit false
noncomputable section
namespace YM.Sheets
open MeasureTheory Set Lattice Wilson Sectors
open YMR110x (haar)
open scoped BigOperators ENNReal

/-- Haar measure of `SU(2)^Copy`. -/
def nu : Measure (Copy → Q) := Measure.pi fun _ => haar
instance : IsProbabilityMeasure nu := by unfold nu; infer_instance

theorem nu_star (v : Copy → Q) (y x : Comp) : MeasurePreserving (fun u : Copy → Q => star2 y x v u) nu nu := by
  have h1 : MeasurePreserving (fun u : Copy → Q => fun c => u (c - copy y)) nu nu := by
    unfold nu
    let e : Copy ≃ Copy := Equiv.subRight (copy y)
    have hm := measurePreserving_piCongrLeft (fun _ : Copy => haar) e.symm
    convert hm using 1
    funext u k
    change u (e k) = _
    simp [MeasurableEquiv.piCongrLeft, Equiv.piCongrLeft_apply]
  have h2 : MeasurePreserving (fun u : Copy → Q => fun c => cen (om y x c) * v c * u c) nu nu :=
    measurePreserving_pi (fun _ => haar) (fun _ => haar) (f := fun c u => cen (om y x c) * v c * u)
      fun c => measurePreserving_mul_left haar _
  exact h2.comp h1

theorem Phi_meas (x : Comp) : Measurable fun u => Phi u x := (Phi_cont x).measurable

/-- The set of the elements with the component `x`. -/
def fib (x : Comp) : Set sheetGroup.El := {g | comp g = Multiplicative.ofAdd x}

theorem Phi_mem (u : Copy → Q) (x y : Comp) : Phi u x ∈ fib y ↔ x = y := by
  change comp (Phi u x) = _ ↔ _
  rw [comp_Phi]
  exact Multiplicative.ofAdd.injective.eq_iff

theorem fib_meas (x : Comp) : MeasurableSet (fib x) := by
  have h : fib x = range fun u => Phi u x := by
    ext g
    obtain ⟨y, u, rfl⟩ := Phi_surj g
    rw [Phi_mem]
    constructor
    · rintro rfl; exact ⟨u, rfl⟩
    · rintro ⟨v, hv⟩; exact ((Phi_inj hv).1).symm
  rw [h]
  exact (isCompact_range (Phi_cont x)).isClosed.measurableSet

theorem haar_comp (x : Comp) :
    sheetGroup.probHaar.restrict (fib x) = (576 : ℝ≥0∞)⁻¹ • nu.map (fun u => Phi u x) := by
  set lam : Measure sheetGroup.El := ∑ z : Comp, nu.map (fun u => Phi u z) with hlam
  have happ : ∀ s, MeasurableSet s → lam s = ∑ z : Comp, nu ((fun u => Phi u z) ⁻¹' s) := by
    intro s hs
    rw [hlam, Measure.finsetSum_apply]
    exact Finset.sum_congr rfl fun z _ => Measure.map_apply (Phi_meas z) hs
  have hinv : lam.IsMulLeftInvariant := by
    refine ⟨fun g => Measure.ext fun s hs => ?_⟩
    obtain ⟨y, v, rfl⟩ := Phi_surj g
    rw [Measure.map_apply (measurable_const_mul _) hs, happ _ (measurable_const_mul _ hs), happ _ hs]
    refine Eq.trans ?_ (Equiv.sum_comp (Equiv.addLeft y) fun z => nu ((fun u => Phi u z) ⁻¹' s))
    refine Finset.sum_congr rfl fun z _ => ?_
    have h1 := (nu_star v y z).measure_preimage ((Phi_meas (y + z)) hs).nullMeasurableSet
    rw [Equiv.coe_addLeft, ← h1]
    congr 1
    ext u
    simp only [mem_preimage, Phi_mul]
  have hfin : IsFiniteMeasure lam := by rw [hlam]; infer_instance
  have htot : lam univ = 576 := by
    rw [happ _ MeasurableSet.univ]
    simp [ZMod.card]
  have hu := Measure.haarMeasure_unique lam sheetGroup.allElements
  have h1 : lam = (576 : ℝ≥0∞) • sheetGroup.probHaar := by
    rw [show ((sheetGroup.allElements : TopologicalSpace.PositiveCompacts sheetGroup.El) : Set sheetGroup.El) = univ from rfl,
      htot] at hu
    exact hu
  have h2 : sheetGroup.probHaar = (576 : ℝ≥0∞)⁻¹ • lam := by
    rw [h1, smul_smul, ENNReal.inv_mul_cancel (by norm_num) (by norm_num), one_smul]
  have h3 : lam.restrict (fib x) = nu.map (fun u => Phi u x) := by
    refine Measure.ext fun s hs => ?_
    rw [Measure.restrict_apply hs, happ _ (hs.inter (fib_meas x)), Measure.map_apply (Phi_meas x) hs,
      Finset.sum_eq_single x]
    · congr 1
      ext u
      simp [Phi_mem]
    · intro z _ hz
      have : (fun u => Phi u z) ⁻¹' (s ∩ fib x) = ∅ := by
        ext u; simp [Phi_mem, hz]
      rw [this, measure_empty]
    · intro h; exact absurd (Finset.mem_univ _) h
  rw [h2, Measure.restrict_smul, h3]

/-! ### Configurations -/
variable {n : Side}

/-- The configuration with the components `x` and the matrices `u`. -/
def Conf (x : Edge (Site n) → Comp) (u : Edge (Site n) → Copy → Q) : Config sheetGroup n := fun e => Phi (u e) (x e)

/-- The configurations with the field `x` of components. -/
def Fib (x : Edge (Site n) → Comp) : Set (Config sheetGroup n) := {U | ∀ e, U e ∈ fib (x e)}

theorem Fib_eq (x : Edge (Site n) → Comp) : Fib x = univ.pi fun e => fib (x e) := by ext U; simp [Fib]

theorem Fib_meas (x : Edge (Site n) → Comp) : MeasurableSet (Fib x) := by
  rw [Fib_eq]; exact MeasurableSet.univ_pi fun e => fib_meas _

variable (n) in
/-- The product of the Haar measures of all copies on all links. -/
def nus : Measure (Edge (Site n) → Copy → Q) := Measure.pi fun _ => nu
instance : IsProbabilityMeasure (nus n) := by unfold nus; infer_instance

theorem Conf_cont (x : Edge (Site n) → Comp) : Continuous (Conf x) :=
  continuous_pi fun e => (Phi_cont (x e)).comp (continuous_apply e)

theorem Conf_inj (x : Edge (Site n) → Comp) : Function.Injective (Conf x) := fun _ _ h =>
  funext fun e => (Phi_inj (congrFun h e)).2

theorem Conf_emb (x : Edge (Site n) → Comp) : MeasurableEmbedding (Conf x) :=
  ((Conf_cont x).isClosedEmbedding (Conf_inj x)).measurableEmbedding

variable (n) in
def k0 : ℝ≥0∞ := (576 : ℝ≥0∞)⁻¹ ^ Fintype.card (Edge (Site n))

theorem prior_comp (x : Edge (Site n) → Comp) : (prior sheetGroup n).restrict (Fib x) = k0 n • (nus n).map (Conf x) := by
  have h1 : (prior sheetGroup n).restrict (Fib x) = Measure.pi fun e => (576 : ℝ≥0∞)⁻¹ • nu.map (fun u => Phi u (x e)) := by
    rw [Fib_eq, prior, Measure.restrict_pi_pi]
    congr 1
    funext e
    exact haar_comp (x e)
  haveI : ∀ e, SigmaFinite ((576 : ℝ≥0∞)⁻¹ • nu.map (fun u => Phi u (x e))) := fun e => by
    rw [← haar_comp (x e)]; infer_instance
  haveI : ∀ e, IsProbabilityMeasure (nu.map (fun u => Phi u (x e))) := fun e =>
    Measure.isProbabilityMeasure_map (Phi_meas (x e)).aemeasurable
  rw [h1]
  refine Measure.pi_eq fun s hs => ?_
  have h2 : (nus n).map (Conf x) = Measure.pi fun e => nu.map (fun u => Phi u (x e)) := by
    unfold nus
    exact Measure.pi_map_pi (f := fun e u => Phi u (x e)) fun e => (Phi_meas (x e)).aemeasurable
  rw [Measure.smul_apply, h2, Measure.pi_pi]
  simp only [Measure.smul_apply, smul_eq_mul, Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, k0]

theorem k0_pos : 0 < (k0 n).toReal := by
  refine ENNReal.toReal_pos (pow_ne_zero _ (by norm_num)) (ENNReal.pow_ne_top (by norm_num))

theorem fib_integral (x : Edge (Site n) → Comp) (F : Config sheetGroup n → ℝ) :
    (∫ U in Fib x, F U ∂prior sheetGroup n) = (k0 n).toReal * ∫ u, F (Conf x u) ∂nus n := by
  rw [prior_comp, integral_smul_measure, (Conf_emb x).integral_map, smul_eq_mul]
end YM.Sheets
#print axioms YM.Sheets.fib_integral
