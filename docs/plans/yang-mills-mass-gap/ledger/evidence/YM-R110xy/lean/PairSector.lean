import PairGroup
import FlatFields
import YM.Wilson.Symmetry
/-!
# YM-R110xy: the sectors of the group `pairGroup C`

`K = |C|` is the number of copies of SU(2).

* `haar_comp`: Haar measure of the group on one component is, up to a factor, the product of the Haar measures of the copies;
* `sector_formula`: for commuting holonomies `h` (fixed at the origin) and every gauge invariant `F` the integral over the sector
  is `KK C n` times the integral of `F` over the fields of copies in the standard field of components; `KK C n > 0` does not
  depend on `h`.  The group of components is not commutative, and no conjugacy classes are needed;
-/
set_option autoImplicit false
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Pairs
open MeasureTheory Set Lattice Wilson Sectors
open YM.Sheets (Q cen)
open YM.Flats (std good_of_gauge gauge_of_good gauge_unique)
open YMR110x (haar)
open scoped BigOperators ENNReal

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C]

/-! ### Haar measure -/

variable (C) in
/-- Haar measure of `SU(2)^C`. -/
def nu : Measure (C → Q) := Measure.pi fun _ => haar
instance : IsProbabilityMeasure (nu C) := by unfold nu; infer_instance

theorem nu_star (v : C → Q) (y x : Lab C) : MeasurePreserving (fun u : C → Q => star2 y x v u) (nu C) (nu C) := by
  have h1 : MeasurePreserving (fun u : C → Q => fun c => u (c - y.s)) (nu C) (nu C) := by
    unfold nu
    let e : C ≃ C := Equiv.subRight y.s
    have hm := measurePreserving_piCongrLeft (fun _ : C => haar) e.symm
    convert hm using 1
    funext u k
    change u (e k) = _
    simp [MeasurableEquiv.piCongrLeft, Equiv.piCongrLeft_apply]
  have h2 : MeasurePreserving (fun u : C → Q => fun c => cen (om y x c) * v c * u c) (nu C) (nu C) :=
    measurePreserving_pi (fun _ => haar) (fun _ => haar) (f := fun c u => cen (om y x c) * v c * u)
      fun c => measurePreserving_mul_left haar _
  exact h2.comp h1

theorem Phi_meas (x : Lab C) : Measurable fun u => Phi u x := (Phi_cont x).measurable

/-- The set of the elements with the component `x`. -/
def fib (x : Lab C) : Set (pairGroup C).El := {g | comp C g = x}

theorem Phi_mem (u : C → Q) (x y : Lab C) : Phi u x ∈ fib y ↔ x = y := by
  change comp C (Phi u x) = _ ↔ _
  rw [comp_Phi]

theorem fib_meas (x : Lab C) : MeasurableSet (fib x) := by
  have h : fib x = range fun u => Phi u x := by
    ext g
    obtain ⟨y, u, rfl⟩ := Phi_surj g
    rw [Phi_mem]
    constructor
    · rintro rfl; exact ⟨u, rfl⟩
    · rintro ⟨v, hv⟩; exact ((Phi_inj hv).1).symm
  rw [h]
  exact (isCompact_range (Phi_cont x)).isClosed.measurableSet

variable (C) in
/-- The number of components. -/
def cL : ℝ≥0∞ := (Fintype.card (Lab C) : ℝ≥0∞)
theorem cL_ne : cL C ≠ 0 := Nat.cast_ne_zero.2 Fintype.card_ne_zero
theorem cL_top : cL C ≠ ⊤ := ENNReal.natCast_ne_top _

theorem haar_comp (x : Lab C) : (pairGroup C).probHaar.restrict (fib x) = (cL C)⁻¹ • (nu C).map (fun u => Phi u x) := by
  set lam : Measure (pairGroup C).El := ∑ z : Lab C, (nu C).map (fun u => Phi u z) with hlam
  have happ : ∀ s, MeasurableSet s → lam s = ∑ z : Lab C, nu C ((fun u => Phi u z) ⁻¹' s) := by
    intro s hs
    rw [hlam, Measure.finsetSum_apply]
    exact Finset.sum_congr rfl fun z _ => Measure.map_apply (Phi_meas z) hs
  have hinv : lam.IsMulLeftInvariant := by
    refine ⟨fun g => Measure.ext fun s hs => ?_⟩
    obtain ⟨y, v, rfl⟩ := Phi_surj g
    rw [Measure.map_apply (measurable_const_mul _) hs, happ _ (measurable_const_mul _ hs), happ _ hs]
    refine Eq.trans ?_ (Equiv.sum_comp (Equiv.mulLeft y) fun z => nu C ((fun u => Phi u z) ⁻¹' s))
    refine Finset.sum_congr rfl fun z _ => ?_
    have h1 := (nu_star v y z).measure_preimage ((Phi_meas (y * z)) hs).nullMeasurableSet
    rw [Equiv.coe_mulLeft, ← h1]
    congr 1
    ext u
    simp only [mem_preimage, Phi_mul]
  have hfin : IsFiniteMeasure lam := by rw [hlam]; infer_instance
  have htot : lam univ = cL C := by
    rw [happ _ MeasurableSet.univ]
    simp [cL]
  have hu := Measure.haarMeasure_unique lam (pairGroup C).allElements
  have h1 : lam = cL C • (pairGroup C).probHaar := by
    rw [show (((pairGroup C).allElements : TopologicalSpace.PositiveCompacts (pairGroup C).El) : Set (pairGroup C).El) = univ
      from rfl, htot] at hu
    exact hu
  have h2 : (pairGroup C).probHaar = (cL C)⁻¹ • lam := by
    rw [h1, smul_smul, ENNReal.inv_mul_cancel cL_ne cL_top, one_smul]
  have h3 : lam.restrict (fib x) = (nu C).map (fun u => Phi u x) := by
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
def Conf (x : Links (Per n) (Lab C)) (u : Edge (Site n) → C → Q) : Config (pairGroup C) n := fun e => Phi (u e) (x e)

/-- The configurations with the field `x` of components. -/
def Fib (x : Links (Per n) (Lab C)) : Set (Config (pairGroup C) n) := {U | ∀ e, U e ∈ fib (x e)}

theorem Fib_eq (x : Links (Per n) (Lab C)) : Fib x = univ.pi fun e => fib (x e) := by ext U; simp [Fib]

theorem Fib_meas (x : Links (Per n) (Lab C)) : MeasurableSet (Fib x) := by
  rw [Fib_eq]; exact MeasurableSet.univ_pi fun e => fib_meas _

variable (C n) in
/-- The product of the Haar measures of all copies on all links. -/
def nus : Measure (Edge (Site n) → C → Q) := Measure.pi fun _ => nu C
instance : IsProbabilityMeasure (nus C n) := by unfold nus; infer_instance

theorem Conf_cont (x : Links (Per n) (Lab C)) : Continuous (Conf x) :=
  continuous_pi fun e => (Phi_cont (x e)).comp (continuous_apply e)

theorem Conf_inj (x : Links (Per n) (Lab C)) : Function.Injective (Conf x) := fun _ _ h =>
  funext fun e => (Phi_inj (congrFun h e)).2

theorem Conf_emb (x : Links (Per n) (Lab C)) : MeasurableEmbedding (Conf x) :=
  ((Conf_cont x).isClosedEmbedding (Conf_inj x)).measurableEmbedding

variable (C n) in
def k0 : ℝ≥0∞ := (cL C)⁻¹ ^ Fintype.card (Edge (Site n))

theorem prior_comp (x : Links (Per n) (Lab C)) : (prior (pairGroup C) n).restrict (Fib x) = k0 C n • (nus C n).map (Conf x) := by
  have h1 : (prior (pairGroup C) n).restrict (Fib x) = Measure.pi fun e => (cL C)⁻¹ • (nu C).map (fun u => Phi u (x e)) := by
    rw [Fib_eq, prior, Measure.restrict_pi_pi]
    congr 1
    funext e
    exact haar_comp (x e)
  haveI : ∀ e, SigmaFinite ((cL C)⁻¹ • (nu C).map (fun u => Phi u (x e))) := fun e => by
    rw [← haar_comp (x e)]; infer_instance
  haveI : ∀ e, IsProbabilityMeasure ((nu C).map (fun u => Phi u (x e))) := fun e =>
    Measure.isProbabilityMeasure_map (Phi_meas (x e)).aemeasurable
  rw [h1]
  refine Measure.pi_eq fun s hs => ?_
  have h2 : (nus C n).map (Conf x) = Measure.pi fun e => (nu C).map (fun u => Phi u (x e)) := by
    unfold nus
    exact Measure.pi_map_pi (f := fun e u => Phi u (x e)) fun e => (Phi_meas (x e)).aemeasurable
  rw [Measure.smul_apply, h2, Measure.pi_pi]
  simp only [Measure.smul_apply, smul_eq_mul, Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, k0]

theorem k0_pos : 0 < (k0 C n).toReal :=
  ENNReal.toReal_pos (pow_ne_zero _ (ENNReal.inv_ne_zero.2 cL_top)) (ENNReal.pow_ne_top (ENNReal.inv_ne_top.2 cL_ne))

theorem fib_integral (x : Links (Per n) (Lab C)) (F : Config (pairGroup C) n → ℝ) :
    (∫ U in Fib x, F U ∂prior (pairGroup C) n) = (k0 C n).toReal * ∫ u, F (Conf x u) ∂nus C n := by
  rw [prior_comp, integral_smul_measure, (Conf_emb x).integral_map, smul_eq_mul]

/-! ### The integral over a sector -/

theorem Fib_disjoint {x y : Links (Per n) (Lab C)} (h : x ≠ y) : Disjoint (Fib x) (Fib y) := by
  rw [Set.disjoint_left]
  intro U h1 h2
  exact h (funext fun e => (h1 e).symm.trans (h2 e))

theorem gauge_fib (F : Config (pairGroup C) n → ℝ) (hg : ∀ t, t 0 = 1 → ∀ U, F (Lattice.gauge t U) = F U)
    (x : Links (Per n) (Lab C)) (g : Site n → Lab C) (g0 : g 0 = 1) :
    (∫ U in Fib (Lattice.gauge g x), F U ∂prior (pairGroup C) n) = ∫ U in Fib x, F U ∂prior (pairGroup C) n := by
  let t : Site n → (pairGroup C).El := fun z => Phi (fun _ => 1) (g z)
  have hc : Continuous (Lattice.gauge t : Config (pairGroup C) n → Config (pairGroup C) n) :=
    continuous_pi fun e => by unfold Lattice.gauge; fun_prop
  have hi : Function.Injective (Lattice.gauge t : Config (pairGroup C) n → Config (pairGroup C) n) := by
    intro U V h
    funext e
    have h1 := congrFun h e
    exact mul_left_cancel (mul_right_cancel h1)
  have he := (hc.isClosedEmbedding hi).measurableEmbedding
  have hp : (Lattice.gauge t : Config (pairGroup C) n → Config (pairGroup C) n) ⁻¹' (Fib (Lattice.gauge g x)) = Fib x := by
    ext U
    change (∀ e, comp C (t e.1 * U e * (t (e.1 + step e.2))⁻¹) = g e.1 * x e * (g (e.1 + step e.2))⁻¹) ↔
      ∀ e, comp C (U e) = x e
    refine forall_congr' fun e => ?_
    rw [map_mul, map_mul, map_inv, comp_Phi, comp_Phi]
    exact ⟨fun h1 => mul_left_cancel (mul_right_cancel h1), fun h1 => by rw [h1]⟩
  have h1 := (prior_gauge t).setIntegral_preimage_emb he F (Fib (Lattice.gauge g x))
  rw [hp] at h1
  rw [← h1]
  have t0 : t 0 = 1 := by change Phi (fun _ => 1) (g 0) = 1; rw [g0]; exact Phi_one
  exact integral_congr_ae (Filter.Eventually.of_forall fun U => hg t t0 U)

open scoped Classical in
variable (C n) in
/-- The gauge transformations with values in the components that are 1 at the origin. -/
def Gs : Finset (Site n → Lab C) := Finset.univ.filter fun g => g 0 = 1

variable (C n) in
/-- The constant of the sector formula. -/
def KK : ℝ := (Gs C n).card * (k0 C n).toReal

theorem KK_pos : 0 < KK C n := by
  refine mul_pos ?_ k0_pos
  have h : (fun _ => 1 : Site n → Lab C) ∈ Gs C n := by simp [Gs]
  exact_mod_cast Finset.card_pos.2 ⟨_, h⟩

theorem good_eq {h : Axis → Lab C} (hc : ∀ i j, h i * h j = h j * h i) :
    Good (comp C) n {h} = ⋃ g ∈ Gs C n, Fib (Lattice.gauge g (std n h)) := by
  ext U
  simp only [Gs, mem_iUnion, Finset.mem_filter, Finset.mem_univ, true_and, exists_prop]
  constructor
  · rintro ⟨h1, h2⟩
    exact gauge_of_good (comp C) h1 fun i => congrFun (show Sectors.hol (comp C) U = h from h2) i
  · rintro ⟨g, g0, hU⟩
    obtain ⟨h1, h2⟩ := good_of_gauge (comp C) hc g0 hU
    exact ⟨h1, funext h2⟩

/-- **The weight of a sector in coordinates**, for functions that are invariant under the gauge transformations that are 1 at the
origin.  A function of the fields of one copy is of this kind; it need not be invariant under a translation of the copies at the
origin, which renames them. -/
theorem sector_formula₀ {F : Config (pairGroup C) n → ℝ} (hF : Integrable F (prior (pairGroup C) n))
    (hg : ∀ t, t 0 = 1 → ∀ U, F (Lattice.gauge t U) = F U) {h : Axis → Lab C} (hc : ∀ i j, h i * h j = h j * h i) :
    (∫ U in Good (comp C) n {h}, F U ∂prior (pairGroup C) n) = KK C n * ∫ u, F (Conf (std n h) u) ∂nus C n := by
  classical
  have hm : ∀ g ∈ Gs C n, MeasurableSet (Fib (Lattice.gauge g (std n h))) := fun g _ => Fib_meas _
  have hd : ((Gs C n : Finset _) : Set (Site n → Lab C)).PairwiseDisjoint fun g => Fib (Lattice.gauge g (std n h)) := by
    intro g hg1 g' hg2 hne
    refine Fib_disjoint fun h1 => hne ?_
    have e1 : g 0 = 1 := by simpa [Gs] using hg1
    have e2 : g' 0 = 1 := by simpa [Gs] using hg2
    exact gauge_unique e1 e2 h1
  rw [good_eq hc, integral_biUnion_finset _ hm hd fun g _ => hF.integrableOn]
  have h1 : ∀ g ∈ Gs C n, (∫ U in Fib (Lattice.gauge g (std n h)), F U ∂prior (pairGroup C) n) =
      (k0 C n).toReal * ∫ u, F (Conf (std n h) u) ∂nus C n := fun g hg1 => by
    rw [gauge_fib F hg _ g (by simpa [Gs] using hg1), fib_integral]
  rw [Finset.sum_congr rfl h1, Finset.sum_const, nsmul_eq_mul, KK]
  ring

/-- The same for gauge invariant functions. -/
theorem sector_formula {F : Config (pairGroup C) n → ℝ} (hF : Integrable F (prior (pairGroup C) n))
    (hg : ∀ t U, F (Lattice.gauge t U) = F U) {h : Axis → Lab C} (hc : ∀ i j, h i * h j = h j * h i) :
    (∫ U in Good (comp C) n {h}, F U ∂prior (pairGroup C) n) = KK C n * ∫ u, F (Conf (std n h) u) ∂nus C n :=
  sector_formula₀ hF (fun t _ U => hg t U) hc
end YM.Pairs
#print axioms YM.Pairs.haar_comp
#print axioms YM.Pairs.sector_formula₀
#print axioms YM.Pairs.sector_formula
