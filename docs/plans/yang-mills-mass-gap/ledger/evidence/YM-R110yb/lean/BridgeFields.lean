import BridgeGeom
import DetMean
import PairCover
/-!
# YM-R110yb, part 2: a sector of the group of copies as an integral over the fields of the detector

`C` is the group of the copies, `ι : C ≃ Fin K` numbers them.  In the sector `pat B` the copy `c` is the SU(2) theory on the box
`(n, n, n, n)` in the class `B c`.

* `Psi ι V`: the links of the copies, from the `K` fields of the detector; `sector_psi`: the integral over the sector; `bare_psi`: the weight;
* `mir σ`: the reflection `σ` of the directions 0 and 1 for the fields of the detector;
* **`mirror_read`**: for a function that reads only the first quarter, the reflection of the lattice in the sector `pat B` is the
  reflection of the fields in the sector `pat 0`.
-/
set_option autoImplicit false
set_option maxHeartbeats 800000
set_option synthInstance.maxHeartbeats 400000
set_option linter.unusedSectionVars false
noncomputable section
namespace YM.Bridge
open Lattice Wilson Cells MeasureTheory Set Filter Function Sectors
open YM.Sheets (Q cen LL dmap dmap_step dmap_neg dmE)
open YM.Flats (std)
open YM.Pairs (Lab pairGroup comp Phi Phi_mul Phi_one star2 om_one_left nus nu KK Conf k1 ones1 d1 c1_1 c3_1 cov cov_pat cov_comm cls pat)
open YMR110x (a0 Box Field plaq sign action links sd pt)
open YMR110x.Det (FK FI cw sl rfT rfS I4)
open scoped BigOperators

variable {C : Type} [AddCommGroup C] [Fintype C] [DecidableEq C] {n : Side} {K : ℕ}

/-- The sides of the box of one copy. -/
abbrev LS (n : Side) : Fin 4 → ℕ := sd n.val ![n.val, n.val, n.val]

/-! ### The sites -/

/-- A site of the lattice as a site of the box of the detector. -/
def site4 (x : Site n) : Box (LS n) := pt (x 0) (sl (x 1) (x 2, x 3))

def siteE : Site n ≃ Box (LS n) where
  toFun := site4
  invFun y := fun | 0 => y 0 | 1 => y 1 | 2 => y 2 | 3 => y 3
  left_inv x := by funext i; fin_cases i <;> rfl
  right_inv y := by funext i; fin_cases i <;> rfl

theorem site4_step (x : Site n) (i : Axis) : site4 (x + step i) = site4 x + YMR110x.e i := by
  funext k; fin_cases i <;> fin_cases k <;> rfl

/-- A site of the lattice as a site of the cover with one sheet. -/
def qE : Site n ≃ Box (LL n k1) where
  toFun x := fun i => dmE (x i, (0 : ZMod (k1 i)))
  invFun y := fun i => (dmE.symm (y i)).1
  left_inv x := by funext i; simp
  right_inv y := by
    funext i
    have h : ((dmE.symm (y i)).1, (0 : ZMod (k1 i))) = dmE.symm (y i) := Prod.ext rfl (ones1 i _ _)
    change dmE ((dmE.symm (y i)).1, (0 : ZMod (k1 i))) = y i
    rw [h, Equiv.apply_symm_apply]

theorem qE_neg (x : Site n) (i : Axis) : qE x i = -1 ↔ x i = -1 := by
  change dmap n.val (k1 i) (x i) 0 = -1 ↔ _
  rw [dmap_neg]
  exact and_iff_left (ones1 i _ _)

theorem qE_step (x : Site n) (i : Axis) : qE (x + step i) = qE x + YMR110x.e i := by
  funext j
  change dmap n.val (k1 j) ((x + step i : Site n) j) 0 = dmap n.val (k1 j) (x j) 0 + (YMR110x.e i : Box (LL n k1)) j
  by_cases hj : j = i
  · subst hj
    have e1 : (x + step j : Site n) j = x j + 1 := by simp
    have e2 : (YMR110x.e j : Box (LL n k1)) j = 1 := by simp [YMR110x.e]
    rw [e1, e2, ← dmap_step]
    exact congrArg (dmap n.val (k1 j) (x j + 1)) (ones1 j _ _)
  · have e1 : (x + step i : Site n) j = x j := by simp [step, Pi.single_eq_of_ne hj]
    have e2 : (YMR110x.e i : Box (LL n k1)) j = 0 := by simp [YMR110x.e, Pi.single_eq_of_ne hj]
    rw [e1, e2, add_zero]

theorem sign_site (b : Bool) (x : Site n) (i j : Axis) : sign b (qE x) i j = sign b (site4 x) i j := by
  unfold YMR110x.sign
  refine if_congr ?_ rfl rfl
  rw [qE_neg, qE_neg, qE_neg, qE_neg]
  exact Iff.rfl

/-! ### The fields -/

variable (ι : C ≃ Fin K)

/-- The links of all copies, from the `K` fields of the detector. -/
def Psi (V : FK K (LS n)) : Edge (Site n) → C → Q := fun e c => V (ι c) (site4 e.1, e.2)

/-- The same fields on the cover with one sheet. -/
def down (V : FK K (LS n)) : C → Field (LL n k1) := fun c y => V (ι c) (site4 (qE.symm y.1), y.2)

theorem pull_down (V : FK K (LS n)) : Pairs.pull n (d1 C) (down ι V) = Psi ι V := by
  funext e c
  change V (ι c) (site4 (qE.symm (qE e.1)), e.2) = V (ι c) (site4 e.1, e.2)
  rw [Equiv.symm_apply_apply]

theorem plaq_down (V : FK K (LS n)) (c : C) (x : Site n) (i j : Axis) :
    plaq (down ι V c) (qE x) i j = plaq (V (ι c)) (site4 x) i j := by
  have h : ∀ (z : Site n) (i : Axis), down ι V c (qE z, i) = V (ι c) (site4 z, i) := fun z i => by
    change V (ι c) (site4 (qE.symm (qE z)), i) = _
    rw [Equiv.symm_apply_apply]
  unfold YMR110x.plaq
  rw [← qE_step, ← qE_step, h, h, h, h, site4_step, site4_step]

theorem action_down (b : Bool) (V : FK K (LS n)) (c : C) : action b (down ι V c) = action b (V (ι c)) := by
  unfold YMR110x.action
  refine (Equiv.sum_comp (qE (n := n)) _).symm.trans (Eq.trans ?_ (Equiv.sum_comp (siteE (n := n)) _))
  refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  change (if i < j then 1 - sign b (qE x) i j * a0 (plaq (down ι V c) (qE x) i j) else 0) =
    if i < j then 1 - sign b (site4 x) i j * a0 (plaq (V (ι c)) (site4 x) i j) else 0
  rw [sign_site, plaq_down]

/-- **The weight of a field of the sector**: the Wilson weights of the copies, each in its class. -/
theorem bare_psi (β : ℝ) (B : C → ZMod 2) (V : FK K (LS n)) : bare β (Conf (std n (pat B)) (Psi ι V)) =
    ∏ k, Real.exp (-(β / Fintype.card C) * action (cls (B (ι.symm k))) (V k)) := by
  have h := Pairs.cover_energy (n := n) (B := B) (c1_1 (C := C)) c3_1 (down ι V)
  rw [cov_pat, pull_down] at h
  unfold bare
  rw [h, ← Real.exp_sum, ← Finset.mul_sum]
  congr 1
  have h1 : ∑ c, action (cls (B c)) (down ι V c) = ∑ k, action (cls (B (ι.symm k))) (V k) := by
    rw [← Equiv.sum_comp ι]
    exact Finset.sum_congr rfl fun c _ => by rw [action_down, Equiv.symm_apply_apply]
  rw [h1]; ring

theorem Psi_cont : Continuous (Psi (n := n) ι) :=
  continuous_pi fun e => continuous_pi fun c => (continuous_apply (site4 e.1, e.2)).comp (continuous_apply (ι c))

theorem Psi_inj : Function.Injective (Psi (n := n) ι) := by
  intro V W h
  funext k y
  obtain ⟨y, i⟩ := y
  have h1 := congrFun (congrFun h (siteE.symm y, i)) (ι.symm k)
  change V (ι (ι.symm k)) (siteE (siteE.symm y), i) = W (ι (ι.symm k)) (siteE (siteE.symm y), i) at h1
  rwa [Equiv.apply_symm_apply, Equiv.apply_symm_apply] at h1

theorem Psi_emb : MeasurableEmbedding (Psi (n := n) ι) := ((Psi_cont ι).isClosedEmbedding (Psi_inj ι)).measurableEmbedding

/-- The product of the Haar measures. -/
theorem Psi_measure : MeasurePreserving (Psi (n := n) ι) (Measure.pi fun _ : Fin K => links (LS n)) (nus C n) := by
  refine ⟨(Psi_cont ι).measurable, ?_⟩
  haveI hp : IsProbabilityMeasure ((Measure.pi fun _ : Fin K => links (LS n)).map (Psi ι)) :=
    Measure.isProbabilityMeasure_map (Psi_cont ι).measurable.aemeasurable
  haveI i1 : (links (LS n)).IsMulLeftInvariant := by unfold YMR110x.links; infer_instance
  haveI i0 : (Measure.pi fun _ : Fin K => links (LS n)).IsMulLeftInvariant :=
    Measure.pi.isMulLeftInvariant (fun _ : Fin K => links (LS n))
  haveI i2 : (nu C).IsMulLeftInvariant := by unfold nu; infer_instance
  haveI i3 : (nus C n).IsMulLeftInvariant := by unfold nus; infer_instance
  haveI hinv : ((Measure.pi fun _ : Fin K => links (LS n)).map (Psi ι)).IsMulLeftInvariant := by
    refine ⟨fun g => ?_⟩
    let g' : FK K (LS n) := fun k y => g (siteE.symm y.1, y.2) (ι.symm k)
    have h1 : (fun u => g * u) ∘ Psi ι = Psi ι ∘ fun V => g' * V := by
      funext V e c
      change g e c * V (ι c) (siteE e.1, e.2) = g (siteE.symm (siteE e.1), e.2) (ι.symm (ι c)) * V (ι c) (siteE e.1, e.2)
      rw [Equiv.symm_apply_apply, Equiv.symm_apply_apply]
    rw [Measure.map_map (measurable_const_mul g) (Psi_cont ι).measurable, h1,
      ← Measure.map_map (Psi_cont ι).measurable (measurable_const_mul g'), map_mul_left_eq_self]
  have a1 := Measure.haarMeasure_unique ((Measure.pi fun _ : Fin K => links (LS n)).map (Psi ι)) ⊤
  have a2 := Measure.haarMeasure_unique (nus C n) ⊤
  rw [show ((⊤ : TopologicalSpace.PositiveCompacts (Edge (Site n) → C → Q)) : Set (Edge (Site n) → C → Q)) = univ from rfl,
    measure_univ, one_smul] at a1 a2
  rw [a1, ← a2]

theorem pat_comm (B : C → ZMod 2) (i j : Axis) : pat B i * pat B j = pat B j * pat B i := by
  rw [← cov_pat B]; exact cov_comm c1_1 i j

/-- **The integral over a sector**, in the fields of the detector. -/
theorem sector_psi (B : C → ZMod 2) {F : Config (pairGroup C) n → ℝ} (hF : Integrable F (prior (pairGroup C) n))
    (hg : ∀ t U, F (Lattice.gauge t U) = F U) : (∫ U in Good (comp C) n {pat B}, F U ∂prior (pairGroup C) n) =
      KK C n * ∫ V, F (Conf (std n (pat B)) (Psi ι V)) ∂Measure.pi fun _ : Fin K => links (LS n) := by
  rw [Pairs.sector_formula hF hg (pat_comm B)]
  congr 1
  exact ((Psi_measure ι).integral_comp (Psi_emb ι) fun u => F (Conf (std n (pat B)) u)).symm

/-! ### The reflections -/

/-- The reflection `σ` of the directions 0 and 1 for a field of the detector. -/
def mir (σ : Bool × Bool) (U : Field (LS n)) : Field (LS n) :=
  (if σ.2 then rfS else id) ((if σ.1 then rfT else id) U)

/-- A coordinate, reflected or not. -/
def sgn (s : Bool) (a : Per n) : Per n := if s then -a else a

theorem mir_0 (σ : Bool × Bool) (U : Field (LS n)) (a b : Per n) (c : Per n × Per n) : mir σ U (pt a (sl b c), 0) =
    if σ.1 then (U (pt (-a - 1) (sl (sgn σ.2 b) c), 0))⁻¹ else U (pt a (sl (sgn σ.2 b) c), 0) := by
  rcases σ with ⟨s, t⟩; cases s <;> cases t <;> rfl

theorem mir_1 (σ : Bool × Bool) (U : Field (LS n)) (a b : Per n) (c : Per n × Per n) : mir σ U (pt a (sl b c), 1) =
    if σ.2 then (U (pt (sgn σ.1 a) (sl (-b - 1) c), 1))⁻¹ else U (pt (sgn σ.1 a) (sl b c), 1) := by
  rcases σ with ⟨s, t⟩; cases s <;> cases t <;> rfl

theorem mir_2 (σ : Bool × Bool) (U : Field (LS n)) (a b : Per n) (c : Per n × Per n) : mir σ U (pt a (sl b c), 2) =
    U (pt (sgn σ.1 a) (sl (sgn σ.2 b) c), 2) := by
  rcases σ with ⟨s, t⟩; cases s <;> cases t <;> rfl

theorem mir_3 (σ : Bool × Bool) (U : Field (LS n)) (a b : Per n) (c : Per n × Per n) : mir σ U (pt a (sl b c), 3) =
    U (pt (sgn σ.1 a) (sl (sgn σ.2 b) c), 3) := by
  rcases σ with ⟨s, t⟩; cases s <;> cases t <;> rfl

/-- The reflected site. -/
theorem refl_at (σ : Bool × Bool) (x : Site n) (i : Axis) :
    affine (rf σ) (0 : Site n) x i = if (rf σ).flip i then -x i else x i := by
  change (rf σ).act x i + (0 : Per n) = _
  rw [add_zero, rf_act]

theorem refl_site (σ : Bool × Bool) (x : Site n) :
    site4 (affine (rf σ) (0 : Site n) x) = pt (sgn σ.1 (x 0)) (sl (sgn σ.2 (x 1)) (x 2, x 3)) := by
  unfold site4
  rw [refl_at, refl_at, refl_at, refl_at]
  rfl

/-- A link of the reflected field. -/
theorem pull_link {G : Gauge} (σ : Bool × Bool) (U : Config G n) (x : Site n) (i : Axis) : Lattice.pull (rf σ) 0 U (x, i) =
    if (rf σ).flip i then (U (affine (rf σ) 0 x - step i, i))⁻¹ else U (affine (rf σ) 0 x, i) := by
  have h : ∀ s : Bool, (Step.mk i (false.xor s)).read U (affine (rf σ) 0 x) =
      if s then (U (affine (rf σ) 0 x - step i, i))⁻¹ else U (affine (rf σ) 0 x, i) := by
    intro s; cases s <;> rfl
  exact h _

theorem Phi_inv1 (u : C → Q) : (Phi u 1)⁻¹ = Phi (fun c => (u c)⁻¹) 1 := by
  rw [inv_eq_iff_mul_eq_one, Phi_mul, one_mul]
  have h : star2 (1 : Lab C) 1 u (fun c => (u c)⁻¹) = fun _ => 1 := by
    funext c
    unfold Pairs.star2
    rw [om_one_left, Sheets.cen_zero, one_mul, Pairs.one_s, sub_zero, mul_inv_cancel]
  rw [h, Phi_one]

theorem conf_one (h : Axis → Lab C) (u : Edge (Site n) → C → Q) {x : Site n} {i : Axis} (hx : x i ≠ -1) :
    Conf (std n h) u (x, i) = Phi (u (x, i)) 1 := by
  change Phi (u (x, i)) (if x i = -1 then h i else 1) = _
  rw [if_neg hx]

/-- The coordinates of the sites of the first quarter. -/
theorem quarter_ne {x : Site n} (hx : x ∈ win n 1 (false, false)) : x 0 ≠ 0 ∧ x 0 ≠ -1 ∧ x 1 ≠ 0 ∧ x 1 ≠ -1 := by
  obtain ⟨⟨a, b⟩, c, d⟩ := hx
  dsimp only at a b c d
  rw [sgB_false, one_mul] at a b c d
  have hn : (0:ℤ) < n.val := by exact_mod_cast n.pos
  have key : ∀ i, ((1:ℕ):ℤ) ≤ lift x i → 2 * lift x i + 2 * ((1:ℕ):ℤ) ≤ n.val → x i ≠ 0 ∧ x i ≠ -1 := by
    intro i h1 h2
    push_cast at h1 h2
    constructor
    · intro h0
      have := lift_of (x := x) (i := i) (z := 0) (by rw [h0]; simp) (by omega) (by omega)
      omega
    · intro h0
      have := lift_of (x := x) (i := i) (z := -1) (by rw [h0]; simp) (by omega) (by omega)
      omega
  exact ⟨(key 0 a b).1, (key 0 a b).2, (key 1 c d).1, (key 1 c d).2⟩

/-- **The reflection of a field of the sector `pat B`, on the links of the first quarter.** -/
theorem conf_mir (σ : Bool × Bool) (B : C → ZMod 2) (V : FK K (LS n)) {x : Site n} {i : Axis} (h1 : x ∈ win n 1 (false, false))
    (h2 : x + step i ∈ win n 1 (false, false)) : Lattice.pull (rf σ) 0 (Conf (std n (pat B)) (Psi ι V)) (x, i) =
      Conf (std n (pat 0)) (Psi ι (cw (mir σ) V)) (x, i) := by
  obtain ⟨a1, a2, b1, b2⟩ := quarter_ne h1
  have nn : ∀ {t : Per n}, t ≠ 0 → -t - 1 ≠ -1 := fun {t} ht h => ht (by
    have : -t = 0 := by linear_combination h
    exact neg_eq_zero.1 this)
  have nm : ∀ {t : Per n}, t + 1 ≠ 0 → t ≠ -1 := fun {t} ht h => ht (by rw [h]; ring)
  rw [pull_link]
  match i with
  | 0 =>
    have e1 : (rf σ).flip 0 = σ.1 := rfl
    rw [conf_one _ _ (show (x, (0:Axis)).1 0 ≠ -1 from a2), e1]
    have e2 : Psi ι (cw (mir σ) V) (x, 0) = fun c => if σ.1 then (V (ι c) (pt (-x 0 - 1) (sl (sgn σ.2 (x 1)) (x 2, x 3)), 0))⁻¹ else
        V (ι c) (pt (x 0) (sl (sgn σ.2 (x 1)) (x 2, x 3)), 0) := funext fun c => mir_0 σ (V (ι c)) (x 0) (x 1) (x 2, x 3)
    rw [e2]
    cases hs : σ.1
    · rw [if_neg Bool.false_ne_true, conf_one]
      · refine congrArg (fun u => Phi u 1) (funext fun c => ?_)
        change V (ι c) (site4 (affine (rf σ) (0 : Site n) x), 0) = _
        rw [refl_site, hs]; rfl
      · rw [refl_at, e1, hs]; exact a2
    · rw [if_pos rfl, conf_one, Phi_inv1]
      · refine congrArg (fun u => Phi u 1) (funext fun c => ?_)
        change (V (ι c) (site4 (affine (rf σ) (0 : Site n) x - step 0), 0))⁻¹ = (V (ι c) _)⁻¹
        have e3 : site4 (affine (rf σ) (0 : Site n) x - step 0) = pt (-x 0 - 1) (sl (sgn σ.2 (x 1)) (x 2, x 3)) := by
          have e4 : ∀ j, (affine (rf σ) (0 : Site n) x - step 0 : Site n) j = (if (rf σ).flip j then -x j else x j) - if j = 0 then 1 else 0 :=
            fun j => by rw [Pi.sub_apply, refl_at, step_apply]
          have d0 : (affine (rf σ) (0 : Site n) x - step 0 : Site n) 0 = -x 0 - 1 := by rw [e4, e1, hs, if_pos rfl, if_pos rfl]
          have d1 : (affine (rf σ) (0 : Site n) x - step 0 : Site n) 1 = sgn σ.2 (x 1) := by
            rw [e4, if_neg (show ¬(1 : Axis) = 0 by decide), sub_zero]; rfl
          have d2 : (affine (rf σ) (0 : Site n) x - step 0 : Site n) 2 = x 2 := by
            rw [e4, if_neg (show ¬(2 : Axis) = 0 by decide), sub_zero]; rfl
          have d3 : (affine (rf σ) (0 : Site n) x - step 0 : Site n) 3 = x 3 := by
            rw [e4, if_neg (show ¬(3 : Axis) = 0 by decide), sub_zero]; rfl
          unfold site4
          rw [d0, d1, d2, d3]
        rw [e3]
      · rw [Pi.sub_apply, refl_at, step_apply, e1, hs, if_pos rfl, if_pos rfl]; exact nn a1
  | 1 =>
    have e1 : (rf σ).flip 1 = σ.2 := rfl
    rw [conf_one _ _ (show (x, (1:Axis)).1 1 ≠ -1 from b2), e1]
    have e2 : Psi ι (cw (mir σ) V) (x, 1) = fun c => if σ.2 then (V (ι c) (pt (sgn σ.1 (x 0)) (sl (-x 1 - 1) (x 2, x 3)), 1))⁻¹ else
        V (ι c) (pt (sgn σ.1 (x 0)) (sl (x 1) (x 2, x 3)), 1) := funext fun c => mir_1 σ (V (ι c)) (x 0) (x 1) (x 2, x 3)
    rw [e2]
    cases hs : σ.2
    · rw [if_neg Bool.false_ne_true, conf_one]
      · refine congrArg (fun u => Phi u 1) (funext fun c => ?_)
        change V (ι c) (site4 (affine (rf σ) (0 : Site n) x), 1) = _
        rw [refl_site, hs]; rfl
      · rw [refl_at, e1, hs]; exact b2
    · rw [if_pos rfl, conf_one, Phi_inv1]
      · refine congrArg (fun u => Phi u 1) (funext fun c => ?_)
        change (V (ι c) (site4 (affine (rf σ) (0 : Site n) x - step 1), 1))⁻¹ = (V (ι c) _)⁻¹
        have e3 : site4 (affine (rf σ) (0 : Site n) x - step 1) = pt (sgn σ.1 (x 0)) (sl (-x 1 - 1) (x 2, x 3)) := by
          have e4 : ∀ j, (affine (rf σ) (0 : Site n) x - step 1 : Site n) j = (if (rf σ).flip j then -x j else x j) - if j = 1 then 1 else 0 :=
            fun j => by rw [Pi.sub_apply, refl_at, step_apply]
          have d0 : (affine (rf σ) (0 : Site n) x - step 1 : Site n) 0 = sgn σ.1 (x 0) := by
            rw [e4, if_neg (show ¬(0 : Axis) = 1 by decide), sub_zero]; rfl
          have d1 : (affine (rf σ) (0 : Site n) x - step 1 : Site n) 1 = -x 1 - 1 := by rw [e4, e1, hs, if_pos rfl, if_pos rfl]
          have d2 : (affine (rf σ) (0 : Site n) x - step 1 : Site n) 2 = x 2 := by
            rw [e4, if_neg (show ¬(2 : Axis) = 1 by decide), sub_zero]; rfl
          have d3 : (affine (rf σ) (0 : Site n) x - step 1 : Site n) 3 = x 3 := by
            rw [e4, if_neg (show ¬(3 : Axis) = 1 by decide), sub_zero]; rfl
          unfold site4
          rw [d0, d1, d2, d3]
        rw [e3]
      · rw [Pi.sub_apply, refl_at, step_apply, e1, hs, if_pos rfl, if_pos rfl]; exact nn b1
  | 2 =>
    have e1 : (rf σ).flip 2 = false := rfl
    rw [e1, if_neg Bool.false_ne_true]
    have e2 : affine (rf σ) (0 : Site n) x 2 = x 2 := by rw [refl_at, e1, if_neg Bool.false_ne_true]
    change Phi (Psi ι V (affine (rf σ) 0 x, 2)) (if affine (rf σ) (0 : Site n) x 2 = -1 then pat B 2 else 1) =
      Phi (Psi ι (cw (mir σ) V) (x, 2)) (if x 2 = -1 then pat 0 2 else 1)
    rw [e2]
    have e3 : Psi ι V (affine (rf σ) 0 x, 2) = Psi ι (cw (mir σ) V) (x, 2) := funext fun c => by
      change V (ι c) (site4 (affine (rf σ) (0 : Site n) x), 2) = mir σ (V (ι c)) (pt (x 0) (sl (x 1) (x 2, x 3)), 2)
      rw [refl_site, mir_2]
    rw [e3]; rfl
  | 3 =>
    have e1 : (rf σ).flip 3 = false := rfl
    rw [e1, if_neg Bool.false_ne_true]
    have e2 : affine (rf σ) (0 : Site n) x 3 = x 3 := by rw [refl_at, e1, if_neg Bool.false_ne_true]
    change Phi (Psi ι V (affine (rf σ) 0 x, 3)) (if affine (rf σ) (0 : Site n) x 3 = -1 then pat B 3 else 1) =
      Phi (Psi ι (cw (mir σ) V) (x, 3)) (if x 3 = -1 then pat 0 3 else 1)
    rw [e2]
    have e3 : Psi ι V (affine (rf σ) 0 x, 3) = Psi ι (cw (mir σ) V) (x, 3) := funext fun c => by
      change V (ι c) (site4 (affine (rf σ) (0 : Site n) x), 3) = mir σ (V (ι c)) (pt (x 0) (sl (x 1) (x 2, x 3)), 3)
      rw [refl_site, mir_3]
    rw [e3]; rfl

/-- **Reflections of the lattice and of the fields**, for a function that reads only the first quarter. -/
theorem mirror_read {F : Config (pairGroup C) n → ℂ} (hF : LocalOn (win n 1 (false, false)) F) (σ : Bool × Bool) (B : C → ZMod 2)
    (V : FK K (LS n)) : F (Lattice.pull (rf σ) 0 (Conf (std n (pat B)) (Psi ι V))) = F (Conf (std n (pat 0)) (Psi ι (cw (mir σ) V))) :=
  hF _ _ fun _ h1 h2 => conf_mir ι σ B V h1 h2
end YM.Bridge
#print axioms YM.Bridge.sector_psi
#print axioms YM.Bridge.bare_psi
#print axioms YM.Bridge.mirror_read
