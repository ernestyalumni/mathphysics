import WilsonSlabs
import Mathlib.MeasureTheory.Integral.Prod

set_option autoImplicit false
noncomputable section
namespace YM.Wilson.Slab
open MeasureTheory Lattice Filter
open scoped BigOperators
variable {G : Gauge} {n : Side}

def blockEnergy (a : Axis) (w : Finset (Per n)) (U : Config G n) : ℝ :=
  ∑ t ∈ w, sliceEnergy a t U

def uses (a : Axis) (w : Finset (Per n)) (e : Edge (Site n)) : Prop :=
  ∃ t ∈ w, needed a t e

theorem block_local (a : Axis) (w : Finset (Per n)) (U V : Config G n)
    (h : ∀ e, uses a w e → U e = V e) : blockEnergy a w U = blockEnergy a w V := by
  apply Finset.sum_congr rfl
  intro t ht
  exact slice_local a t U V fun e he => h e ⟨t,ht,he⟩

theorem two_block_bare (β : ℝ) (a : Axis) (w : Finset (Per n)) (U : Config G n) :
    bare β U = Real.exp (-β * blockEnergy a w U) * Real.exp (-β * blockEnergy a wᶜ U) := by
  classical
  rw [bare, ← Real.exp_add, ← mul_add, blockEnergy,blockEnergy,Finset.sum_add_sum_compl, sum_sliceEnergy]

abbrev Vars (G : Gauge) (I : Type*) := I → G.El
def linkHaar (G : Gauge) (I : Type*) [Fintype I] : Measure (Vars G I) :=
  Measure.pi (fun _ => G.probHaar)
instance linkHaar_probability (G : Gauge) (I : Type*) [Fintype I] : IsProbabilityMeasure (linkHaar G I) := by
  unfold linkHaar
  infer_instance

instance linkHaar_sFinite (G : Gauge) (I : Type*) [Fintype I] : SFinite (linkHaar G I) := by
  unfold linkHaar
  infer_instance

variable {I : Type*} [Fintype I] (shared : I → Prop) [DecidablePred shared]
    (left : {i // ¬shared i} → Prop) [DecidablePred left]
abbrev BVars := Vars G (Subtype shared)
abbrev Rest := {i // ¬shared i}
abbrev LVars := Vars G (Subtype left)
abbrev RVars := Vars G {i // ¬left i}

def readB (u : Vars G I) : BVars (G := G) shared := fun e => u e.val
def readL (u : Vars G I) : LVars (G := G) shared left := fun e => u e.val.val
def readR (u : Vars G I) : RVars (G := G) shared left := fun e => u e.val.val

/-- Integrating disjoint sets of links yields a product of conditional slab integrals
over the shared links, using the exact finite product of the group's Haar probabilities. -/
theorem glue_links
    (A : BVars (G := G) shared → LVars (G := G) shared left → ℂ)
    (B : BVars (G := G) shared → RVars (G := G) shared left → ℂ)
    (hf : Integrable (fun u : Vars G I =>
      A (readB shared u) (readL shared left u) * B (readB shared u) (readR shared left u)) (linkHaar G I)) :
    (∫ u, A (readB shared u) (readL shared left u) * B (readB shared u) (readR shared left u) ∂linkHaar G I) =
      ∫ s, (∫ l, A s l ∂linkHaar G _) * (∫ r, B s r ∂linkHaar G _) ∂linkHaar G _ := by
  let E := MeasurableEquiv.piEquivPiSubtypeProd (fun _ : I => G.El) shared
  let D := MeasurableEquiv.piEquivPiSubtypeProd (fun _ : Rest shared => G.El) left
  let H := fun z : BVars (G := G) shared × Vars G (Rest shared) =>
    A z.1 (D z.2).1 * B z.1 (D z.2).2
  have he := measurePreserving_piEquivPiSubtypeProd (fun _ : I => G.probHaar) shared
  have hd := measurePreserving_piEquivPiSubtypeProd (fun _ : Rest shared => G.probHaar) left
  have hint : Integrable H ((linkHaar G _).prod (linkHaar G _)) :=
    (he.integrable_comp_emb E.measurableEmbedding).mp hf
  calc
    _ = ∫ z, H z ∂(linkHaar G _).prod (linkHaar G _) := he.integral_comp E.measurableEmbedding H
    _ = ∫ s, ∫ r, H (s,r) ∂linkHaar G _ ∂linkHaar G _ := integral_prod H hint
    _ = _ := by
      apply integral_congr_ae
      filter_upwards with s
      let K := fun w : LVars (G := G) shared left × RVars (G := G) shared left => A s w.1 * B s w.2
      calc
        _ = ∫ w, K w ∂(linkHaar G _).prod (linkHaar G _) := hd.integral_comp D.measurableEmbedding K
        _ = _ := integral_prod_mul _ _

def assemble (s : BVars (G := G) shared) (l : LVars (G := G) shared left)
    (r : RVars (G := G) shared left) : Vars G I := fun e =>
  if h : shared e then s ⟨e,h⟩ else if k : left ⟨e,h⟩ then l ⟨⟨e,h⟩,k⟩ else r ⟨⟨e,h⟩,k⟩

def seam (a : Axis) (w : Finset (Per n)) (e : Edge (Site n)) :=
  uses a w e ∧ uses a wᶜ e

/-- A seam has spatial links only. This also holds on a periodic lattice of length one. -/
theorem seam_spatial (a : Axis) (w : Finset (Per n)) (e : Edge (Site n)) (h : seam a w e) :
    e.2 ≠ a := by
  classical
  intro ht
  obtain ⟨t,wt,ut⟩ := h.1
  obtain ⟨s,ws,us⟩ := h.2
  have eqt : e.1 a = t := ut.resolve_right (fun q => q.1 ht)
  have eqs : e.1 a = s := us.resolve_right (fun q => q.1 ht)
  exact (Finset.mem_compl.mp ws) (eqs ▸ eqt ▸ wt)

def supportedIn (a : Axis) (w : Finset (Per n)) (f : Config G n → ℂ) :=
  ∀ U V, (∀ e, uses a w e → U e = V e) → f U = f V

def weightedSource (β : ℝ) (a : Axis) (w : Finset (Per n)) (f : Config G n → ℂ) (U : Config G n) :=
  (Real.exp (-β * blockEnergy a w U) : ℂ) * f U

theorem weighted_supported (β : ℝ) (a : Axis) (w : Finset (Per n)) (f : Config G n → ℂ)
    (h : supportedIn a w f) : supportedIn a w (weightedSource β a w f) := by
  intro U V agree
  unfold weightedSource
  rw [block_local a w U V agree,h U V agree]

open scoped Classical in
def inside (a : Axis) (w : Finset (Per n)) (e : Rest (seam a w)) := uses a w e.val

open scoped Classical in
def conditionalLeft (a : Axis) (w : Finset (Per n)) (f : Config G n → ℂ)
    (s : BVars (G := G) (seam a w)) (l : LVars (G := G) (seam a w) (inside a w)) :=
  f (assemble (seam a w) (inside a w) s l (fun _ => 1))

open scoped Classical in
def conditionalRight (a : Axis) (w : Finset (Per n)) (f : Config G n → ℂ)
    (s : BVars (G := G) (seam a w)) (r : RVars (G := G) (seam a w) (inside a w)) :=
  f (assemble (seam a w) (inside a w) s (fun _ => 1) r)

open scoped Classical in
theorem left_identity (a : Axis) (w : Finset (Per n)) (f : Config G n → ℂ)
    (h : supportedIn a w f) (U : Config G n) :
    f U = conditionalLeft a w f (readB (seam a w) U) (readL (seam a w) (inside a w) U) := by
  apply h
  intro e he
  by_cases k : seam a w e <;> simp [assemble,k,inside,he,readB,readL]

open scoped Classical in
theorem right_identity (a : Axis) (w : Finset (Per n)) (f : Config G n → ℂ)
    (h : supportedIn a wᶜ f) (U : Config G n) :
    f U = conditionalRight a w f (readB (seam a w) U) (readR (seam a w) (inside a w) U) := by
  apply h
  intro e he
  by_cases k : seam a w e
  · simp [assemble,k,readB]
  · have hn : ¬uses a w e := fun z => k ⟨z,he⟩
    simp [assemble,k,inside,hn,readR]

open scoped Classical in
/-- The normalized moment of two continuous sources on complementary temporal banks
is exactly a single shared-boundary Haar integral of their conditional integrals. -/
theorem wilson_glued_moment (β : ℝ) (a : Axis) (w : Finset (Per n))
    (f g : Config G n → ℂ) (cf : Continuous f) (cg : Continuous g)
    (lf : supportedIn a w f) (lg : supportedIn a wᶜ g) :
    moment β (fun U => f U * g U) = (partition G n β : ℂ)⁻¹ *
      ∫ s, (∫ l, conditionalLeft a w (weightedSource β a w f) s l ∂linkHaar G _) *
           (∫ r, conditionalRight a w (weightedSource β a wᶜ g) s r ∂linkHaar G _) ∂linkHaar G _ := by
  let A := conditionalLeft a w (weightedSource β a w f)
  let B := conditionalRight a w (weightedSource β a wᶜ g)
  let b := readB (G := G) (seam a w)
  let l := readL (G := G) (seam a w) (inside a w)
  let r := readR (G := G) (seam a w) (inside a w)
  have fact (U : Config G n) : (bare β U : ℂ) * (f U * g U) = A (b U) (l U) * B (b U) (r U) := by
    change _ = conditionalLeft _ _ _ _ _ * conditionalRight _ _ _ _ _
    rw [← left_identity _ _ _ (weighted_supported β a w f lf) U,
      ← right_identity _ _ _ (weighted_supported β a wᶜ g lg) U,two_block_bare β a w U]
    simp only [weightedSource,Complex.ofReal_mul]
    ring
  letI : IsFiniteMeasureOnCompacts (prior G n) :=
    ⟨fun {K} _ => (measure_mono (Set.subset_univ K)).trans_lt (by simp)⟩
  have h : Integrable (fun U : Config G n => (bare β U : ℂ) * (f U * g U)) (prior G n) :=
    (Complex.continuous_ofReal.comp (bare_cont β) |>.mul (cf.mul cg)).integrable_of_hasCompactSupport
      (HasCompactSupport.of_compactSpace _)
  rw [moment_formula β (fun U => f U * g U) (continuous_integrable β (cf.mul cg))]
  congr 1
  calc
    _ = ∫ U, A (b U) (l U) * B (b U) (r U) ∂prior G n := integral_congr_ae (Eventually.of_forall fact)
    _ = _ := glue_links (seam a w) (inside a w) A B (h.congr (Eventually.of_forall fact))

#print axioms seam_spatial
#print axioms weighted_supported
#print axioms left_identity
#print axioms right_identity
#print axioms wilson_glued_moment
#print axioms block_local
#print axioms two_block_bare
#print axioms glue_links
end YM.Wilson.Slab
end
