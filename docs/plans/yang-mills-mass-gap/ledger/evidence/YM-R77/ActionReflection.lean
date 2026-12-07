import YM.FullVolume.Cross
import YM.Slice.Reflection
import YM.Cells.Polar
import YM.TraceExtension.Foundation.Dilate

/-! YM-R77. The selected tuning of each actual row, and reflection positivity with the
Cauchy–Schwarz inequality for centered smears of one label (in particular the common bare action)
on the actual rows, at every nonnegative coupling and at the selected one. -/
set_option autoImplicit false
noncomputable section
namespace YM.R77
open Finset Set MeasureTheory Lattice Wilson Cells Source
open YM.PhysicalNext.Repeat.Legato YM.Extra.Histories
open scoped ComplexOrder
variable {G : Gauge}

/-- The Wilson coupling of every row of period `p` at cutoff `N` is the retained root. -/
theorem family_beta (R : Run G) (N p : ℕ) : R.family.beta N p = R.tuning.beta p N := by
  have h := (R.tuning.arc p N).top (R.tuning.beta p N) (R.tuning.found p N)
  rw [R.tuning.central p N] at h
  exact h

/-- The selected coupling lies above `hatBeta N / 2 > 1/2`; in particular it is positive. -/
theorem family_beta_pos (R : Run G) (N p : ℕ) : 0 < R.family.beta N p := by
  have hb := (R.makes.wilson.represents N p N le_rfl).band
  have hd := (Issue.trail R.T).levels.fits.delayed N
  have h1 : (Issue.trail R.T).levels.clock.hatBeta N / 2 ≤ (Issue.trail R.T).β N p N := hb.1
  show 0 < (Issue.trail R.T).β N p N
  linarith

/-- Restated from `Integration/WilsonPositionOriginalDiagnosticReflected.lean:22–28`
(`rawInterior`), a module outside the compiled replay. -/
theorem cylinder_interior (R : Run G) (N q d : ℕ) (v : R.family.label d)
    (o : Site (R.family.side N q)) {K : Set (Site (R.family.side N q))}
    (covers : ↑((R.family.localSection d).footprint o) ⊆ K) :
    Interior K (R.family.O N q v o) := by
  apply Interior.enlarges (K := ((R.family.localSection d).footprint o)) _ covers
  have cont := R.family.continuousO N q d v o
  exact ⟨R.family.invariant R.makes N q d v o, cont.measurable,
    R.family.localO N q d v o,
    cont.bounded_above_of_compact_support (HasCompactSupport.of_compactSpace _)⟩

/-- Restated from the same module, lines 30–36 (`addRows`). -/
theorem addRows {n : Side} {J : Type*} (s : Finset J) {K : Set (Site n)}
    {A : J → Config G n → ℂ} (good : ∀ a ∈ s, Interior K (A a)) :
    Interior K (fun U => ∑ a ∈ s, A a U) := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using Interior.constant (G := G) K 0
  | @insert a s fresh step =>
    simpa [fresh] using
      (good a (mem_insert_self _ _)).plus (step fun b hb => good b (mem_insert_of_mem hb))

/-- A finite weighted sum of cylinders of one label on the row `(N,q)`, each centered in the
finite Wilson law at coupling `t`. -/
def centeredAt (R : Run G) (N q d : ℕ) (t : ℝ) (v : R.family.label d)
    (s : Finset (Site (R.family.side N q))) (f : Site (R.family.side N q) → ℂ)
    (U : Config G (R.family.side N q)) : ℂ :=
  ∑ o ∈ s, f o * (R.family.O N q v o U - moment t (R.family.O N q v o))

theorem centered_interior (R : Run G) (N q d : ℕ) (t : ℝ) (v : R.family.label d)
    (s : Finset (Site (R.family.side N q))) (f : Site (R.family.side N q) → ℂ)
    {K : Set (Site (R.family.side N q))}
    (fits : ∀ o ∈ s, ↑((R.family.localSection d).footprint o) ⊆ K) :
    Interior K (centeredAt R N q d t v s f) := by
  unfold centeredAt
  refine addRows s (A := fun o U =>
    f o * (R.family.O N q v o U - moment t (R.family.O N q v o))) ?_
  intro o ho
  have h := ((cylinder_interior R N q d v o (fits o ho)).plus
    (Interior.constant (G := G) K (-(moment t (R.family.O N q v o))))).scale (f o)
  simpa only [sub_eq_add_neg] using h

/-- Reflection positivity and the Cauchy–Schwarz inequality for two centered smears of one label
placed in the open half of any native cut, at any nonnegative coupling on the torus of `(N,q)`. -/
theorem gram_at (R : Run G) (N q d : ℕ) (t : ℝ) (ht : 0 ≤ t) (v : R.family.label d)
    (C : Cut (R.family.side N q))
    (s₁ s₂ : Finset (Site (R.family.side N q))) (f₁ f₂ : Site (R.family.side N q) → ℂ)
    (h₁ : ∀ o ∈ s₁, ↑((R.family.localSection d).footprint o) ⊆ C.sector)
    (h₂ : ∀ o ∈ s₂, ↑((R.family.localSection d).footprint o) ⊆ C.sector) :
    0 ≤ form t C (centeredAt R N q d t v s₁ f₁) (centeredAt R N q d t v s₁ f₁) ∧
    0 ≤ form t C (centeredAt R N q d t v s₂ f₂) (centeredAt R N q d t v s₂ f₂) ∧
    ‖form t C (centeredAt R N q d t v s₁ f₁) (centeredAt R N q d t v s₂ f₂)‖ ^ 2 ≤
      ‖form t C (centeredAt R N q d t v s₁ f₁) (centeredAt R N q d t v s₁ f₁)‖ *
      ‖form t C (centeredAt R N q d t v s₂ f₂) (centeredAt R N q d t v s₂ f₂)‖ := by
  have H := Slice.reflected_positive (G := G) C t ht
  have i₁ := centered_interior R N q d t v s₁ f₁ h₁
  have i₂ := centered_interior R N q d t v s₂ f₂ h₂
  exact ⟨H _ i₁, H _ i₂, cauchy H i₁ i₂⟩

/-- The centering at the row's own coupling is the native `omega` centering. -/
theorem centered_row (R : Run G) (N q d : ℕ) (v : R.family.label d)
    (s : Finset (Site (R.family.side N q))) (f : Site (R.family.side N q) → ℂ) (U) :
    centeredAt R N q d (R.family.beta N q) v s f U =
      ∑ o ∈ s, f o * (R.family.O N q v o U - R.family.omega N q (R.family.O N q v o)) := rfl

/-- The same at the selected tuning of the row, which is positive. -/
theorem row_gram (R : Run G) (N q d : ℕ) (v : R.family.label d)
    (C : Cut (R.family.side N q))
    (s₁ s₂ : Finset (Site (R.family.side N q))) (f₁ f₂ : Site (R.family.side N q) → ℂ)
    (h₁ : ∀ o ∈ s₁, ↑((R.family.localSection d).footprint o) ⊆ C.sector)
    (h₂ : ∀ o ∈ s₂, ↑((R.family.localSection d).footprint o) ⊆ C.sector) :
    let b := R.family.beta N q
    0 ≤ form b C (centeredAt R N q d b v s₁ f₁) (centeredAt R N q d b v s₁ f₁) ∧
    0 ≤ form b C (centeredAt R N q d b v s₂ f₂) (centeredAt R N q d b v s₂ f₂) ∧
    ‖form b C (centeredAt R N q d b v s₁ f₁) (centeredAt R N q d b v s₂ f₂)‖ ^ 2 ≤
      ‖form b C (centeredAt R N q d b v s₁ f₁) (centeredAt R N q d b v s₁ f₁)‖ *
      ‖form b C (centeredAt R N q d b v s₂ f₂) (centeredAt R N q d b v s₂ f₂)‖ :=
  gram_at R N q d _ (family_beta_pos R N q).le v C s₁ s₂ f₁ f₂ h₁ h₂

/-- The native cylinder of the terminal image of a bare vector is the bare cylinder. -/
theorem bare_cylinder (R : Run G) (N q : ℕ) (y : R.family.label 4)
    (o : Site (R.family.side N q)) :
    R.family.O N q ((R.family.factory 4 N q).terminal y) o =
      initial (R.family.localSection 4) R.family.path N q y o := by
  simp [Family.O, TransferData.cylinder]

/-- The bare action instance: the label is the terminal image of the action coordinates, so each
cylinder in the smears is the common bare action cylinder (`bare_cylinder`). -/
theorem bare_action_gram (R : Run G) (N q : ℕ) (t : ℝ) (ht : 0 ≤ t)
    (C : Cut (R.family.side N q))
    (s₁ s₂ : Finset (Site (R.family.side N q))) (f₁ f₂ : Site (R.family.side N q) → ℂ)
    (h₁ : ∀ o ∈ s₁, ↑((R.family.localSection 4).footprint o) ⊆ C.sector)
    (h₂ : ∀ o ∈ s₂, ↑((R.family.localSection 4).footprint o) ⊆ C.sector) :
    let v := (R.family.factory 4 N q).terminal (((Labels.frames G).level 4).coords (Trace.square4 G))
    0 ≤ form t C (centeredAt R N q 4 t v s₁ f₁) (centeredAt R N q 4 t v s₁ f₁) ∧
    0 ≤ form t C (centeredAt R N q 4 t v s₂ f₂) (centeredAt R N q 4 t v s₂ f₂) ∧
    ‖form t C (centeredAt R N q 4 t v s₁ f₁) (centeredAt R N q 4 t v s₂ f₂)‖ ^ 2 ≤
      ‖form t C (centeredAt R N q 4 t v s₁ f₁) (centeredAt R N q 4 t v s₁ f₁)‖ *
      ‖form t C (centeredAt R N q 4 t v s₂ f₂) (centeredAt R N q 4 t v s₂ f₂)‖ :=
  gram_at R N q 4 t ht _ C s₁ s₂ f₁ f₂ h₁ h₂

/-! Translations along the cut: the reflected correlation of two translates of one smear
depends only on their mean position, which gives logarithmic convexity. -/

/-- The cut's reflection intertwines a translation with its mirror image. -/
theorem pull_translate {n : Side} (C : Cut n) (σ : Site n) (U : Config G n) :
    C.pullC G (Lattice.translate σ U) = Lattice.translate (C.flip.act σ) (C.pullC G U) := by
  unfold Cut.pullC
  rw [← pull_one σ U, ← pull_one (C.flip.act σ), pull_pull, pull_pull]
  have hf : C.flip * C.flip = 1 := by
    calc _ = C.flip⁻¹ * C.flip := rfl
         _ = _ := inv_mul_cancel _
  have h2 : C.flip.act (C.flip.act σ) = σ := by rw [← Signed.act_mul, hf, Signed.act_one]
  have h3 : affine (1 : Signed) σ C.slide = affine C.flip C.slide (C.flip.act σ) := by
    simp only [affine, Signed.act_one, h2]; abel
  rw [one_mul, mul_one, h3]

/-- One weighted smear of one label, translated by `τ`, centered at coupling `t`. -/
def shifted (R : Run G) (N q d : ℕ) (t : ℝ) (v : R.family.label d)
    (s : Finset (Site (R.family.side N q))) (f : Site (R.family.side N q) → ℂ)
    (τ : Site (R.family.side N q)) (U : Config G (R.family.side N q)) : ℂ :=
  ∑ o ∈ s, f o * (R.family.O N q v (o + τ) U - moment t (R.family.O N q v (o + τ)))

theorem mean_translate (R : Run G) (N q d : ℕ) (t : ℝ) (v : R.family.label d)
    (o σ : Site (R.family.side N q)) :
    moment t (R.family.O N q v (o + σ)) = moment t (R.family.O N q v o) := by
  have h : R.family.O N q v (o + σ) = R.family.O N q v o ∘ pull 1 σ := by
    funext U
    simp only [Function.comp_apply, pull_one]
    exact (R.family.translation o σ v U).symm
  rw [h]
  exact moment_pull t 1 σ _ (continuous_integrable t (R.family.continuousO N q d v o))

theorem shifted_translate (R : Run G) (N q d : ℕ) (t : ℝ) (v : R.family.label d)
    (s : Finset (Site (R.family.side N q))) (f : Site (R.family.side N q) → ℂ)
    (τ σ : Site (R.family.side N q)) (U : Config G (R.family.side N q)) :
    shifted R N q d t v s f τ (Lattice.translate σ U) = shifted R N q d t v s f (τ + σ) U := by
  unfold shifted
  refine Finset.sum_congr rfl fun o _ => ?_
  rw [R.family.translation (o + τ) σ v U, ← add_assoc, mean_translate R N q d t v (o + τ) σ]

theorem shifted_cont (R : Run G) (N q d : ℕ) (t : ℝ) (v : R.family.label d)
    (s : Finset (Site (R.family.side N q))) (f : Site (R.family.side N q) → ℂ)
    (τ : Site (R.family.side N q)) : Continuous (shifted R N q d t v s f τ) := by
  unfold shifted
  exact continuous_finsetSum _ fun o _ =>
    continuous_const.mul ((R.family.continuousO N q d v (o + τ)).sub continuous_const)

theorem shifted_interior (R : Run G) (N q d : ℕ) (t : ℝ) (v : R.family.label d)
    (s : Finset (Site (R.family.side N q))) (f : Site (R.family.side N q) → ℂ)
    (τ : Site (R.family.side N q)) {K : Set (Site (R.family.side N q))}
    (fits : ∀ o ∈ s, ↑((R.family.localSection d).footprint (o + τ)) ⊆ K) :
    Interior K (shifted R N q d t v s f τ) := by
  unfold shifted
  refine addRows s (A := fun o U =>
    f o * (R.family.O N q v (o + τ) U - moment t (R.family.O N q v (o + τ)))) ?_
  intro o ho
  have h := ((cylinder_interior R N q d v (o + τ) (fits o ho)).plus
    (Interior.constant (G := G) K (-(moment t (R.family.O N q v (o + τ)))))).scale (f o)
  simpa only [sub_eq_add_neg] using h

/-- Translation invariance of the finite Wilson law moves both arguments of the reflected form,
the second by the mirror image of the translation. -/
theorem form_translate (R : Run G) (N q d : ℕ) (t : ℝ) (v : R.family.label d)
    (C : Cut (R.family.side N q))
    (s₁ s₂ : Finset (Site (R.family.side N q))) (f₁ f₂ : Site (R.family.side N q) → ℂ)
    (τ₁ τ₂ σ : Site (R.family.side N q)) :
    form t C (shifted R N q d t v s₁ f₁ τ₁) (shifted R N q d t v s₂ f₂ τ₂) =
      form t C (shifted R N q d t v s₁ f₁ (τ₁ + σ))
        (shifted R N q d t v s₂ f₂ (τ₂ + C.flip.act σ)) := by
  have hc₂ : Continuous fun U : Config G (R.family.side N q) =>
      star (shifted R N q d t v s₂ f₂ τ₂ (C.pullC G U)) :=
    continuous_star.comp ((shifted_cont R N q d t v s₂ f₂ τ₂).comp
      (continuous_pull (G := G) C.flip C.slide))
  have hint : Integrable (fun U : Config G (R.family.side N q) =>
      shifted R N q d t v s₁ f₁ τ₁ U * star (shifted R N q d t v s₂ f₂ τ₂ (C.pullC G U)))
      (law G (R.family.side N q) t) :=
    continuous_integrable t ((shifted_cont R N q d t v s₁ f₁ τ₁).mul hc₂)
  have key := moment_pull t 1 σ (fun U : Config G (R.family.side N q) =>
      shifted R N q d t v s₁ f₁ τ₁ U * star (shifted R N q d t v s₂ f₂ τ₂ (C.pullC G U))) hint
  have hfun : (fun U : Config G (R.family.side N q) =>
      shifted R N q d t v s₁ f₁ τ₁ U * star (shifted R N q d t v s₂ f₂ τ₂ (C.pullC G U))) ∘
        pull 1 σ = fun U => shifted R N q d t v s₁ f₁ (τ₁ + σ) U *
          star (shifted R N q d t v s₂ f₂ (τ₂ + C.flip.act σ) (C.pullC G U)) := by
    funext U
    rw [Function.comp_apply, pull_one, pull_translate, shifted_translate, shifted_translate]
  rw [hfun] at key
  exact key.symm

/-- Logarithmic convexity in the separation. If two translates of one smear lie in the open half
of a cut, and a translation `σ` brings the first and the mirror image of the second to one common
position, then the reflected correlation at that position is bounded by the two outer ones. -/
theorem log_convex (R : Run G) (N q d : ℕ) (t : ℝ) (ht : 0 ≤ t) (v : R.family.label d)
    (C : Cut (R.family.side N q))
    (s : Finset (Site (R.family.side N q))) (f : Site (R.family.side N q) → ℂ)
    (τ₁ τ₂ σ : Site (R.family.side N q)) (meet : τ₂ + C.flip.act σ = τ₁ + σ)
    (h₁ : ∀ o ∈ s, ↑((R.family.localSection d).footprint (o + τ₁)) ⊆ C.sector)
    (h₂ : ∀ o ∈ s, ↑((R.family.localSection d).footprint (o + τ₂)) ⊆ C.sector) :
    form t C (shifted R N q d t v s f (τ₁ + σ)) (shifted R N q d t v s f (τ₁ + σ)) =
      form t C (shifted R N q d t v s f τ₁) (shifted R N q d t v s f τ₂) ∧
    0 ≤ form t C (shifted R N q d t v s f τ₁) (shifted R N q d t v s f τ₁) ∧
    0 ≤ form t C (shifted R N q d t v s f τ₂) (shifted R N q d t v s f τ₂) ∧
    ‖form t C (shifted R N q d t v s f (τ₁ + σ)) (shifted R N q d t v s f (τ₁ + σ))‖ ^ 2 ≤
      ‖form t C (shifted R N q d t v s f τ₁) (shifted R N q d t v s f τ₁)‖ *
      ‖form t C (shifted R N q d t v s f τ₂) (shifted R N q d t v s f τ₂)‖ := by
  have H := Slice.reflected_positive (G := G) C t ht
  have i₁ := shifted_interior R N q d t v s f τ₁ h₁
  have i₂ := shifted_interior R N q d t v s f τ₂ h₂
  have e : form t C (shifted R N q d t v s f (τ₁ + σ)) (shifted R N q d t v s f (τ₁ + σ)) =
      form t C (shifted R N q d t v s f τ₁) (shifted R N q d t v s f τ₂) := by
    rw [form_translate R N q d t v C s s f f τ₁ τ₂ σ, meet]
  refine ⟨e, H _ i₁, H _ i₂, ?_⟩
  rw [e]
  exact cauchy H i₁ i₂

/-- The cut's reflection reverses every translation along the cut axis. -/
theorem flip_axis {n : Side} (C : Cut n) (k : Per n) :
    C.flip.act (k • step C.pos : Site n) = -(k • step C.pos) := by
  funext j
  by_cases h : C.pos = j
  · subst h
    simp [Cut.flip, Signed.mirror, Signed.act]
  · simp [Cut.flip, Signed.mirror, Signed.act, h, step, Ne.symm h]

/-- Midpoint convexity along the cut axis: with `σ = k • step C.pos`,
`‖H(τ + σ)‖² ≤ ‖H(τ)‖ ‖H(τ + 2σ)‖`, where `H(τ)` is the reflected correlation of the smear
translated by `τ`. Both outer values are nonnegative by `log_convex`. -/
theorem midpoint_convex (R : Run G) (N q d : ℕ) (t : ℝ) (ht : 0 ≤ t) (v : R.family.label d)
    (C : Cut (R.family.side N q))
    (s : Finset (Site (R.family.side N q))) (f : Site (R.family.side N q) → ℂ)
    (τ : Site (R.family.side N q)) (k : Per (R.family.side N q))
    (h₁ : ∀ o ∈ s, ↑((R.family.localSection d).footprint (o + τ)) ⊆ C.sector)
    (h₂ : ∀ o ∈ s, ↑((R.family.localSection d).footprint
      (o + (τ + k • step C.pos + k • step C.pos))) ⊆ C.sector) :
    ‖form t C (shifted R N q d t v s f (τ + k • step C.pos))
        (shifted R N q d t v s f (τ + k • step C.pos))‖ ^ 2 ≤
      ‖form t C (shifted R N q d t v s f τ) (shifted R N q d t v s f τ)‖ *
      ‖form t C (shifted R N q d t v s f (τ + k • step C.pos + k • step C.pos))
        (shifted R N q d t v s f (τ + k • step C.pos + k • step C.pos))‖ :=
  (log_convex R N q d t ht v C s f τ (τ + k • step C.pos + k • step C.pos) (k • step C.pos)
    (by rw [flip_axis]; abel) h₁ h₂).2.2.2

/-! Two volumes at their own selected tunings in one statement. -/

/-- The connected smear of the common bare field on the torus of `(N,q)` in the Wilson law at
coupling `t`. At `t = R.family.beta N q` this is the expression of `bareSmear`. -/
def bareAt (R : Run G) (N q : ℕ) (t : ℝ) (y : R.family.label 4)
    (test : Site (R.family.side N q) → Site (R.family.side N q) → ℂ) : ℂ :=
  ∑ i, ∑ j, test i j * moment t (fun U =>
    (initial (R.family.localSection 4) R.family.path N q y i U -
        moment t (initial (R.family.localSection 4) R.family.path N q y i)) *
      (initial (R.family.localSection 4) R.family.path N q y j U -
        moment t (initial (R.family.localSection 4) R.family.path N q y j)))

/-- At the selected tuning of the row, `bareAt` is the expression of `bareSmear` (R69b), whose
Wilson means are `omega N q`. -/
theorem bareAt_selected (R : Run G) (N q : ℕ) (y : R.family.label 4)
    (test : Site (R.family.side N q) → Site (R.family.side N q) → ℂ) :
    bareAt R N q (R.tuning.beta q N) y test =
      let f := initial (R.family.localSection 4) R.family.path N q y
      ∑ i, ∑ j, test i j * R.family.omega N q (fun U =>
        (f i U - R.family.omega N q (f i)) * (f j U - R.family.omega N q (f j))) := by
  rw [← family_beta]
  rfl

/-- The division-free cross product of the two actual rows, each at its own selected tuning,
splits into a same-coupling two-torus term `V` and a same-torus two-coupling term `W`. -/
theorem split (R : Run G) (N p q : ℕ) (y : R.family.label 4)
    (hp gp : Site (R.family.side N p) → Site (R.family.side N p) → ℂ)
    (hq gq : Site (R.family.side N q) → Site (R.family.side N q) → ℂ) :
    let bp := R.tuning.beta p N
    let bq := R.tuning.beta q N
    let Δ := bareAt R N p bp y hp * bareAt R N q bq y gq -
      bareAt R N q bq y hq * bareAt R N p bp y gp
    let V := bareAt R N p bp y hp * bareAt R N q bp y gq -
      bareAt R N q bp y hq * bareAt R N p bp y gp
    let W := bareAt R N q bp y hq * bareAt R N q bq y gq -
      bareAt R N q bq y hq * bareAt R N q bp y gq
    bareAt R N q bp y gq * Δ = bareAt R N q bq y gq * V + bareAt R N p bp y gp * W := by
  intro bp bq Δ V W
  simp only [Δ, V, W]
  ring

end YM.R77

#print axioms YM.R77.family_beta
#print axioms YM.R77.family_beta_pos
#print axioms YM.R77.cylinder_interior
#print axioms YM.R77.centered_interior
#print axioms YM.R77.gram_at
#print axioms YM.R77.row_gram
#print axioms YM.R77.bare_cylinder
#print axioms YM.R77.bare_action_gram
#print axioms YM.R77.pull_translate
#print axioms YM.R77.mean_translate
#print axioms YM.R77.shifted_translate
#print axioms YM.R77.form_translate
#print axioms YM.R77.log_convex
#print axioms YM.R77.flip_axis
#print axioms YM.R77.midpoint_convex
#print axioms YM.R77.bareAt_selected
#print axioms YM.R77.split
