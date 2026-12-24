import YM.Gauge.Casimir

/-!
# YM-R110x: a weaker hypothesis in place of `Gauge.Simple`

`GroupSimple G`: the Lie algebra is not abelian and has no proper nonzero ideal that is
invariant under the adjoint action of the WHOLE group. It follows from `Simple` and also holds
for some disconnected groups with a Lie algebra that is only semisimple, for example copies of
SU(2) that the group permutes transitively.

The lemmas below replace, one for one, the statements that the November source derives directly
from `Simple` (ideals, center, functionals on brackets, invariant forms, trace of the adjoint
action, sign of the Casimir constant and of the slope). The invariant forms get invariance under
the whole group as hypothesis. Nothing else of the source is checked here.
-/

set_option autoImplicit false
noncomputable section
namespace YM.Gauge

open LinearMap Submodule NormedSpace
open scoped Matrix.Norms.Frobenius InnerProductSpace Topology

variable {G : Gauge}

/-- Nonabelian, and without proper nonzero ideals that the whole group preserves. -/
def GroupSimple (G : Gauge) : Prop :=
  (∃ X ∈ G.lie, ∃ Y ∈ G.lie, X*Y-Y*X ≠ 0) ∧
  ∀ I : Submodule ℝ G.Mat, I ≤ G.lie → (∀ X ∈ G.lie, ∀ Y ∈ I, X*Y-Y*X ∈ I) →
    (∀ u : G.El, ∀ Y ∈ I, G.conjugate u Y ∈ I) → I = ⊥ ∨ I = G.lie

theorem Simple.groupSimple (h : G.Simple) : G.GroupSimple :=
  ⟨h.1, fun I hI hb _ => h.2 I hI hb⟩

/-- The group acts on the Lie algebra by automorphisms. -/
theorem adjoint_ad (u : G.El) (x y : G.Color) :
    G.adjoint u (G.ad x y) = G.ad (G.adjoint u x) (G.adjoint u y) := by
  apply G.colorMat_injective
  have hu : star (G.mat u) * G.mat u = 1 := G.mat_star_mul u
  have key (A B : G.Mat) : G.mat u * (A * B) * star (G.mat u) =
      (G.mat u * A * star (G.mat u)) * (G.mat u * B * star (G.mat u)) := by
    calc G.mat u * (A * B) * star (G.mat u)
        = G.mat u * A * 1 * B * star (G.mat u) := by simp only [mul_one, mul_assoc]
      _ = G.mat u * A * (star (G.mat u) * G.mat u) * B * star (G.mat u) := by rw [hu]
      _ = _ := by simp only [mul_assoc]
  simp only [mat_adjoint, colorMat_ad, conjugate, mul_sub, sub_mul, key]

/-- Derivative of the adjoint action along a one-parameter group. -/
theorem adjoint_derivative (x y : G.Color) :
    HasDerivAt (fun t : ℝ => G.adjoint (G.lieExp (t • x)) y) (G.ad x y) 0 := by
  have he : HasDerivAt (fun t : ℝ => G.mat (G.lieExp (t • x))) (G.colorMat x) 0 := by
    simp_rw [G.mat_lieExp, map_smul]
    simpa using! hasDerivAt_exp_smul_const (G.colorMat x) (0 : ℝ)
  have h0 : G.mat (G.lieExp ((0 : ℝ) • x)) = 1 := by simp
  have hf := (he.mul_const (G.colorMat y)).mul he.star
  rw [h0, star_one, mul_one, one_mul, G.colorMat_skew, mul_neg, ← sub_eq_add_neg] at hf
  exact G.projectColor.toContinuousLinearMap.hasFDerivAt.comp_hasDerivAt (0 : ℝ) hf

/-- A form invariant under the group is invariant under the Lie algebra. -/
theorem form_infinitesimal (B : G.Color →ₗ[ℝ] G.Color →ₗ[ℝ] ℝ)
    (hi : ∀ u x y, B (G.adjoint u x) (G.adjoint u y) = B x y) (x y z : G.Color) :
    B (G.ad x y) z = - B y (G.ad x z) := by
  let L := (LinearMap.toContinuousLinearMap.toLinearMap.comp B).toContinuousLinearMap
  have he := (L.hasFDerivAt.comp_hasDerivAt (0 : ℝ) (adjoint_derivative x y)).clm_apply
    (adjoint_derivative x z)
  have hw (v : G.Color) : G.adjoint (G.lieExp ((0 : ℝ) • x)) v = v := by
    have h1 : G.lieExp ((0 : ℝ) • x) = 1 := G.mat_injective (by simp)
    rw [h1, G.adjoint_one]
  change HasDerivAt (fun t : ℝ => B (G.adjoint (G.lieExp (t • x)) y) (G.adjoint (G.lieExp (t • x)) z))
    (B (G.ad x y) (G.adjoint (G.lieExp ((0 : ℝ) • x)) z) +
      B (G.adjoint (G.lieExp ((0 : ℝ) • x)) y) (G.ad x z)) 0 at he
  simp_rw [hi, hw] at he
  exact eq_neg_of_add_eq_zero_left (he.unique (hasDerivAt_const (0 : ℝ) (B y z)))

namespace GroupSimple

theorem nonabelian (h : G.GroupSimple) : ∃ x y, G.ad x y ≠ 0 := by
  obtain ⟨X, hX, Y, hY, hN⟩ := h.1
  refine ⟨G.projectColor X, G.projectColor Y, fun h0 ↦ ?_⟩
  apply hN
  have ht := congr_arg (fun a : G.Color => G.colorMat a) h0
  simpa only [G.colorMat_ad, G.colorMat_project_self hX, G.colorMat_project_self hY, map_zero]
    using ht

/-- In place of `Simple.ideals`: the ideal must also be invariant under the group. -/
theorem ideals (h : G.GroupSimple) (I : Submodule ℝ G.Color)
    (H : ∀ x y, y ∈ I → G.ad x y ∈ I) (K : ∀ u y, y ∈ I → G.adjoint u y ∈ I) :
    I = ⊥ ∨ I = ⊤ := by
  have hle : I.map G.colorMat ≤ G.lie := by
    rintro a ⟨c, -, rfl⟩
    exact G.colorMat_mem c
  have hb : ∀ x ∈ G.lie, ∀ y ∈ I.map G.colorMat, x*y-y*x ∈ I.map G.colorMat := by
    rintro X hX y ⟨c, hc, rfl⟩
    exact ⟨G.ad (G.projectColor X) c, H _ c hc, by rw [colorMat_ad, G.colorMat_project_self hX]⟩
  have hg : ∀ u : G.El, ∀ y ∈ I.map G.colorMat, G.conjugate u y ∈ I.map G.colorMat := by
    rintro u y ⟨c, hc, rfl⟩
    exact ⟨G.adjoint u c, K u c hc, G.mat_adjoint u c⟩
  rcases h.2 _ hle hb hg with hbot | htop
  · left
    refine le_antisymm (fun c hc ↦ ?_) bot_le
    rw [mem_bot]
    apply G.colorMat_injective
    rw [map_zero, ← Submodule.mem_bot ℝ, ← hbot]
    exact Submodule.mem_map_of_mem hc
  · right
    refine le_antisymm le_top (fun c _ ↦ ?_)
    obtain ⟨d, hd, hh⟩ : G.colorMat c ∈ I.map G.colorMat := htop.symm ▸ G.colorMat_mem c
    rwa [← G.colorMat_injective hh]

theorem nontrivial_color (h : G.GroupSimple) : Nontrivial G.Color := by
  obtain ⟨x, y, H⟩ := h.nonabelian
  exact ⟨x, 0, fun he ↦ H (by rw [he]; simp)⟩

/-- The brackets span the Lie algebra. -/
theorem brackets_top (h : G.GroupSimple) :
    Submodule.span ℝ {w : G.Color | ∃ x y : G.Color, G.ad x y = w} = ⊤ := by
  have hw (x y) : G.ad x y ∈ Submodule.span ℝ {w : G.Color | ∃ x y : G.Color, G.ad x y = w} :=
    Submodule.subset_span ⟨x, y, rfl⟩
  refine (h.ideals _ (fun x y _ => hw x y) (fun u y hy => ?_)).resolve_left ?_
  · refine Submodule.span_induction (p := fun z _ => G.adjoint u z ∈
      Submodule.span ℝ {w : G.Color | ∃ x y : G.Color, G.ad x y = w}) ?_ ?_ ?_ ?_ hy
    · rintro _ ⟨a, b, rfl⟩; rw [adjoint_ad]; exact hw _ _
    · rw [map_zero]; exact Submodule.zero_mem _
    · intro a b _ _ ha hb; rw [map_add]; exact Submodule.add_mem _ ha hb
    · intro t a _ ha; rw [map_smul]; exact Submodule.smul_mem _ t ha
  · obtain ⟨x, y, hne⟩ := h.nonabelian
    intro he
    exact hne ((Submodule.mem_bot ℝ).mp (he ▸ hw x y))

/-- A linear map that vanishes on brackets is zero. -/
theorem functional_zero {V : Type*} [AddCommGroup V] [Module ℝ V] (h : G.GroupSimple)
    (L : G.Color →ₗ[ℝ] V) (hi : ∀ x y, L (G.ad x y) = 0) : L = 0 := by
  apply LinearMap.ext_on h.brackets_top
  rintro _ ⟨x, y, rfl⟩
  simpa using hi x y

/-- A linear map that the group leaves invariant is zero. -/
theorem functional_invariant {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]
    (h : G.GroupSimple) (L : G.Color →ₗ[ℝ] V) (hi : ∀ u x, L (G.adjoint u x) = L x) : L = 0 := by
  refine h.functional_zero L fun x y => ?_
  have hr := L.toContinuousLinearMap.hasFDerivAt.comp_hasDerivAt (0 : ℝ) (adjoint_derivative x y)
  change HasDerivAt (fun t : ℝ => L (G.adjoint (G.lieExp (t • x)) y)) (L (G.ad x y)) 0 at hr
  simp_rw [hi] at hr
  exact hr.unique (hasDerivAt_const (0 : ℝ) (L y))

/-- The center of the Lie algebra is zero. -/
theorem ad_injective (h : G.GroupSimple) : Function.Injective G.ad := by
  apply LinearMap.ker_eq_bot.mp
  refine (h.ideals (LinearMap.ker G.ad) (fun x y hy => ?_) (fun u y hy => ?_)).resolve_right ?_
  · rw [LinearMap.mem_ker, ad_jacobi, LinearMap.mem_ker.mp hy]; simp
  · rw [LinearMap.mem_ker]
    apply LinearMap.ext
    intro z
    have hz : G.adjoint u (G.adjoint u⁻¹ z) = z := by
      rw [← G.adjoint_mul, mul_inv_cancel, G.adjoint_one]
    rw [← hz, ← adjoint_ad, LinearMap.mem_ker.mp hy]; simp
  · obtain ⟨x, y, hxy⟩ := h.nonabelian
    intro ht
    exact hxy (by rw [LinearMap.ker_eq_top.mp ht]; rfl)

/-- A vector fixed by the group is zero. -/
theorem fixed_zero (h : G.GroupSimple) (y : G.Color) (hy : ∀ u : G.El, G.adjoint u y = y) :
    y = 0 := by
  apply h.ad_injective
  rw [map_zero]
  apply LinearMap.ext
  intro x
  have he := adjoint_derivative x y
  simp_rw [hy] at he
  have h0 : G.ad x y = 0 := he.unique (hasDerivAt_const (0 : ℝ) y)
  have hs : G.ad y x = - G.ad x y := by
    apply G.colorMat_injective; rw [map_neg, G.colorMat_ad, G.colorMat_ad, neg_sub]
  rw [hs, h0]; simp

/-- In place of `invariant_scalar`: a form invariant under the group is a multiple of the inner
product. Symmetry of the form is not needed as a hypothesis. -/
theorem invariant_scalar (h : G.GroupSimple) (B : G.Color →ₗ[ℝ] G.Color →ₗ[ℝ] ℝ)
    (hg : ∀ u x y, B (G.adjoint u x) (G.adjoint u y) = B x y) :
    ∃ c : ℝ, ∀ x y : G.Color, B x y = c * ⟪x, y⟫_ℝ := by
  have hi := form_infinitesimal B hg
  have swap (x y : G.Color) : G.ad x y = - G.ad y x := by
    apply G.colorMat_injective; rw [map_neg, G.colorMat_ad, G.colorMat_ad, neg_sub]
  -- the alternating part vanishes on brackets
  let C := B - B.flip
  have hC (x y) : C x y = - C y x := by simp [C]
  have hCi (x y z : G.Color) : C (G.ad x y) z = - C y (G.ad x z) := by
    simp only [C, LinearMap.sub_apply, LinearMap.flip_apply]
    rw [hi x y z, hi x z y]; ring
  have cyc (x y z : G.Color) : C (G.ad x y) z = - C (G.ad z x) y := by
    rw [hCi, swap x z, map_neg, neg_neg, hC y]
  have hz (x y z : G.Color) : C (G.ad x y) z = 0 := by linarith [cyc x y z, cyc z x y, cyc y z x]
  have hC0 : C = 0 := h.functional_zero C fun x y => LinearMap.ext fun z => by
    simpa using hz x y z
  have hs (x y) : B x y = B y x := by
    have := LinearMap.congr_fun (LinearMap.congr_fun hC0 x) y
    simpa [C, sub_eq_zero] using this
  letI := h.nontrivial_color
  let A : Module.End ℝ G.Color :=
    ((InnerProductSpace.toDual ℝ G.Color).symm.toLinearEquiv.toLinearMap :
      (G.Color →L[ℝ] ℝ) →ₗ[ℝ] G.Color).comp (toContinuousLinearMap.toLinearMap.comp B)
  have hA (x y) : ⟪A x, y⟫_ℝ = B x y := InnerProductSpace.toDual_symm_apply
  have ha : A.IsSymmetric := fun x y ↦ by rw [hA, real_inner_comm (A y), hA, hs]
  let n := Module.finrank ℝ G.Color
  let i : Fin n := ⟨0, Module.finrank_pos⟩
  let c : ℝ := ha.eigenvalues (rfl : Module.finrank ℝ G.Color = n) i
  have hall (x y : G.Color) : A (G.ad x y) = G.ad x (A y) := by
    apply ext_inner_right ℝ
    intro z
    rw [hA, hi, ad_skew, hA]
  have inner_inv (u : G.El) (x y : G.Color) : ⟪G.adjoint u x, G.adjoint u y⟫_ℝ = ⟪x, y⟫_ℝ := by
    rw [real_inner_eq_norm_add_mul_self_sub_norm_mul_self_sub_norm_mul_self_div_two,
      real_inner_eq_norm_add_mul_self_sub_norm_mul_self_sub_norm_mul_self_div_two,
      ← map_add, G.norm_adjoint, G.norm_adjoint, G.norm_adjoint]
  have hgrp (u : G.El) (y : G.Color) : A (G.adjoint u y) = G.adjoint u (A y) := by
    apply ext_inner_right ℝ
    intro z
    have hz : G.adjoint u (G.adjoint u⁻¹ z) = z := by
      rw [← G.adjoint_mul, mul_inv_cancel, G.adjoint_one]
    rw [← hz, hA, hg, inner_inv, hA]
  have he : Module.End.eigenspace A c = ⊤ := by
    apply Or.resolve_left (h.ideals _ ?_ ?_)
    · exact Module.End.hasEigenvalue_of_hasEigenvector (ha.hasEigenvector_eigenvectorBasis rfl i)
    · intro x y hy
      rw [Module.End.mem_eigenspace_iff] at hy ⊢
      rw [hall, hy, map_smul]
    · intro u y hy
      rw [Module.End.mem_eigenspace_iff] at hy ⊢
      rw [hgrp, hy, map_smul]
  refine ⟨c, fun x y ↦ ?_⟩
  rw [← hA, Module.End.mem_eigenspace_iff.mp (show x ∈ Module.End.eigenspace A c by simp [he]),
    real_inner_smul_left]

/-- The Killing form is invariant under the group. -/
theorem minusKilling_group (u : G.El) (x y : G.Color) :
    G.minusKilling (G.adjoint u x) (G.adjoint u y) = G.minusKilling x y := by
  let A : Module.End ℝ G.Color := G.adjoint u
  let A' : Module.End ℝ G.Color := G.adjoint u⁻¹
  have hinv : A' * A = 1 := by
    apply LinearMap.ext; intro z
    change G.adjoint u⁻¹ (G.adjoint u z) = z
    rw [← G.adjoint_mul, inv_mul_cancel, G.adjoint_one]
  have hcov (x : G.Color) : (G.ad (G.adjoint u x) : Module.End ℝ G.Color) = A * G.ad x * A' := by
    apply LinearMap.ext; intro z
    change G.ad (G.adjoint u x) z = G.adjoint u (G.ad x (G.adjoint u⁻¹ z))
    rw [adjoint_ad, ← G.adjoint_mul, mul_inv_cancel, G.adjoint_one]
  change - trace ℝ G.Color (G.ad (G.adjoint u x) * G.ad (G.adjoint u y)) =
    - trace ℝ G.Color (G.ad x * G.ad y)
  have e : (A * G.ad x * A') * (A * G.ad y * A') = A * (G.ad x * G.ad y * A') := by
    calc (A * G.ad x * A') * (A * G.ad y * A')
        = A * G.ad x * (A' * A) * G.ad y * A' := by simp only [mul_assoc]
      _ = A * (G.ad x * G.ad y * A') := by rw [hinv]; simp only [mul_one, mul_assoc]
  rw [hcov, hcov, e, LinearMap.trace_mul_comm, mul_assoc, hinv, mul_one]

/-- In place of `trace_adjoint`. -/
theorem trace_adjoint (h : G.GroupSimple) (x y : G.Color) :
    -trace ℝ G.Color (G.ad x * G.ad y) = G.casimir * ⟪x, y⟫_ℝ := by
  obtain ⟨c, hc⟩ := h.invariant_scalar G.minusKilling minusKilling_group
  have := h.nontrivial_color
  let b := EuclideanSpace.basisFun G.ColorIndex ℝ
  have hs (i) : trace ℝ G.Color (G.ad (b i) ∘ₗ G.ad (b i)) = - c := by
    rw [← neg_eq_iff_eq_neg]
    change G.minusKilling (b i) (b i) = _
    rw [hc, b.inner_eq_one, mul_one]
  have hn : G.lieDim ≠ 0 := by
    rw [lieDim, ← G.colorIso.finrank_eq]
    exact Module.finrank_pos.ne'
  have e : G.casimir = c := by
    change -(∑ i, trace ℝ G.Color (G.ad (b i) ∘ₗ G.ad (b i))) / G.lieDim = _
    simp only [hs, Finset.sum_const, Finset.card_univ,
      Fintype.card_fin]
    simp [hn]
  rw [e]
  exact hc x y

/-- In place of `casimir_pos`. -/
theorem casimir_pos (h : G.GroupSimple) : 0 < G.casimir := by
  obtain ⟨x, y, he⟩ := h.nonabelian
  let b := EuclideanSpace.basisFun G.ColorIndex ℝ
  obtain ⟨i, hi⟩ : ∃ i, G.ad x (b i) ≠ 0 := by
    by_contra! hn
    have ht : G.ad x = 0 := b.toBasis.ext fun i ↦ hn i
    simp [ht] at he
  have hk : 0 < G.minusKilling x x := by
    rw [minusKilling_sq x b]
    exact Finset.sum_pos' (fun _ _ ↦ sq_nonneg _) ⟨i, Finset.mem_univ i, sq_pos_of_ne_zero (norm_ne_zero_iff.mpr hi)⟩
  change 0 < - trace ℝ G.Color (G.ad x * G.ad x) at hk
  rw [h.trace_adjoint] at hk
  exact pos_of_mul_pos_left hk (real_inner_self_nonneg)

/-- In place of `slopeConstant_pos`. -/
theorem slopeConstant_pos (h : G.GroupSimple) : 0 < G.slopeConstant := by
  have := h.casimir_pos
  unfold slopeConstant; positivity

end GroupSimple
end YM.Gauge

#print axioms YM.Gauge.Simple.groupSimple
#print axioms YM.Gauge.GroupSimple.ideals
#print axioms YM.Gauge.GroupSimple.functional_zero
#print axioms YM.Gauge.GroupSimple.functional_invariant
#print axioms YM.Gauge.GroupSimple.ad_injective
#print axioms YM.Gauge.GroupSimple.fixed_zero
#print axioms YM.Gauge.GroupSimple.invariant_scalar
#print axioms YM.Gauge.GroupSimple.trace_adjoint
#print axioms YM.Gauge.GroupSimple.casimir_pos
#print axioms YM.Gauge.GroupSimple.slopeConstant_pos
