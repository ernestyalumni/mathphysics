import ExistencePeriods

/-!
# The band statement in conventional form

The band statement is `E {p | 0 < p₀ ≤ b} = 0` for the energy–momentum measure `E` of a public
Wightman theory. With the three clauses of the public axiom `W0` (spectral representation of the
translations, spectrum in the closed forward cone, uniqueness of the invariant vector) it implies
the usual formulation of a mass gap: for every vector `ψ` orthogonal to the vacuum, the spectral
measure of `ψ` gives no mass to the energies `p₀ ≤ b`. The first part of this file uses only the
definitions of `YangMills/Wightman.lean`.
-/
set_option autoImplicit false

noncomputable section
open MeasureTheory Set Filter
open scoped InnerProductSpace ComplexConjugate

namespace YangMills

theorem isClosed_forwardCone : IsClosed forwardCone := by
  have ht : Continuous time := by unfold time; fun_prop
  have hs : Continuous spatial := by unfold spatial; fun_prop
  exact isClosed_le hs.norm ht

/-- A point of the closed forward cone with energy zero is the origin. -/
theorem eq_zero_of_mem_forwardCone {p : Spacetime} (cone : p ∈ forwardCone)
    (energy : p timeAxis = 0) : p = 0 := by
  have small : ‖spatial p‖ ≤ 0 := by
    have h : ‖spatial p‖ ≤ time p := cone
    rwa [show time p = 0 from energy] at h
  have zero : spatial p = 0 := norm_le_zero_iff.mp small
  ext i
  refine Fin.lastCases ?_ (fun j => ?_) i
  · exact energy
  · have h := congrArg (fun v : Space => v j) zero
    simpa [spatial] using h

namespace WightmanTheory
variable {H : HilbertSpace} {Labels : FieldLabels}

/-- A measurable set on which the projection vanishes has measure zero for every vector. -/
theorem diagonal_eq_zero (A : WightmanTheory H Labels) {S : Set Spacetime}
    (measurable : MeasurableSet S) (zero : A.energyMomentum.projection S = 0) (ψ : H.carrier) :
    A.energyMomentum.diagonal ψ S = 0 := by
  have h : ((A.energyMomentum.diagonal ψ).real S : ℂ) = 0 := by
    rw [A.energyMomentum.diagonalIdentity measurable ψ, zero]
    simp
  exact (measureReal_eq_zero_iff).mp (by exact_mod_cast h)

/-- Every vector in the range of the projection of the origin is invariant under translations. -/
theorem translation_invariant_of_origin (A : WightmanTheory H Labels) (w0 : A.W0)
    (ψ : H.carrier) (x : Spacetime) :
    A.translations.operator x (A.energyMomentum.projection {0} ψ) =
      A.energyMomentum.projection {0} ψ := by
  set φ := A.energyMomentum.projection {0} ψ with hφ
  have single : MeasurableSet ({0} : Set Spacetime) := measurableSet_singleton 0
  -- the spectral measure of `φ` is carried by the origin
  have off : A.energyMomentum.diagonal φ ({0}ᶜ) = 0 := by
    have h := A.energyMomentum.diagonalIdentity single.compl φ
    have comp : A.energyMomentum.projection ({0}ᶜ) φ = 0 := by
      have c := A.energyMomentum.intersection single.compl single
      rw [compl_inter_self, A.energyMomentum.empty] at c
      have := congrArg (fun T : H.Operator => T ψ) c
      simpa [hφ] using this
    rw [comp, inner_zero_right] at h
    exact (measureReal_eq_zero_iff).mp (by exact_mod_cast h)
  -- hence its characteristic function is constant
  have char : charFun (A.energyMomentum.diagonal φ) x =
      ((A.energyMomentum.diagonal φ).real univ : ℂ) := by
    rw [charFun_apply]
    have ae : (fun p : Spacetime => Complex.exp (⟪p, x⟫_ℝ * Complex.I)) =ᵐ[A.energyMomentum.diagonal φ]
        fun _ => (1 : ℂ) := by
      filter_upwards [measure_eq_zero_iff_ae_notMem.mp off] with p hp
      have : p = 0 := by simpa using hp
      simp [this]
    rw [integral_congr_ae ae]
    simp
  have total : ((A.energyMomentum.diagonal φ).real univ : ℂ) = inner ℂ φ φ := by
    have h := A.energyMomentum.diagonalIdentity MeasurableSet.univ φ
    rw [A.energyMomentum.univ] at h
    simpa using h
  have pairing : inner ℂ φ (A.translations.operator x φ) = inner ℂ φ φ := by
    rw [← w0.spectralRepresentation φ x, char, total]
  -- equality in the Cauchy–Schwarz inequality for vectors of equal norm
  have norm : ‖A.translations.operator x φ‖ = ‖φ‖ := A.translations.unitary x φ
  have re : RCLike.re (inner ℂ (A.translations.operator x φ) φ) = ‖φ‖ ^ 2 := by
    rw [← inner_conj_symm, pairing, RCLike.conj_re, inner_self_eq_norm_sq]
  have dist : ‖A.translations.operator x φ - φ‖ ^ 2 = 0 := by
    rw [@norm_sub_sq ℂ, norm, re]
    ring
  exact sub_eq_zero.mp (norm_eq_zero.mp ((pow_eq_zero_iff two_ne_zero).mp dist))

/-- The band statement in conventional form: if the energy–momentum measure of a theory that
satisfies `W0` vanishes on the band `0 < p₀ ≤ b`, then the spectral measure of every vector
orthogonal to the vacuum gives no mass to the energies `p₀ ≤ b`. -/
theorem gap_of_band (A : WightmanTheory H Labels) (w0 : A.W0) {b : ℝ}
    (band : A.energyMomentum.projection {p : Spacetime | 0 < p timeAxis ∧ p timeAxis ≤ b} = 0)
    (ψ : H.carrier) (orthogonal : inner ℂ A.fields.vacuum.1 ψ = 0) :
    A.energyMomentum.diagonal ψ {p : Spacetime | p timeAxis ≤ b} = 0 := by
  have coordinate : Continuous fun p : Spacetime => p timeAxis := by fun_prop
  have bandSet : MeasurableSet {p : Spacetime | 0 < p timeAxis ∧ p timeAxis ≤ b} :=
    (measurableSet_lt measurable_const coordinate.measurable).inter
      (measurableSet_le coordinate.measurable measurable_const)
  have single : MeasurableSet ({0} : Set Spacetime) := measurableSet_singleton 0
  -- the three pieces
  have outside := A.diagonal_eq_zero isClosed_forwardCone.measurableSet.compl w0.positiveEnergy ψ
  have inside := A.diagonal_eq_zero bandSet band ψ
  have origin : A.energyMomentum.diagonal ψ {0} = 0 := by
    obtain ⟨c, hc⟩ := w0.uniqueVacuum (A.energyMomentum.projection {0} ψ)
      (fun x => A.translation_invariant_of_origin w0 ψ x)
    have h := A.energyMomentum.diagonalIdentity single ψ
    rw [← hc, inner_smul_right, inner_eq_zero_symm.mp orthogonal, mul_zero] at h
    exact (measureReal_eq_zero_iff).mp (by exact_mod_cast h)
  -- the set of energies at most `b` is covered by them
  have cover : {p : Spacetime | p timeAxis ≤ b} ⊆
      forwardConeᶜ ∪ ({0} ∪ {p : Spacetime | 0 < p timeAxis ∧ p timeAxis ≤ b}) := by
    intro p hp
    by_cases cone : p ∈ forwardCone
    · right
      have nonneg : 0 ≤ p timeAxis := (norm_nonneg (spatial p)).trans cone
      rcases nonneg.lt_or_eq with pos | zero
      · exact Or.inr ⟨pos, hp⟩
      · exact Or.inl (eq_zero_of_mem_forwardCone cone zero.symm)
    · exact Or.inl cone
  refine measure_mono_null cover ?_
  exact measure_union_null outside (measure_union_null origin inside)

end WightmanTheory

/-- The mass gap of a hierarchy in conventional form: in the Wightman theory of the hierarchy and
in the Wightman theory of every vacuum sector of one phase reconstruction, the spectral measure of
every vector orthogonal to the vacuum gives no mass to the energies `p₀ ≤ b`. -/
def GapAbove {g : GaugeGroup} {C : WilsonFamily g} (T : Hierarchy C) (b : ℝ) : Prop :=
  (∀ ψ : T.H.carrier, inner ℂ T.theory.fields.vacuum.1 ψ = 0 →
    T.theory.energyMomentum.diagonal ψ {p : Spacetime | p timeAxis ≤ b} = 0) ∧
  ∃ P : Reconstruction.Phases T, ∀ (i : T.Character) (ψ : (P.phaseTheory i).1.carrier),
    inner ℂ (P.phaseTheory i).2.fields.vacuum.1 ψ = 0 →
      (P.phaseTheory i).2.energyMomentum.diagonal ψ {p : Spacetime | p timeAxis ≤ b} = 0

theorem GapAbove.of_band {g : GaugeGroup} {C : WilsonFamily g} {T : Hierarchy C} {b : ℝ}
    (reconstructed : T.Reconstructed) (band : BandEmpty T b) : GapAbove T b := by
  obtain ⟨selected, P, sectors⟩ := band
  exact ⟨fun ψ orthogonal => T.theory.gap_of_band reconstructed.axioms.w0 selected ψ orthogonal,
    P, fun i ψ orthogonal =>
      (P.phaseTheory i).2.gap_of_band (P.source i).axioms.w0 (sectors i) ψ orthogonal⟩

/-- Existence with the conditional mass gap in conventional form. There is a construction with
every property asserted by `YangMills.jointExistence` such that, for every positive integer `L`:
if for all sufficiently large volumes and then all sufficiently fine cutoffs the coupling is
nonnegative and the short-side cost at physical length `L` is at most `1/45` in every direction,
then the construction has a continuum limit in which, for every `b` with `44/45 < exp (-L b)`,
the energy spectrum on the orthogonal complement of the vacuum lies above `b`, in the Wightman
theory of the limit and in that of every vacuum sector. -/
theorem jointExistence_mass_gap_from_seed (g : GaugeGroup) (simple : g.IsSimple) :
    ∃ (free : Maxwell.Reference g) (run : Wilson.Construction g),
      run.Realizes free ∧
      ∀ L : ℕ, 0 < L →
        (∀ᶠ i : ℕ in atTop, ∀ᶠ N : ℕ in atTop,
            0 ≤ run.family.beta N i ∧
            ∀ a, YMFormal.shortCost
              (YM.GraphWilson.logBox g.core (run.family.beta N i))
              (L*(run.family.denominator N).val) a ≤ 1/45) →
        ∃ (p : ℕ → ℕ) (increasing : StrictMono p),
          ∀ b : ℝ, (44/45:ℝ) < Real.exp (-(L:ℝ)*b) →
            GapAbove (run.refine p increasing).hierarchy b := by
  obtain ⟨free, run, real, gap⟩ := jointExistence_gap_from_eventual_seed g simple
  refine ⟨free, run, real, fun L hL seed => ?_⟩
  obtain ⟨p, increasing, band⟩ := gap L hL seed
  obtain ⟨_, _, _, _, limits⟩ := real
  exact ⟨p, increasing, fun b hb =>
    GapAbove.of_band (limits p increasing).reconstruction (band b hb)⟩

#print axioms WightmanTheory.gap_of_band
#print axioms GapAbove.of_band
#print axioms jointExistence_mass_gap_from_seed
end YangMills
end
