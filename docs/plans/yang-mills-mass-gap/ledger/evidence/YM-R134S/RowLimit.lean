import SourceAssembly

/-!
Regulator and mesh choices are separate. Select one regulator late on
the prescribed filter, and only then one fine common quadrature for
all sources and both shifts. The quadrature control can be frequent,
since the spectral estimate is eventual at that fixed regulator.
-/
set_option autoImplicit false
set_option maxHeartbeats 500000
noncomputable section
namespace YMR134S

open Filter YM.Independent.FiniteTransfer
open scoped Topology BigOperators Classical

structure SamplesAt (Γ : Type*) where
  m : Γ → ℕ
  n : Γ → ℕ
  size : Γ → ℕ → ℕ
  K : (r : Γ) → (j : ℕ) → MatrixAt (size r j)

variable {Γ ι : Type*} (B : SamplesAt Γ) (F : Filter Γ)
  (μ : ι → ℂ) (G : ι → ι → Bool → ℂ)

/-- All source tests are simultaneous. Only an upper bound on the real
part of each fourth ratio is needed. J is chosen before ε. -/
def Joint (J : ι → ι → Bool → ℝ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ε ≤ 1 → ∀ᶠ r in F, ∃ᶠ j in atTop,
    ∃ D : Slabs ι (B.size r j) (B.m r) (B.n r), Controls D (B.K r j) μ G J ε

/-- The stronger version with convergence on first, second and fourth
ratios, at the two required shifts and on a single common mesh. -/
def JointClose (R : ι → ι → Bool → ℂ) : Prop :=
  ∀ ε : ℝ, 0 < ε → ∀ᶠ r in F, ∀ᶠ j in atTop,
    ∃ D : Slabs ι (B.size r j) (B.m r) (B.n r),
      (∀ a, dist (D.mean (B.K r j) a) (μ a) < ε) ∧
      (∀ a b u, dist (D.pair (B.K r j) a b u) (G a b u) < ε) ∧
       ∀ a b u, dist (D.four (B.K r j) a b u) (R a b u) < ε

theorem joint_of_close (R : ι → ι → Bool → ℂ) (h : JointClose B F μ G R) :
    Joint B F μ G (fun a b u => ‖R a b u‖ + 1) := by
  intro ε hp tiny
  filter_upwards [h ε hp] with r hr
  apply Eventually.frequently
  filter_upwards [hr] with j hj
  obtain ⟨D,one,two,four⟩ := hj
  exact ⟨D, controls_of_close μ G R tiny one two four⟩

/-- An exact R134L normalized spectral margin with a full-period tail
arbitrarily small on the same regulator filter. -/
def FrequentMargin (q : ℝ) : Prop :=
  ∀ δ : ℝ, 0 < δ → ∃ᶠ r in F, ∃ z : ℝ, 9*z^2/16 ≤ δ ∧
    ∀ᶠ j in atTop, YMR134.Margin (B.K r j) (B.m r) (2*B.n r) q z

variable {B F μ G} {q : ℝ} {J : ι → ι → Bool → ℝ}

/-- The denominator is nonzero on the actual joint choices. Neither
the choice of regulator nor the chosen mesh depends on coefficients. -/
theorem joint_choices (spectral : FrequentMargin B F q) (joint : Joint B F μ G J)
    {ε : ℝ} (hp : 0 < ε) (tiny : ε ≤ 1) :
    ∃ᶠ r in F, ∃ᶠ j in atTop,
      ((B.K r j)^(2*B.n r)).trace ≠ 0 ∧
      (∃ z : ℝ, 9*z^2/16 ≤ ε ∧ YMR134.Margin (B.K r j) (B.m r) (2*B.n r) q z) ∧
      ∃ D : Slabs ι (B.size r j) (B.m r) (B.n r), Controls D (B.K r j) μ G J ε := by
  refine ((spectral ε hp).and_eventually (joint ε hp tiny)).mono ?_
  rintro r ⟨⟨z,tail,margin⟩,data⟩
  exact (data.and_eventually margin).mono fun j hj =>
    ⟨trace_nonzero hj.2, ⟨z,tail,hj.2⟩, hj.1⟩

theorem source_rows (spectral : FrequentMargin B F q) (joint : Joint B F μ G J)
    (ε : ℝ) (hp : 0 < ε) (tiny : ε ≤ 1) :
    Nonempty (SourceRow ι μ G (meanBound G) (pairBound J) ε q) := by
  obtain ⟨r,hr⟩ := (joint_choices spectral joint hp tiny).exists
  obtain ⟨j,_,⟨z,tail,h⟩,D,obs⟩ := hr.exists
  exact row_from_margin D h tail tiny obs

variable [Fintype ι]

/-- Centering uses the same limiting one-point function at both shifts. -/
def Centered (μ : ι → ℂ) (G : ι → ι → Bool → ℂ) (q : ℝ) : Prop :=
  ∀ c : ι → ℂ, let A := ∑ a, c a * μ a
               let H := fun u => ∑ a, ∑ b, star (c a) * c b * G a b u
               (H true).re - ‖A‖^2 ≤ q^2 * ((H false).re - ‖A‖^2)

theorem centered_of_margin (spectral : FrequentMargin B F q) (joint : Joint B F μ G J) :
    Centered μ G q :=
  limit_from_rows μ G (meanBound G) (pairBound J) q (source_rows spectral joint)

#print axioms joint_of_close
#print axioms joint_choices
#print axioms source_rows
#print axioms centered_of_margin
end YMR134S
end
