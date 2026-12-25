import JointPage
import TensionAll
import LoopPage
/-!
# YM-R110ye: the joint statement, checked against the older ones and against empty reasons

From the pages alone, without the proof of the theorem:

* `joint_circles`, `joint_tension`, `joint_loops`: `TheoremJoint` implies `TheoremCircles` (YM-R110ya), `TheoremStringTensionAll` (YM-R110yb) and
  `TheoremAreaLaw` (YM-R110yc);  `jointPi_all`: the final statement `TheoremJointPi` implies all three;
* `fluxLimit_unique`: the energy of the flux in the limit is one number for each circle;
* `limit_tension_unique`: the string tension `s` of the limit is one number;
* `limit_flux_grows`: in the limit the energy of the flux is not bounded in the length of the circle.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology

/-- The joint statement contains the one about the lowest mass on all long circles. -/
theorem joint_circles {c : ℕ} {a b u D : ℝ} (h : TheoremJoint c a b u D) : TheoremCircles c a b := by
  obtain ⟨C, k, H⟩ := h
  refine ⟨C, k, fun β₀ => ?_⟩
  obtain ⟨P, d, β, ⟨h1, h2, h3, h4, h5, h6, h7⟩, ⟨g1, g2, -⟩, -⟩ := H β₀
  exact ⟨P, d, β, h1, h2, h3, h4, h5, h6, h7, fun N => ⟨g1 N, fun y hy => g2 N y hy⟩⟩

/-- The joint statement contains the one about the string tension on all lattices. -/
theorem joint_tension {c : ℕ} {a b u D : ℝ} (hu : u ≤ 1 / 2000) (h : TheoremJoint c a b u D) : TheoremStringTensionAll := by
  obtain ⟨C, k, H⟩ := h
  refine ⟨C, k, fun β₀ => ?_⟩
  obtain ⟨P, d, β, h1, ⟨g1, -, ⟨s, hs, g3⟩, -⟩, -⟩ := H β₀
  refine ⟨P, d, β, h1, g1, s, hs, fun N => ?_⟩
  obtain ⟨σ, μ, q1, q2, q3, -⟩ := g3 N
  refine ⟨σ, q1, q2.trans ?_, q3⟩
  rw [← div_div]
  exact div_le_div_of_nonneg_right hu (sq_nonneg _)

/-- The joint statement contains the area law for Wilson loops on all lattices. -/
theorem joint_loops {c : ℕ} {a b u D : ℝ} (hu : u ≤ 1 / 2000) (h : TheoremJoint c a b u D) : TheoremAreaLaw := by
  obtain ⟨C, k, H⟩ := h
  refine ⟨C, k, fun β₀ => ?_⟩
  obtain ⟨P, d, β, h1, ⟨g1, -, ⟨s, hs, g3⟩, -⟩, -⟩ := H β₀
  refine ⟨P, d, β, h1, g1, s, hs, fun N => ?_⟩
  obtain ⟨σ, μ, q1, q2, q3, q4, q5⟩ := g3 N
  refine ⟨σ, μ, q1, q2.trans ?_, q3, q4, q5⟩
  rw [← div_div]
  exact div_le_div_of_nonneg_right hu (sq_nonneg _)

/-- The final statement contains the earlier ones. -/
theorem jointPi_all (h : TheoremJointPi) : TheoremCirclesPi ∧ TheoremStringTensionAll ∧ TheoremAreaLaw := by
  obtain ⟨D, H⟩ := h
  refine ⟨fun η hη => ?_, ?_⟩
  · obtain ⟨c, hc⟩ := H η hη
    exact ⟨c, joint_circles hc⟩
  · obtain ⟨c, hc⟩ := H (1/2000) (by norm_num)
    exact ⟨joint_tension le_rfl hc, joint_loops le_rfl hc⟩

/-- **The energy of the flux in the limit is one number**, because the spectra exist on every lattice. -/
theorem fluxLimit_unique {l : ℕ → ℕ} {β : ℕ → ℝ} {j : ℕ} {e e' : ℝ} (hs : SpectrumLimit l β) (hj : 6 ≤ j) (h : FluxLimit l β j e)
    (h' : FluxLimit l β j e') : e = e' := by
  obtain ⟨⟨ι₀, a₀, t₀, r0⟩, -⟩ := hs 1 (Or.inl rfl) j hj
  obtain ⟨⟨ι₁, a₁, t₁, r1⟩, -⟩ := hs (-1) (Or.inr rfl) j hj
  exact tendsto_nhds_unique (h ι₀ ι₁ a₀ t₀ a₁ t₁ r0 r1) (h' ι₀ ι₁ a₀ t₀ a₁ t₁ r0 r1)

/-- The error of the linear law is at most `(11/8) / j`. -/
theorem flux_err (j : ℕ) (hj : 6 ≤ j) : 11 / 8 * Real.exp (-(j : ℝ)) / j ≤ 11 / 8 / j := by
  have j0 : (0:ℝ) < j := by exact_mod_cast (by omega : 0 < j)
  have h : Real.exp (-(j:ℝ)) ≤ 1 := Real.exp_le_one_iff.2 (by linarith)
  exact div_le_div_of_nonneg_right (by linarith) j0.le

/-- **The string tension of the limit is one number.** -/
theorem limit_tension_unique {l : ℕ → ℕ} {β : ℕ → ℝ} (hs : SpectrumLimit l β) {s s' : ℝ} {e e' : ℕ → ℝ}
    (h : ∀ j : ℕ, 6 ≤ j → FluxLimit l β j (e j) ∧ |e j - s * j| ≤ 11 / 8 * Real.exp (-(j : ℝ)) / j)
    (h' : ∀ j : ℕ, 6 ≤ j → FluxLimit l β j (e' j) ∧ |e' j - s' * j| ≤ 11 / 8 * Real.exp (-(j : ℝ)) / j) : s = s' := by
  have key : ∀ j : ℕ, 6 ≤ j → |s - s'| ≤ 11 / 4 / j := fun j hj => by
    have j1 : (1:ℝ) ≤ j := by exact_mod_cast (by omega : 1 ≤ j)
    have ee : e j = e' j := fluxLimit_unique hs hj (h j hj).1 (h' j hj).1
    have a1 := abs_le.1 ((h j hj).2.trans (flux_err j hj))
    have a2 := abs_le.1 ((h' j hj).2.trans (flux_err j hj))
    rw [ee] at a1
    have b1 : |(s - s') * j| ≤ 11 / 4 / j := by
      have e3 : (11 / 4 / j : ℝ) = 11 / 8 / j + 11 / 8 / j := by ring
      rw [e3, abs_le, sub_mul]
      exact ⟨by linarith [a1.1, a1.2, a2.1, a2.2], by linarith [a1.1, a1.2, a2.1, a2.2]⟩
    refine le_trans ?_ b1
    rw [abs_mul, abs_of_nonneg (by linarith : (0:ℝ) ≤ j)]
    exact le_mul_of_one_le_right (abs_nonneg _) j1
  have lim : Tendsto (fun j : ℕ => (11 / 4 / j : ℝ)) atTop (𝓝 0) := tendsto_const_div_atTop_nhds_zero_nat _
  have h0 : |s - s'| ≤ 0 := ge_of_tendsto lim ((eventually_ge_atTop 6).mono fun j hj => key j hj)
  exact sub_eq_zero.1 (abs_eq_zero.1 (le_antisymm h0 (abs_nonneg _)))

/-- **In the limit the energy of the flux grows without a bound** with the length of the circle. -/
theorem limit_flux_grows {c : ℕ} {a b u S : ℝ} {l : ℕ → ℕ} {β : ℕ → ℝ} (h : InTheLimit c a b u S l β) (M : ℝ) :
    ∃ j₀ : ℕ, ∀ j : ℕ, j₀ ≤ j → ∀ e : ℝ, FluxLimit l β j e → M ≤ e := by
  obtain ⟨hs, -, s, e, s0, -, -, he⟩ := h
  obtain ⟨n, hn⟩ := exists_nat_ge ((M + 2) / s)
  refine ⟨max 6 n, fun j hj e' h' => ?_⟩
  have j6 : 6 ≤ j := (le_max_left _ _).trans hj
  have jn : (n:ℝ) ≤ j := by exact_mod_cast (le_max_right _ _).trans hj
  have j1 : (1:ℝ) ≤ j := by exact_mod_cast (by omega : 1 ≤ j)
  rw [← fluxLimit_unique hs j6 (he j j6).1 h']
  have a1 := (abs_le.1 ((he j j6).2.trans (flux_err j j6))).1
  have a2 : (11 / 8 / j : ℝ) ≤ 2 := by rw [div_le_iff₀ (by linarith)]; linarith
  have a3 : M + 2 ≤ s * j := by
    have := (div_le_iff₀ s0).1 (hn.trans jn)
    linarith
  linarith

end OnePage
#print axioms OnePage.joint_circles
#print axioms OnePage.joint_tension
#print axioms OnePage.joint_loops
#print axioms OnePage.jointPi_all
#print axioms OnePage.fluxLimit_unique
#print axioms OnePage.limit_tension_unique
#print axioms OnePage.limit_flux_grows
