import JointPage
import TensionAll
import LoopPage
/-!
# YM-R110ye: the joint statement, checked against the older ones and against empty reasons

From the pages alone, without the proof of the theorem:

* `coupling_low`: the two bounds of the coupling contain the lower bound of the older pages;
* `joint_tension`, `joint_loops`, `jointPi_all`: the joint statement implies `TheoremStringTensionAll` (YM-R110yb) and `TheoremAreaLaw`
  (YM-R110yc);
* `limit_level`: the limit has a level above the lowest one, at an energy between `a` and `b`, in both sectors and on every circle of
  6, 7, 8, … units;
* `fluxLimit_unique`: the energy of the flux in the limit is one number for each circle;
* `limit_slope`: the string tension `s` of the limit is the energy of the flux per length of the circle, for long circles;
* `limit_flux_grows`: in the limit the energy of the flux is not bounded in the length of the circle.
-/
set_option autoImplicit false
noncomputable section
namespace OnePage
open Filter Topology MeasureTheory

/-- `l ≠ 0` on every lattice with a string tension. -/
theorem OnLattice.side {a b : ℝ} {l : ℕ} {β σ : ℝ} {μ : Measure ZField} (h : OnLattice a b l β σ μ) : (0:ℝ) < (l : ℝ) ^ 2 :=
  pow_pos (Nat.cast_pos.2 (tensionBox_side h.flux)) 2

/-- The two bounds of the coupling contain the lower bound with `13/36` of the older pages, because `13/36 < 11 / (3 π²) - 10⁻⁶`. -/
theorem coupling_low {b β : ℝ} {N d : ℕ} (hd : 3 ^ N ≤ d) (h : |β - b - 11 / (3 * Real.pi ^ 2) * Real.log d| ≤ Real.log d / 10 ^ 6) :
    b + 13 / 36 * Real.log d ≤ β := by
  have p2 : Real.pi ^ 2 < 10 := by nlinarith [Real.pi_lt_d2, Real.pi_gt_three]
  have p4 : (11 : ℝ) / 30 ≤ 11 / (3 * Real.pi ^ 2) := by
    rw [div_le_div_iff₀ (by norm_num) (by positivity)]
    linarith
  have d1 : (1 : ℝ) ≤ d := by exact_mod_cast (Nat.one_le_pow N 3 (by norm_num)).trans hd
  have h3 : 0 ≤ Real.log (d : ℝ) := Real.log_nonneg d1
  have h4 := mul_le_mul_of_nonneg_right p4 h3
  have h5 := (abs_le.1 h).1
  linarith

/-- The joint statement contains the one about the string tension on all lattices. -/
theorem joint_tension {a b u D : ℝ} (hu : u ≤ 1 / 2000) (h : TheoremJoint a b u D) : TheoremStringTensionAll := by
  obtain ⟨C, k, H⟩ := h
  refine ⟨C, k, fun β₀ => ?_⟩
  obtain ⟨P, d, β, σ, μ, ⟨k1, k2, k3, k4, k5, k6, k7⟩, h2, h3, ⟨s, hs, h4⟩, -⟩ := H β₀
  refine ⟨P, d, β, ⟨k1, k2, k3, k4, k5, fun N => coupling_low (k5 N) (k6 N), k7⟩, fun N => (h2 N).box, s, hs,
    fun N => ⟨σ N, ?_, ?_, (h2 N).flux⟩⟩
  · rw [div_le_iff₀ (h2 N).side]
    exact h4 N
  · rw [← div_div, le_div_iff₀ (h2 N).side]
    exact (h3 N).trans hu

/-- The joint statement contains the area law for Wilson loops on all lattices. -/
theorem joint_loops {a b u D : ℝ} (hu : u ≤ 1 / 2000) (h : TheoremJoint a b u D) : TheoremAreaLaw := by
  obtain ⟨C, k, H⟩ := h
  refine ⟨C, k, fun β₀ => ?_⟩
  obtain ⟨P, d, β, σ, μ, ⟨k1, k2, k3, k4, k5, k6, k7⟩, h2, h3, ⟨s, hs, h4⟩, -⟩ := H β₀
  refine ⟨P, d, β, ⟨k1, k2, k3, k4, k5, fun N => coupling_low (k5 N) (k6 N), k7⟩, fun N => (h2 N).box, s, hs,
    fun N => ⟨σ N, μ N, ?_, ?_, (h2 N).flux, (h2 N).plane, (h2 N).loops⟩⟩
  · rw [div_le_iff₀ (h2 N).side]
    exact h4 N
  · rw [← div_div, le_div_iff₀ (h2 N).side]
    exact (h3 N).trans hu

/-- The final statement contains the two earlier ones. -/
theorem jointPi_all (h : TheoremJointPi) : TheoremStringTensionAll ∧ TheoremAreaLaw := by
  obtain ⟨D, H⟩ := h
  exact ⟨joint_tension le_rfl (H (1/2000) (by norm_num)), joint_loops le_rfl (H (1/2000) (by norm_num))⟩

/-- **The limit is not empty**: in both sectors and on every circle of 6, 7, 8, … units there is a limit of the spectra, and its first level
above the lowest one is between `a` and `b`. -/
theorem limit_level {a b : ℝ} {l : ℕ → ℕ} {β σ : ℕ → ℝ} {s : ℝ} {e : ℕ → ℝ} (h : InTheLimit a b l β σ s e) {ε : ℝ} (hε : ε = 1 ∨ ε = -1)
    {j : ℕ} (hj : 6 ≤ j) : ∃ r : ℕ → ℝ, LimitAt l β ε j r ∧ 0 < r 0 ∧ a ≤ -Real.log (r 0) ∧ -Real.log (r 0) ≤ b := by
  obtain ⟨-, r, hr⟩ := h.spectrum ε hε j hj
  obtain ⟨h1, h2⟩ := h.first ε hε j hj r hr
  have r0 : 0 < r 0 := (Real.exp_pos _).trans_le h1
  refine ⟨r, hr, r0, ?_, ?_⟩
  · have := (Real.log_le_iff_le_exp r0).2 h2
    linarith
  · have := (Real.le_log_iff_exp_le r0).2 h1
    linarith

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

/-- **The string tension of the limit is the energy of the flux per length**: `e j / j → s` for `j → ∞`. -/
theorem limit_slope {a b : ℝ} {l : ℕ → ℕ} {β σ : ℕ → ℝ} {s : ℝ} {e : ℕ → ℝ} (h : InTheLimit a b l β σ s e) :
    Tendsto (fun j : ℕ => e j / j) atTop (𝓝 s) := by
  have lim : Tendsto (fun j : ℕ => (11 / 8 / j : ℝ)) atTop (𝓝 0) := tendsto_const_div_atTop_nhds_zero_nat _
  refine tendsto_iff_norm_sub_tendsto_zero.2 (squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) ?_ lim)
  filter_upwards [eventually_ge_atTop 6] with j hj
  have j1 : (1:ℝ) ≤ j := by exact_mod_cast (by omega : 1 ≤ j)
  have h1 := (h.linear j hj).trans (flux_err j hj)
  rw [Real.norm_eq_abs, show e j / j - s = (e j - s * j) / j by field_simp, abs_div, abs_of_pos (by linarith : (0:ℝ) < j)]
  exact (div_le_self (abs_nonneg _) j1).trans h1

/-- **In the limit the energy of the flux grows without a bound** with the length of the circle. -/
theorem limit_flux_grows {a b : ℝ} {l : ℕ → ℕ} {β σ : ℕ → ℝ} {s : ℝ} {e : ℕ → ℝ} (s0 : 0 < s) (h : InTheLimit a b l β σ s e) (M : ℝ) :
    ∃ j₀ : ℕ, ∀ j : ℕ, j₀ ≤ j → ∀ e' : ℝ, FluxLimit l β j e' → M ≤ e' := by
  obtain ⟨n, hn⟩ := exists_nat_ge ((M + 2) / s)
  refine ⟨max 6 n, fun j hj e' h' => ?_⟩
  have j6 : 6 ≤ j := (le_max_left _ _).trans hj
  have jn : (n:ℝ) ≤ j := by exact_mod_cast (le_max_right _ _).trans hj
  have j1 : (1:ℝ) ≤ j := by exact_mod_cast (by omega : 1 ≤ j)
  rw [← fluxLimit_unique h.spectrum j6 (h.flux j j6) h']
  have a1 := (abs_le.1 ((h.linear j j6).trans (flux_err j j6))).1
  have a2 : (11 / 8 / j : ℝ) ≤ 2 := by rw [div_le_iff₀ (by linarith)]; linarith
  have a3 : M + 2 ≤ s * j := by
    have := (div_le_iff₀ s0).1 (hn.trans jn)
    linarith
  linarith

end OnePage
#print axioms OnePage.coupling_low
#print axioms OnePage.joint_tension
#print axioms OnePage.joint_loops
#print axioms OnePage.jointPi_all
#print axioms OnePage.limit_level
#print axioms OnePage.fluxLimit_unique
#print axioms OnePage.limit_slope
#print axioms OnePage.limit_flux_grows
