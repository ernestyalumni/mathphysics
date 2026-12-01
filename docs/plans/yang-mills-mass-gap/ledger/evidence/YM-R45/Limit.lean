import Coherent

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.FiniteTransfer
open Filter Finset Matrix
open scoped Topology BigOperators ComplexOrder
variable {Γ α : Type*} [Fintype α]

/-- A fixed upper bound for the normalized reflected periodic moment, and
convergence of its corresponding first moment. -/
def VarianceControl (F : Filter Γ) (u : Γ → ℝ) (v : Γ → ℂ) (x : ℂ) : Prop :=
  ∃ p : Γ → ℂ, ∃ B : ℝ, Tendsto p F (𝓝 x) ∧
    ∀ᶠ i in F, ‖v i-p i‖^2 ≤ u i*B

theorem normalized_error (Z u J B : ℝ) (p v : ℂ) (zp : 0<Z) (up : 0≤u)
    (var : Z*‖p-v‖^2 ≤ u*(J-Z*‖p‖^2)) (bound : J/Z≤B) :
    ‖v-p‖^2 ≤ u*B := by
  rw [norm_sub_rev]
  apply (le_of_mul_le_mul_left _ zp)
  have hJ := (div_le_iff₀ zp).mp bound
  nlinarith [mul_le_mul_of_nonneg_left hJ up,mul_nonneg (mul_nonneg up zp.le) (sq_nonneg ‖p‖)]

theorem vacuum_limit_of_control {F : Filter Γ} {u : Γ → ℝ} {v : Γ → ℂ} {x : ℂ}
    (hu : Tendsto u F (𝓝 0)) (ctl : VarianceControl F u v x) : Tendsto v F (𝓝 x) := by
  obtain ⟨p,B,lim,err⟩ := ctl
  have ub : Tendsto (fun i => u i*B) F (𝓝 0) := by simpa using hu.mul_const B
  have sq : Tendsto (fun i => ‖v i-p i‖^2) F (𝓝 0) :=
    squeeze_zero' (Eventually.of_forall fun _ => sq_nonneg _) err ub
  have root := Real.continuous_sqrt.continuousAt.tendsto.comp sq
  have nm : Tendsto (fun i => ‖v i-p i‖) F (𝓝 0) := by simpa [Function.comp_def] using root
  have z : Tendsto (fun i => v i-p i) F (𝓝 0) := tendsto_zero_iff_norm_tendsto_zero.mpr nm
  simpa using z.add lim

/-- Dimension, top index and matrix representatives may all depend on the
regulator. All limiting data are scalar periodic first and reflected moments. -/
theorem joint_limit_gap {F : Filter Γ} [F.NeBot] (dim : Γ → ℕ)
    (D : ∀ i, α → Mat (Fin (dim i))) (w : ∀ i, Fin (dim i) → ℝ) (o : ∀ i, Fin (dim i))
    (t : Γ → ℕ) (q : ℝ) (u : Γ → ℝ) (hu : Tendsto u F (𝓝 0))
    (gate : ∀ᶠ i in F, w i (o i)=1 ∧ (∀ j, 0≤w i j) ∧ ∀ j, j≠o i → (w i j)^(t i)≤q)
    (mean : α → ℂ) (zero shift : α → α → ℂ)
    (mctl : ∀ a, VarianceControl F u (fun i => D i a (o i) (o i)) (mean a))
    (zctl : ∀ a b, VarianceControl F u (fun i => groundPair (w i) (o i) 0 (D i a) (D i b)) (zero a b))
    (sctl : ∀ a b, VarianceControl F u (fun i => groundPair (w i) (o i) (2*t i) (D i a) (D i b)) (shift a b))
    (c : α → ℂ) :
    let B := ∑ a, c a*mean a
    let G := fun A : α → α → ℂ => ∑ a,∑ b, star (c a)*c b*A a b
    (G shift).re-‖B‖^2 ≤ q^2*((G zero).re-‖B‖^2) := by
  intro B G
  let amp (i : Γ) := ∑ a, c a * D i a (o i) (o i)
  let gram (s : Γ → ℕ) (i : Γ) := ∑ a,∑ b, star (c a)*c b*groundPair (w i) (o i) (s i) (D i a) (D i b)
  have ml : Tendsto amp F (𝓝 B) := tendsto_finsetSum _ fun a _ =>
    tendsto_const_nhds.mul (vacuum_limit_of_control hu (mctl a))
  have gconv (s : Γ → ℕ) (A : α → α → ℂ)
      (ctl : ∀ a b, VarianceControl F u (fun i => groundPair (w i) (o i) (s i) (D i a) (D i b)) (A a b)) :
      Tendsto (fun i => (gram s i).re) F (𝓝 (G A).re) := by
    have h : Tendsto (gram s) F (𝓝 (G A)) := tendsto_finsetSum _ fun a _ =>
      tendsto_finsetSum _ fun b _ => tendsto_const_nhds.mul (vacuum_limit_of_control hu (ctl a b))
    exact Complex.continuous_re.continuousAt.tendsto.comp h
  have z := gconv (fun _ => 0) zero zctl
  have h := gconv (fun i => 2*t i) shift sctl
  apply le_of_tendsto_of_tendsto (h.sub (ml.norm.pow 2)) (tendsto_const_nhds.mul (z.sub (ml.norm.pow 2)))
  filter_upwards [gate] with i gi
  exact coherent_ground_gap c (D i) (w i) (o i) gi.1 gi.2.1 (t i) q gi.2.2

#print axioms normalized_error
#print axioms vacuum_limit_of_control
#print axioms joint_limit_gap
end YM.Independent.FiniteTransfer
end
