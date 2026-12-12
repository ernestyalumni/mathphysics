import ReturnHeat

/-!
The words can be drawn from any alphabet. Fixing one finite support
fixes the common width and offset before taking limits. Distinct finite
supports need no common width, reflection gap or fourth moment bound.
-/
set_option autoImplicit false
set_option maxHeartbeats 1500000
noncomputable section
namespace YMR134S

open Filter YM YM.GraphWilson
open scoped Topology BigOperators Classical

variable {Γ α : Type*} {F : Filter Γ} {H : Gauge}
  {β : Γ → ℝ} {n M P : Γ → ℕ} {L : ℕ}
  {μ : α → ℂ} {G : α → α → Bool → ℂ}

def sourceVac (μ : α → ℂ) (c : α →₀ ℂ) : ℂ := c.sum fun i x => x * μ i
def sourceHeat (G : α → α → Bool → ℂ) (c : α →₀ ℂ) (z : Bool) : ℂ :=
  c.sum fun i x => c.sum fun j y => star x * y * G i j z

theorem support_vac (μ : α → ℂ) (c : α →₀ ℂ) :
    (∑ i : c.support, c i.val * μ i.val) = sourceVac μ c :=
  Finset.sum_coe_sort c.support (fun i => c i * μ i)

theorem support_heat (G : α → α → Bool → ℂ) (c : α →₀ ℂ) (z : Bool) :
    (∑ i : c.support, ∑ j : c.support, star (c i.val) * c j.val * G i.val j.val z) =
      sourceHeat G c z := by
  unfold sourceHeat Finsupp.sum
  rw [← Finset.sum_coe_sort c.support]
  apply Finset.sum_congr rfl
  intro i _
  exact Finset.sum_coe_sort c.support (fun j => star (c i.val) * c j * G i.val j z)

/-- All choices concerning moments may depend on the finite set of
letters. The regulator, quadrature and basis are common to that set. -/
def FiniteHaar (F : Filter Γ) (H : Gauge) (β : Γ → ℝ) (n M P : Γ → ℕ)
    (L : ℕ) (μ : α → ℂ) (G : α → α → Bool → ℂ) : Prop :=
  ∀ I : Finset α, ∃ a k : ℕ, a < k ∧ ∃ J : I → I → Bool → ℝ,
    HaarData F H β n M P a k L (fun i : I => μ i.val)
      (fun i j : I => G i.val j.val) J

theorem finite_support_wilson_heat (hL : 0 < L) (hM : Tendsto M F atTop)
    (hP : Tendsto P F atTop) (period : ∀ᶠ r in F, 2 * n r = P r * M r)
    (seed : RawSeed F H β (fun r => L*M r))
    (data : FiniteHaar F H β n M P L μ G) (c : α →₀ ℂ) :
    (sourceHeat G c true).re - ‖sourceVac μ c‖^2 ≤
      (99/100:ℝ)^2 * ((sourceHeat G c false).re - ‖sourceVac μ c‖^2) := by
  obtain ⟨a,k,hk,J,words⟩ := data c.support
  have bound := returning_wilson_heat hL hk hM hP period seed words
    (fun i : c.support => c i.val)
  dsimp only at bound
  rwa [support_heat,support_heat,support_vac] at bound

#print axioms support_vac
#print axioms support_heat
#print axioms finite_support_wilson_heat
end YMR134S
end
