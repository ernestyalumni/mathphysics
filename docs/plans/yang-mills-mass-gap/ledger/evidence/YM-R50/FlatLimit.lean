import Coarse
import Mathlib.Topology.Algebra.Order.Field
import Mathlib.Analysis.SpecialFunctions.Pow.Continuity

set_option autoImplicit false
set_option format.width 200
noncomputable section
namespace YM.Independent.CoarsePurity
open Filter Finset
open scoped Topology BigOperators

/-- A free sign action on an unreduced triple, followed by global Weyl
inversion. At most one nonidentity sign can fix the quotient point. -/
theorem quotient_stabilizer {G X : Type*} [DecidableEq G] (id : G)
    (act : G → X) (free : Function.Injective act) (inv : X → X) (s : Finset G)
    (fixed : ∀ g∈s, act g=act id ∨ act g=inv (act id)) : s.card≤2 := by
  classical
  by_cases h : ∃ g, act g=inv (act id)
  · obtain ⟨v,hv⟩ := h
    have sub : s⊆{id,v} := by
      intro g hg
      rcases fixed g hg with l|r
      · simp [free l]
      · simp [free (r.trans hv.symm)]
    exact (Finset.card_le_card sub).trans Finset.card_le_two
  · have sub : s⊆{id} := by
      intro g hg
      rcases fixed g hg with l|r
      · simp [free l]
      · exact False.elim (h ⟨g,r⟩)
    exact (Finset.card_le_card sub).trans (by simp)

def coarse {I : Type*} [Fintype I] (p : I → I → ℝ) : ℝ :=
  ∑ i,∑ k,(∑ j,Real.sqrt (p i j)*Real.sqrt (p k j))^2

/-- Weak convergence on a finite continuity partition gives the entrywise
hypothesis. The bound depends only on the heaviest limiting cell. -/
theorem partition_limit {Γ I : Type*} [Fintype I] [DecidableEq I] {F : Filter Γ}
    (p : Γ → I → I → ℝ) (m : I → ℝ) (pos : ∀ i,0≤m i)
    (lim : ∀ i j,Tendsto (fun γ => p γ i j) F (𝓝 (if i=j then m i else 0))) :
    Tendsto (fun γ => coarse (p γ)) F (𝓝 (∑ i,m i^2)) := by
  let E := fun i j : I => if i=j then m i else 0
  have h : Tendsto (fun γ => coarse (p γ)) F (𝓝 (coarse E)) :=
    tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun k _ => (tendsto_finsetSum _ fun j _ =>
      (Real.continuous_sqrt.continuousAt.tendsto.comp (lim i j)).mul
        (Real.continuous_sqrt.continuousAt.tendsto.comp (lim k j))).pow 2
  have diag (i k : I) : (∑ j,Real.sqrt (E i j)*Real.sqrt (E k j)) =
      if i=k then m i else 0 := by
    rw [Finset.sum_eq_single i]
    · by_cases hg : i=k
      · subst k
        simp [E,Real.mul_self_sqrt (pos i)]
      · simp [E,hg,Ne.symm hg]
    · intro j _ hji
      simp [E,Ne.symm hji]
    · simp
  have endval : coarse E=∑ i,m i^2 := by
    unfold coarse
    simp_rw [diag]
    apply Finset.sum_congr rfl
    intro i _
    rw [Finset.sum_eq_single i]
    · simp
    · intro j _ hg
      simp [Ne.symm hg]
    · simp
  simpa only [endval] using h

theorem limit_purity_cap {Γ I : Type*} [Fintype I] [DecidableEq I] {F : Filter Γ} [F.NeBot]
    (p : Γ → I → I → ℝ) (m : I → ℝ) (pos : ∀ i,0≤m i) (norm : ∑ i,m i=1)
    (c : ℝ) (cap : ∀ i,m i≤c)
    (lim : ∀ i j,Tendsto (fun γ => p γ i j) F (𝓝 (if i=j then m i else 0)))
    (P : Γ → ℝ) (v : ℝ) (hP : Tendsto P F (𝓝 v)) (upper : ∀ᶠ γ in F, P γ≤coarse (p γ)) : v≤c := by
  have h := le_of_tendsto_of_tendsto hP (partition_limit p m pos lim) upper
  apply h.trans
  calc
    (∑ i,m i^2) ≤ ∑ i,c*m i := by
      apply Finset.sum_le_sum
      intro i _
      simpa [sq] using mul_le_mul_of_nonneg_right (cap i) (pos i)
    _ = c := by rw [←Finset.mul_sum,norm,mul_one]

#print axioms quotient_stabilizer
#print axioms partition_limit
#print axioms limit_purity_cap
end YM.Independent.CoarsePurity
end
