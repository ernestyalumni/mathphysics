import YM.Wilson.Law

set_option autoImplicit false
noncomputable section
namespace YM.Wilson.Slab
open MeasureTheory Lattice
open scoped BigOperators
variable {G : Gauge} {n : Side}

def spatial (a : Axis) (p : Face (Per n)) : Prop := p.2.val.1 ≠ a ∧ p.2.val.2 ≠ a

def energyAt (a : Axis) (t : Per n) (keep : Face (Per n) → Prop) (U : Config G n) : ℝ := by
  classical
  exact ∑ p : Face (Per n), if p.1 a = t ∧ keep p then G.price (faceValue U p) else 0

def sliceEnergy (a : Axis) (t : Per n) (U : Config G n) : ℝ :=
  energyAt a t (fun p => ¬spatial a p) U +
  energyAt a t (spatial a) U / 2 + energyAt a (t+1) (spatial a) U / 2

theorem sum_by_time (a : Axis) (keep : Face (Per n) → Prop) [DecidablePred keep] (U : Config G n) :
    (∑ t, energyAt a t keep U) =
    ∑ p : Face (Per n), (if keep p then G.price (faceValue U p) else 0) := by
  classical
  unfold energyAt
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro p _
  by_cases h : keep p <;> simp [h]

theorem sum_sliceEnergy (a : Axis) (U : Config G n) :
    ∑ t, sliceEnergy a t U = energy U := by
  classical
  simp only [sliceEnergy,Finset.sum_add_distrib,←Finset.sum_div]
  have shift := Equiv.sum_comp (Equiv.addRight (1 : Per n)) (fun t => energyAt a t (spatial a) U)
  change (∑ t, energyAt a (t+1) (spatial a) U) = _ at shift
  rw [shift, sum_by_time, sum_by_time]
  rw [show ∀ x y : ℝ, x + y/2 + y/2 = x+y by intros; ring,
      ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro p _
  by_cases h : spatial a p <;> simp [h]

theorem bare_product (β : ℝ) (a : Axis) (U : Config G n) :
    bare β U = ∏ t, Real.exp (-β * sliceEnergy a t U) := by
  rw [bare, ← sum_sliceEnergy a U, Finset.mul_sum, Real.exp_sum]

theorem moment_product (β : ℝ) (a : Axis) (f : Config G n → ℂ)
    (hf : Integrable f (law G n β)) :
    moment β f = (partition G n β : ℂ)⁻¹ *
      ∫ U, ((∏ t, Real.exp (-β * sliceEnergy a t U) : ℝ) : ℂ) * f U ∂(prior G n) := by
  rw [moment_formula β f hf]
  simp_rw [bare_product β a]

lemma face_edges (U : Config G n) (x : Site n) (p : PlaqAxes) :
    faceValue U (x,p) = U (x,p.val.1) * (U (x+step p.val.1,p.val.2) *
      ((U (x+step p.val.2,p.val.1))⁻¹ * (U (x,p.val.2))⁻¹)) := by
  simp only [faceValue,square,travel,Step.pos_read,Step.neg_read,Step.vec_pos,Step.vec_neg,mul_one]
  congr 3 <;> congr 1 <;> congr 1 <;> abel

/-- Precisely the potentially used links of a full slab of one time step.
Temporal links starting at t+1 belong to the following step. -/
def needed (a : Axis) (t : Per n) (e : Edge (Site n)) : Prop :=
  e.1 a = t ∨ (e.2 ≠ a ∧ e.1 a = t+1)

lemma base_face_local (a : Axis) (t : Per n) (U V : Config G n)
    (agree : ∀ e, needed a t e → U e = V e)
    {x : Site n} (hx : x a = t) (p : PlaqAxes) :
    faceValue U (x,p) = faceValue V (x,p) := by
  have next (i j : Axis) (h : i ≠ j) : needed a t (x+step i,j) := by
    by_cases e : i=a
    · subst i
      exact Or.inr ⟨h.symm,by simp [hx]⟩
    · exact Or.inl (by simp [hx,Ne.symm e])
  rw [face_edges,face_edges,agree _ (Or.inl hx),agree _ (next _ _ p.property.ne),
      agree _ (next _ _ p.property.ne.symm),agree _ (Or.inl hx)]

lemma upper_spatial_face_local (a : Axis) (t : Per n) (U V : Config G n)
    (agree : ∀ e, needed a t e → U e = V e)
    {x : Site n} (hx : x a = t+1) (p : PlaqAxes) (hp : spatial a (x,p)) :
    faceValue U (x,p) = faceValue V (x,p) := by
  have use (i j : Axis) (hi : i ≠ a) (hj : j ≠ a) : needed a t (x+step i,j) :=
    Or.inr ⟨hj, by simp [hx,Ne.symm hi]⟩
  rw [face_edges,face_edges,agree _ (Or.inr ⟨hp.1,hx⟩),agree _ (use _ _ hp.1 hp.2),
      agree _ (use _ _ hp.2 hp.1),agree _ (Or.inr ⟨hp.2,hx⟩)]

theorem slice_local (a : Axis) (t : Per n) (U V : Config G n)
    (agree : ∀ e, needed a t e → U e = V e) :
    sliceEnergy a t U = sliceEnergy a t V := by
  classical
  have compare {s : Per n} {k : Face (Per n) → Prop}
      (h : ∀ p : Face (Per n), p.1 a = s → k p → faceValue U p = faceValue V p) :
      energyAt a s k U = energyAt a s k V := by
    apply Finset.sum_congr rfl
    intro p _
    by_cases hp : p.1 a = s ∧ k p
    · simp only [hp,h p hp.1 hp.2]
    · simp [hp]
  have base (k : Face (Per n) → Prop) : energyAt a t k U = energyAt a t k V :=
    compare fun p h _ => base_face_local a t U V agree h p.2
  unfold sliceEnergy
  rw [base,base,compare (fun p h hp => upper_spatial_face_local a t U V agree h p.2 hp)]

#print axioms sum_by_time
#print axioms sum_sliceEnergy
#print axioms bare_product
#print axioms moment_product
#print axioms face_edges
#print axioms base_face_local
#print axioms upper_spatial_face_local
#print axioms slice_local
end YM.Wilson.Slab
end
