import LiftFactor

/-! YM-R68fix check: probes of `R68fix.density_lift_pow` (author file `../YM-R68fix/LiftFactor.lean`).

1. The elaborated statements and definitions are printed, so the statement can be read as the
   kernel sees it.
2. `degree_mul`: the exponent `degree hc` is the index of the cover, `c^4 * degree = c'^4`.
3. `usesMin_one`, `lift_pow_at_one`: the hypothesis of `density_lift_pow` is satisfiable. At the
   trivial fine configuration every coarse site is on the minimizing branch, for every step data,
   so the theorem has a non-vacuous instance. -/

set_option autoImplicit false
noncomputable section
namespace R68fixCheck
open YM YM.RG YM.Lattice YM.Wilson R68fix

variable {G : Gauge}

/-- The exponent of the lift identity is the index of the cover. -/
theorem degree_mul {m n : Side} (h : n.val ∣ m.val) : n.val ^ 4 * degree h = m.val ^ 4 := by
  classical
  have hc := Finset.card_eq_sum_card_fiberwise
    (f := (reduce h : Site m → Site n)) (s := Finset.univ) (t := Finset.univ)
    (fun x _ => Finset.mem_univ _)
  simp only [Finset.card_univ, site_card, fiber_card, Finset.sum_const, smul_eq_mul] at hc
  rw [hc]

/-- Transport in the trivial configuration is trivial. -/
theorem travel_one {R : Type*} [AddCommGroup R] [One R] (x : Four R) (w : Walk) :
    travel (fun _ => (1 : G.El)) x w = 1 := by
  induction w generalizing x with
  | nil => rfl
  | cons d w ih =>
    simp only [travel, ih, mul_one]
    unfold Step.read
    split <;> simp

/-- At the trivial fine configuration every coarse site is on the minimizing branch. -/
theorem usesMin_one {c f : Side} (S : StepData c f) (x : Site c) :
    S.patch.usesMin S.kernel (expandAt (S.ratio.embed x) (fun _ => (1 : G.El))) := by
  intro l k y z
  have hU : expandAt (S.ratio.embed x) (fun _ => (1 : G.El)) = fun _ => 1 := rfl
  rw [hU]
  simp only [Patch.via, Patch.axial, travel_one, mul_one, inv_one, Gauge.chord_one]
  exact S.kernel.frame_cut_pos

/-- A non-vacuous instance of the author's theorem. -/
theorem lift_pow_at_one {c f c' f' : Side} (S : StepData c f)
    (hsz : f'.val = c'.val * S.patch.L.val) (hc : c.val ∣ c'.val) (hf : f.val ∣ f'.val)
    (β : ℝ) (V : Config G c) :
    (coverStep S c' f' hsz).density β (pullback hf (fun _ => (1 : G.El))) (pullback hc V)
      = (S.density β (fun _ => 1) V) ^ degree hc :=
  density_lift_pow S hsz hc hf β _ V (usesMin_one S)

end R68fixCheck

#check @R68fix.density_lift_pow
#check @R68fix.density_of_minimizing
#check @R68fix.density_factor
#print R68fix.degree
#print R68fix.pullback
#print R68fix.reduce
#print R68fix.coverStep
#print R68fix.edgeFactor
#print R68fix.siteMass
#print YM.RG.StepData.density
#print YM.RG.StepData.likelihood
#print YM.RG.StepData.noise
#print YM.RG.Patch.usesMin

#print axioms R68fixCheck.degree_mul
#print axioms R68fixCheck.usesMin_one
#print axioms R68fixCheck.lift_pow_at_one
