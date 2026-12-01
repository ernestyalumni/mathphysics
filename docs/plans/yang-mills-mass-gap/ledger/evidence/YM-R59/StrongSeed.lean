import BoxBounds

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Set Function Filter MeasureTheory Lattice Slice Extraction.Banks YMFormal
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

theorem strip_budget {I : Type*} [Fintype I] [LinearOrder I] (d : I → Side)
    (G : Gauge) {β : ℝ} (bp : 0≤β) (t : ℕ) :
    (Z d G β t)^2≤Real.exp (4*β*Fintype.card (Spatial d)*t)*Z d G β (2*t) := by
  have sp : 0 ≤ spatialMean d G β := integral_nonneg (fun _ => (Real.exp_pos _).le)
  have h1 := geometric_box_bounds d G bp t
  have h2 := (geometric_box_bounds d G bp (2*t)).1
  have zp : 0≤Z d G β t := (mul_nonneg (Real.exp_pos _).le (pow_nonneg sp _)).trans h1.1
  have sq := pow_le_pow_left₀ zp h1.2 2
  have cancel : Real.exp (4*β*Fintype.card (Spatial d)*t)*Real.exp (-β*(2*Fintype.card (Spatial d)*(2*t:ℕ)))=1 := by
    rw [←Real.exp_add]; push_cast; ring_nf; exact Real.exp_zero
  have mul := mul_le_mul_of_nonneg_left h2 (Real.exp_pos (4*β*Fintype.card (Spatial d)*t)).le
  rw [←mul_assoc,cancel,one_mul,Nat.mul_comm 2 t,pow_mul] at mul
  simpa only [Nat.mul_comm t 2] using sq.trans mul

theorem starting_cost (G : Gauge) {β : ℝ} (bp : 0≤β) (a : Axis) : shortCost (logBox G β) 1 a≤96*β := by
  let n : Side := 2
  let d : Flat a → Side := fun _ => n
  have faces : Fintype.card (Spatial d)=24 := by
    have flat : Fintype.card (Flat a)=3 := by fin_cases a <;> decide
    simp [Spatial,Vertex,d,n,Fintype.card_pi,ZMod.card,flat]
  have h := strip_budget d G bp 1
  change (Z d G β 1)^2≤Real.exp (4*β*(Fintype.card (Spatial d):ℝ)*(1:ℕ))*Z d G β (2*1) at h
  simp only [faces] at h
  have g1 : Z d G β 1=(stripPartition (G:=G) (n:=n) a β 1).re :=
    congr_arg Complex.re (uniform_graph a β 1)
  have g2 : Z d G β (2*1)=Wilson.partition G n β := by
    change (graphPart (G:=G) (fun _ : Flat a => n) β n.val).re=_
    rw [uniform_graph,strip_cube,Complex.ofReal_re]
  rw [g1,g2] at h
  obtain ⟨z,zp,eq⟩ := short_real (G:=G) a β (t:=1) (by decide)
  have ident : stripPartition (G:=G) (n:=n) a β 1=(z:ℂ) := eq
  rw [ident,Complex.ofReal_re] at h
  rw [←Real.exp_le_exp,short_ratio G β a (by decide) (n:=n) rfl,ident,←Complex.ofReal_pow,←Complex.ofReal_div,Complex.ofReal_re]
  apply (div_le_iff₀ (Wilson.partition_pos β)).mpr
  simpa only [Nat.cast_ofNat,Nat.cast_one,mul_one,show 4*β*24=96*β by ring] using h

theorem unconditional_seed (G : Gauge) {β : ℝ} (bp : 0≤β) (small : β≤1/4320) :
    ∀ a,shortCost (logBox G β) 1 a≤1/45 := fun a => (starting_cost G bp a).trans (by linarith)

theorem strong_dyadic (G : Gauge) {β : ℝ} (bp : 0≤β) (small : β≤1/4320) (j : ℕ) (a : Axis) :
    shortCost (logBox G β) (2^j) a≤allowance j := by
  simpa using (dyadic_cost G bp (n:=1) (by decide) (unconditional_seed G bp small) j).2 a

#print axioms strip_budget
#print axioms starting_cost
#print axioms unconditional_seed
#print axioms strong_dyadic
end YM.GraphWilson
end
