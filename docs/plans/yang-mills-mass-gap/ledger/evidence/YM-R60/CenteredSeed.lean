import CenteredBox
import StrongSeed

set_option autoImplicit false
noncomputable section
namespace YM.GraphWilson
open Set Function MeasureTheory Lattice Slice Extraction.Banks YMFormal
open scoped Topology BigOperators Classical ComplexOrder Matrix.Norms.Frobenius

theorem centered_one_step {I : Type*} [Fintype I] [LinearOrder I] (d : I → Side)
    (G : Gauge) (β : ℝ) (free : ∀ e : Spatial d,e.1≠dest e) :
    (Z d G β 1)^2≤Real.exp ((β*Fintype.card (Spatial d))^2)*Z d G β 2 := by
  let E : ℝ := Fintype.card (Spatial d)
  let l := Real.exp (-β*(E*(∫ g,G.price g ∂G.probHaar)))
  let c := Real.exp ((β*E)^2/2)
  have bounds := fun X Y => centered_temporal d G β free X Y
  have lp : 0≤l := (Real.exp_pos _).le
  have sp : 0 ≤ spatialMean d G β := integral_nonneg (fun _ => (Real.exp_pos _).le)
  have h := temporal_box d G β 1 lp bounds
  simp only [pow_one] at h
  have h2 := (temporal_box d G β 2 lp bounds).1
  have sq := pow_le_pow_left₀ ((mul_nonneg lp sp).trans h.1) h.2 2
  have ec : c^2=Real.exp ((β*E)^2) := by unfold c; rw [pow_two,←Real.exp_add]; congr 1; ring
  calc
    _≤((l*c)*spatialMean d G β)^2 := sq
    _=c^2*(l*spatialMean d G β)^2 := by ring
    _≤c^2*Z d G β 2 := mul_le_mul_of_nonneg_left h2 (sq_nonneg _)
    _=_ := by rw [ec]

theorem centered_start (G : Gauge) (β : ℝ) (a : Axis) : shortCost (logBox G β) 1 a≤(24*β)^2 := by
  let n : Side := 2
  let d : Flat a → Side := fun _ => n
  have free (e : Spatial d) : e.1≠dest e := by
    intro eq
    have h := congr_fun eq e.2
    change e.1 e.2 = e.1 e.2 + Pi.single (M:=fun i => Per (d i)) e.2 1 e.2 at h
    rw [Pi.single_eq_same] at h
    have hz : (1 : Per (2:Side))=0 := add_left_cancel (show e.1 e.2+1=e.1 e.2+0 by simpa using h.symm)
    exact one_ne_zero hz
  have faces : Fintype.card (Spatial d)=24 := by
    have flat : Fintype.card (Flat a)=3 := by fin_cases a <;> decide
    simp [Spatial,Vertex,d,n,Fintype.card_pi,ZMod.card,flat]
  have h := centered_one_step d G β free
  change (Z d G β 1)^2≤Real.exp ((β*(Fintype.card (Spatial d):ℝ))^2)*Z d G β 2 at h
  simp only [faces] at h
  have g1 : Z d G β 1=(stripPartition (n:=n) (G:=G) a β 1).re := congr_arg Complex.re (uniform_graph a β 1)
  have g2 : Z d G β 2=Wilson.partition G n β := by
    change (graphPart (G:=G) (fun _ : Flat a => n) β n.val).re=_
    rw [uniform_graph,strip_cube,Complex.ofReal_re]
  rw [g1,g2] at h
  obtain ⟨z,zp,eq⟩ := short_real (G:=G) a β (t:=1) (by decide)
  have ident : stripPartition (G:=G) (n:=n) a β 1=(z:ℂ) := eq
  rw [ident,Complex.ofReal_re] at h
  rw [←Real.exp_le_exp,short_ratio G β a (by decide) (n:=n) rfl,ident,←Complex.ofReal_pow,←Complex.ofReal_div,Complex.ofReal_re]
  apply (div_le_iff₀ (Wilson.partition_pos β)).mpr
  simpa only [Nat.cast_ofNat,mul_comm β 24] using h

theorem centered_dyadic (G : Gauge) {β : ℝ} (bp : 0≤β) (small : (24*β)^2≤1/45)
    (j : ℕ) (a : Axis) : shortCost (logBox G β) (2^j) a≤allowance j := by
  simpa using (dyadic_cost G bp (n:=1) (by decide) (fun i => (centered_start G β i).trans small) j).2 a

#print axioms centered_one_step
#print axioms centered_start
#print axioms centered_dyadic
end YM.GraphWilson
end
